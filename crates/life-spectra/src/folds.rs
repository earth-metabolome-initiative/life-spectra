//! Structure-disjoint folds certified by bounds on chemical bond edits.

mod cluster;
mod distance;
mod identity;
mod routing;
mod verification;

use core::num::NonZeroUsize;
use std::collections::{BTreeMap, HashMap};

use rayon::{
    ThreadPoolBuildError, ThreadPoolBuilder,
    prelude::{IndexedParallelIterator, IntoParallelRefIterator, ParallelIterator},
};
use smiles_rs::Smiles;
use thiserror::Error;
pub use verification::{Verifier, Violation, ViolationKind};

/// A training, validation, test, or explicitly unassigned structure.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Fold {
    /// Used for training.
    Training,
    /// Used for validation.
    Validation,
    /// Held out for testing.
    Test,
    /// Excluded from the three assigned folds.
    None,
}

/// One representative molecule for an opaque planar key.
#[derive(Debug, Clone, Copy)]
pub struct Structure<'input> {
    /// Stable planar structure identifier.
    pub planar_key: &'input str,
    /// Parsed representative molecule.
    pub smiles: &'input Smiles,
    /// The immutable published assignment, including an explicit
    /// [`Fold::None`].
    pub published_fold: Option<Fold>,
}

/// A strict near threshold measured in bond edits.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Threshold {
    /// Five bond edits.
    Five,
    /// Ten bond edits.
    Ten,
    /// Fifteen bond edits.
    Fifteen,
}

impl Threshold {
    /// Returns the threshold in bond edits.
    #[must_use]
    pub const fn edits(self) -> usize {
        match self {
            Self::Five => 5,
            Self::Ten => 10,
            Self::Fifteen => 15,
        }
    }
}

/// What the distance bounds establish at a threshold.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairClass {
    /// A valid matching proves a distance strictly below the threshold.
    ProvenNear,
    /// A lower bound proves a distance at or above the threshold.
    ProvenFar,
    /// No bound decides the pair at the threshold.
    Unresolved,
}

/// A retained pair and its distance bounds in bond edits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PairRow<'input> {
    /// The smaller planar key.
    pub first: &'input str,
    /// The larger planar key.
    pub second: &'input str,
    /// A lower bound on the true distance.
    pub lower_bound: usize,
    /// The distance from an audited match when available.
    pub upper_bound: Option<usize>,
    /// Whether the maximum clique search completed within its node budget.
    pub search_completed: bool,
}

impl PairRow<'_> {
    /// Classifies the pair at one of the three thresholds.
    #[must_use]
    pub const fn class_at(&self, threshold: Threshold) -> PairClass {
        if self.lower_bound >= threshold.edits() {
            PairClass::ProvenFar
        } else if let Some(upper_bound) = self.upper_bound
            && upper_bound < threshold.edits()
        {
            PairClass::ProvenNear
        } else {
            PairClass::Unresolved
        }
    }
}

/// The identity relation that prevented a pair from separating.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IdentityKind {
    /// Both structures have the same largest connected fragment.
    SameLargestFragment,
    /// The formula difference is a multiple of CH₂ and containment was proved.
    Homologue,
    /// The formula difference is a multiple of CH₂ and containment is
    /// unresolved.
    UnresolvedHomologue,
}

/// An identity edge, including pairs omitted from the distance table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IdentityRow<'input> {
    /// The smaller planar key.
    pub first: &'input str,
    /// The larger planar key.
    pub second: &'input str,
    /// Evidence for treating the pair as near.
    pub kind: IdentityKind,
}

/// Fold construction results.
#[derive(Debug, PartialEq, Eq)]
pub struct Assignment<'input> {
    /// Sorted pairs that were not rejected by a distance screen.
    pub pairs: Vec<PairRow<'input>>,
    /// Sorted identity edges regardless of their bond distance.
    pub identities: Vec<IdentityRow<'input>>,
    /// Near components ordered by their smallest keys, with members in key
    /// order.
    pub clusters: Vec<Vec<&'input str>>,
    /// Final assignment for every planar key, including excluded structures.
    pub folds: BTreeMap<&'input str, Fold>,
    /// Largest proved separation from training for each held-out key.
    ///
    /// An entry is empty if a fixed published assignment prevents
    /// certification.
    pub grades: BTreeMap<&'input str, Option<Threshold>>,
}

/// An input or runtime error in fold construction or verification.
#[derive(Debug, Error)]
pub enum FoldError {
    /// More than one structure used the same planar key.
    #[error("duplicate planar key {0}")]
    DuplicatePlanarKey(String),
    /// A structure has no entry in the final fold table.
    #[error("missing final fold for planar key {0}")]
    MissingAssignment(String),
    /// The final fold table names a structure not present in the input.
    #[error("unexpected final fold for planar key {0}")]
    UnexpectedAssignment(String),
    /// The configured worker pool could not be created.
    #[error("cannot create the fold worker pool")]
    ThreadPool(#[from] ThreadPoolBuildError),
}

/// Assigns structures to folds and retains their searched pair evidence.
///
/// `search_budget` limits the branch-and-bound nodes per search. The thread
/// pool is local to this call and uses `threads` workers. A published split
/// that already contains a cross-fold violation requires separate verification.
///
/// # Errors
///
/// Returns [`FoldError`] for a duplicate planar key or a worker pool creation
/// failure.
pub fn assign<'input>(
    structures: &[Structure<'input>],
    threads: NonZeroUsize,
    search_budget: usize,
) -> Result<Assignment<'input>, FoldError> {
    let mut sorted = structures.to_vec();
    sorted.sort_unstable_by_key(|structure| structure.planar_key);
    if let Some(duplicate) =
        sorted.windows(2).find(|adjacent| adjacent[0].planar_key == adjacent[1].planar_key)
    {
        return Err(FoldError::DuplicatePlanarKey(duplicate[0].planar_key.to_owned()));
    }
    let mut intern = HashMap::new();
    let profiles: Vec<_> =
        sorted.iter().map(|&structure| distance::Profile::new(structure, &mut intern)).collect();
    let pool = ThreadPoolBuilder::new().num_threads(threads.get()).build()?;
    let mut batch = pool.install(|| compare_pairs(&profiles, search_budget));
    batch.pairs.sort_unstable_by_key(|pair| (pair.first, pair.second));
    let mut groups = cluster::Components::new(sorted.len());
    let mut identities = Vec::new();
    batch.edges.sort_unstable_by_key(|edge| (edge.first, edge.second));
    for &edge in &batch.edges {
        groups.join(edge.first, edge.second);
        if let Some(kind) = edge.identity {
            identities.push(IdentityRow {
                first: sorted[edge.first].planar_key,
                second: sorted[edge.second].planar_key,
                kind,
            });
        }
    }
    let clusters = groups
        .members()
        .into_iter()
        .map(|component| component.members().map(|member| sorted[member].planar_key).collect())
        .collect();
    let folds = routing::assign_folds(&sorted, &batch.edges);
    let grades = routing::grade(&folds, &batch.pairs, &identities);
    Ok(Assignment { pairs: batch.pairs, identities, clusters, folds, grades })
}

/// An edge in the near graph.
#[derive(Clone, Copy)]
struct NearEdge {
    /// Index of the first structure.
    first: usize,
    /// Index of the second structure.
    second: usize,
    /// Identity evidence when applicable.
    identity: Option<IdentityKind>,
}

/// Accumulates retained distance rows and graph edges.
#[derive(Default)]
struct PairBatch<'input> {
    /// Retained distance evidence.
    pairs: Vec<PairRow<'input>>,
    /// Edges used to build clusters.
    edges: Vec<NearEdge>,
}

impl PairBatch<'_> {
    /// Moves the rows and graph edges into one batch.
    fn merge(mut self, mut other: Self) -> Self {
        self.pairs.append(&mut other.pairs);
        self.edges.append(&mut other.edges);
        self
    }
}

/// Compares each unordered pair once on the active worker pool.
fn compare_pairs<'input>(
    profiles: &[distance::Profile<'input>],
    search_budget: usize,
) -> PairBatch<'input> {
    let identities: Vec<_> = profiles.par_iter().map(identity::Profile::new).collect();
    profiles
        .par_iter()
        .zip(&identities)
        .enumerate()
        .fold(PairBatch::default, |mut batch, (first_index, (first, first_identity))| {
            for (second_index, (second, second_identity)) in
                profiles.iter().zip(&identities).enumerate().skip(first_index + 1)
            {
                let distance = first.compare(second, search_budget);
                let identity =
                    first_identity.compare(second_identity, first, second, search_budget);
                if identity.is_some()
                    || distance
                        .is_some_and(|pair| pair.class_at(Threshold::Five) != PairClass::ProvenFar)
                {
                    batch.edges.push(NearEdge {
                        first: first_index,
                        second: second_index,
                        identity,
                    });
                }
                batch.pairs.extend(distance);
            }
            batch
        })
        .reduce(PairBatch::default, PairBatch::merge)
}

#[cfg(test)]
mod test_fixtures {
    use geometric_traits::traits::algorithms::clique_ranking::MatchedEdgePair;

    use super::{Smiles, Structure};

    /// Supplies a pairing with compatible bond labels and no atom mapping.
    /// Three bonds incident to one atom match three sides of a triangle.
    ///
    /// # Panics
    ///
    /// Panics if either fixture cannot be parsed.
    pub(super) fn invalid_full_match() -> ([Smiles; 2], [MatchedEdgePair<usize>; 4]) {
        #[expect(clippy::expect_used, reason = "the fixed fixtures must be valid SMILES")]
        let molecules =
            ["C1=CC1C", "CC1CC1=C"].map(|notation| notation.parse().expect("valid fixture"));
        let matches = [((0, 1), (3, 4)), ((0, 2), (1, 3)), ((1, 2), (2, 3)), ((2, 3), (1, 2))];
        (molecules, matches)
    }

    /// Gives the two fixtures distinct planar keys.
    pub(super) const fn structures(molecules: &[Smiles; 2]) -> [Structure<'_>; 2] {
        [
            Structure { planar_key: "first", smiles: &molecules[0], published_fold: None },
            Structure { planar_key: "second", smiles: &molecules[1], published_fold: None },
        ]
    }
}
