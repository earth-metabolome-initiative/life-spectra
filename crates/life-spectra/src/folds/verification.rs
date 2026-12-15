//! Recomputes cross-fold proofs without using construction results or routines.

use core::num::NonZeroUsize;
use std::collections::{BTreeMap, BTreeSet, HashMap};

use geometric_traits::traits::{
    SparseValuedMatrixRef, TypedNode, algorithms::clique_ranking::MatchedEdgePair,
};
use rayon::{
    ThreadPoolBuilder,
    prelude::{IndexedParallelIterator, IntoParallelRefIterator, ParallelIterator},
};
use smiles_rs::{Smiles, atom::McesAtomType, smiles::BondEntry};

use super::{Fold, FoldError, IdentityKind, Structure};

/// Why a cross-fold pair violates the release rules.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ViolationKind {
    /// An audited atom mapping proves the structures are too close.
    Near {
        /// Upper bound on the distance in bond edits.
        upper_bound: usize,
    },
    /// The matcher could not prove the pair far or produce a valid near
    /// witness.
    UnresolvedDistance,
    /// An identity rule requires the pair to stay together.
    Identity(IdentityKind),
}

/// A cross-fold pair that fails an independent release check.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Violation<'input> {
    /// The smaller planar key.
    pub first: &'input str,
    /// Final fold of the first structure.
    pub first_fold: Fold,
    /// The larger planar key.
    pub second: &'input str,
    /// Final fold of the second structure.
    pub second_fold: Fold,
    /// The check that failed.
    pub kind: ViolationKind,
}

/// Checks threshold-five separation and identity on the original molecules.
#[derive(Debug, Clone, Copy)]
pub struct Verifier {
    /// Number of workers in the local thread pool.
    threads: NonZeroUsize,
    /// Branch-and-bound node limit for each search.
    search_budget: usize,
}

impl Verifier {
    /// Configures independent verification with a local pool and a per-search
    /// node budget.
    #[must_use]
    pub const fn new(threads: NonZeroUsize, search_budget: usize) -> Self {
        Self { threads, search_budget }
    }

    /// Reports all distance and identity failures for pairs in distinct
    /// assigned folds.
    ///
    /// The fold table must contain exactly one entry for every supplied planar
    /// key. Excluded structures do not participate in the separation guarantee.
    ///
    /// # Errors
    ///
    /// Returns [`FoldError`] if the keys are duplicate or incomplete, an
    /// unknown key is assigned, or the pool cannot be built.
    pub fn verify<'input>(
        self,
        structures: &[Structure<'input>],
        folds: &BTreeMap<&str, Fold>,
    ) -> Result<Vec<Violation<'input>>, FoldError> {
        let mut ordered = BTreeMap::new();
        for &structure in structures {
            if ordered.insert(structure.planar_key, structure).is_some() {
                return Err(FoldError::DuplicatePlanarKey(structure.planar_key.to_owned()));
            }
        }
        if let Some(&unknown) = folds.keys().find(|key| !ordered.contains_key(*key)) {
            return Err(FoldError::UnexpectedAssignment(unknown.to_owned()));
        }
        let mut assigned = Vec::new();
        for (key, structure) in ordered {
            let Some(&fold) = folds.get(key) else {
                return Err(FoldError::MissingAssignment(key.to_owned()));
            };
            if fold != Fold::None {
                assigned.push((structure, fold));
            }
        }
        let pool = ThreadPoolBuilder::new().num_threads(self.threads.get()).build()?;
        let mut violations = pool.install(|| self.compare_folds(&assigned));
        violations.sort_by_key(|violation| (violation.first, violation.second));
        Ok(violations)
    }

    /// Rebuilds the evidence for every participating pair with two different
    /// folds.
    fn compare_folds<'input>(
        self,
        assigned: &[(Structure<'input>, Fold)],
    ) -> Vec<Violation<'input>> {
        let graphs: Vec<_> =
            assigned.par_iter().map(|&(structure, fold)| Graph::new(structure, fold)).collect();
        graphs
            .par_iter()
            .enumerate()
            .flat_map_iter(|(index, first)| {
                graphs
                    .iter()
                    .skip(index + 1)
                    .filter(move |second| first.fold != second.fold)
                    .flat_map(move |second| first.violations(second, self.search_budget))
            })
            .collect()
    }
}

/// The endpoint and bond labels constraining a bond match.
type BondType = ([McesAtomType; 2], BondEntry);

/// Structure information reconstructed by the verifier.
struct Graph<'input> {
    /// Original parsed molecule and planar key.
    structure: Structure<'input>,
    /// Fold from the final assignment table.
    fold: Fold,
    /// Atom labels in graph order.
    atom_types: Vec<McesAtomType>,
    /// Available multiplicity of each atom type.
    atoms_by_type: BTreeMap<McesAtomType, usize>,
    /// Available multiplicity of each bond type.
    bonds_by_type: HashMap<BondType, usize>,
    /// Number of undirected bonds.
    bond_count: usize,
    /// Largest fragment keys with ties retained.
    fragment_keys: BTreeSet<String>,
    /// Composition projected along the methylene series.
    composition: Composition,
}

impl<'input> Graph<'input> {
    /// Derives independent structural facts from the supplied molecule.
    fn new(structure: Structure<'input>, fold: Fold) -> Self {
        let molecule = structure.smiles;
        let mut atoms_by_type = BTreeMap::new();
        let mut atom_types = Vec::with_capacity(molecule.nodes().len());
        for atom in molecule.nodes() {
            let label = atom.node_type();
            *atoms_by_type.entry(label).or_insert(0) += 1;
            atom_types.push(label);
        }
        let mut bonds_by_type = HashMap::new();
        for ((left, right), &bond) in molecule.bond_matrix().sparse_entries() {
            if left < right {
                let mut ends = [atom_types[left], atom_types[right]];
                ends.sort_unstable();
                *bonds_by_type.entry((ends, bond)).or_insert(0) += 1;
            }
        }
        Self {
            structure,
            fold,
            atom_types,
            atoms_by_type,
            bonds_by_type,
            bond_count: molecule.number_of_bonds(),
            fragment_keys: fragment_keys(molecule),
            composition: Composition::read(molecule),
        }
    }

    /// Produces every failed rule even when several rules reject the same pair.
    fn violations<'pair>(
        &'pair self,
        second: &'pair Self,
        budget: usize,
    ) -> impl Iterator<Item = Violation<'input>> + 'pair {
        let distance = self.check_distance(second, budget);
        let same_fragment = (!self.fragment_keys.is_disjoint(&second.fragment_keys))
            .then_some(ViolationKind::Identity(IdentityKind::SameLargestFragment));
        let homologue = self.check_homologue(second, budget).map(ViolationKind::Identity);
        [distance, same_fragment, homologue].into_iter().flatten().map(move |kind| {
            Violation {
                first: self.structure.planar_key,
                first_fold: self.fold,
                second: second.structure.planar_key,
                second_fold: second.fold,
                kind,
            }
        })
    }

    /// Re-derives a distance proof at the release threshold.
    fn check_distance(&self, second: &Self, budget: usize) -> Option<ViolationKind> {
        if self.bond_count.abs_diff(second.bond_count) >= 5 {
            return None;
        }
        let total = self.bond_count + second.bond_count;
        let (shorter, longer) = if self.bonds_by_type.len() <= second.bonds_by_type.len() {
            (self, second)
        } else {
            (second, self)
        };
        let overlap = shorter
            .bonds_by_type
            .iter()
            .map(|(label, &count)| {
                count.min(longer.bonds_by_type.get(label).copied().unwrap_or_default())
            })
            .sum::<usize>();
        if total - 2 * overlap >= 5 {
            return None;
        }
        let result = self
            .structure
            .smiles
            .mces_with(second.structure.smiles)
            .distance_threshold(4.0)
            .search_budget(budget)
            .compute();
        let distance = total - 2 * result.matched_edges().len();
        if result.search_completed() && distance >= 5 {
            return None;
        }
        if distance < 5 && self.confirms_incidence(second, result.matched_edges()) {
            Some(ViolationKind::Near { upper_bound: distance })
        } else {
            Some(ViolationKind::UnresolvedDistance)
        }
    }

    /// Determines whether a formula-compatible pair still presents an identity
    /// conflict.
    fn check_homologue(&self, second: &Self, budget: usize) -> Option<IdentityKind> {
        let first_formula = &self.composition;
        let second_formula = &second.composition;
        if first_formula.series != second_formula.series
            || first_formula.carbon == second_formula.carbon
        {
            return None;
        }
        let (smaller, larger) = if first_formula.carbon < second_formula.carbon {
            (self, second)
        } else {
            (second, self)
        };
        if smaller
            .atoms_by_type
            .iter()
            .any(|(label, count)| larger.atoms_by_type.get(label) < Some(count))
            || smaller
                .bonds_by_type
                .iter()
                .any(|(label, count)| larger.bonds_by_type.get(label) < Some(count))
        {
            return None;
        }
        if smaller.bond_count == 0 {
            return Some(IdentityKind::Homologue);
        }
        let result = smaller
            .structure
            .smiles
            .mces_with(larger.structure.smiles)
            .search_budget(budget)
            .compute();
        smaller.containment_evidence(larger, result.matched_edges(), result.search_completed())
    }

    /// Checks whether the containment search resolves the identity conflict.
    fn containment_evidence(
        &self,
        larger: &Self,
        matched_edges: &[MatchedEdgePair<usize>],
        search_completed: bool,
    ) -> Option<IdentityKind> {
        if matched_edges.len() < self.bond_count {
            return (!search_completed).then_some(IdentityKind::UnresolvedHomologue);
        }
        Some(if self.confirms_incidence(larger, matched_edges) {
            IdentityKind::Homologue
        } else {
            IdentityKind::UnresolvedHomologue
        })
    }

    /// Compares atom labels and the complete incident matched-edge index sets.
    ///
    /// Every bond pairing supplied by labeled MCES has compatible bond values.
    fn confirms_incidence(&self, other: &Self, edges: &[MatchedEdgePair<usize>]) -> bool {
        let mut first_incidence = vec![Vec::new(); self.atom_types.len()];
        let mut second_incidence = vec![Vec::new(); other.atom_types.len()];
        for (index, &(first_edge, second_edge)) in edges.iter().enumerate() {
            for endpoint in <[usize; 2]>::from(first_edge) {
                first_incidence[endpoint].push(index);
            }
            for endpoint in <[usize; 2]>::from(second_edge) {
                second_incidence[endpoint].push(index);
            }
        }
        incidence_keys(&self.atom_types, first_incidence)
            == incidence_keys(&other.atom_types, second_incidence)
    }
}

/// Sorts labeled incidences so equal multisets certify a bijection on matched
/// atoms.
fn incidence_keys(
    labels: &[McesAtomType],
    incidences: Vec<Vec<usize>>,
) -> Vec<(McesAtomType, Vec<usize>)> {
    let mut keys: Vec<_> = labels
        .iter()
        .copied()
        .zip(incidences)
        .filter(|(_, incidence)| !incidence.is_empty())
        .collect();
    keys.sort_unstable();
    keys
}

/// The formula coordinates that stay fixed along a CH₂ series.
#[derive(PartialEq, Eq, Default)]
struct Series {
    /// Net hydrogen count after subtracting twice the number of ordinary
    /// carbons.
    hydrogen_balance: i64,
    /// Total formal charge.
    charge: i64,
    /// Counts of isotopes and species outside ordinary carbon and hydrogen.
    species: BTreeMap<(u8, Option<u16>), usize>,
}

/// Molecular formula coordinates used for the verifier's containment test.
#[derive(Default)]
struct Composition {
    /// Position along the methylene series.
    carbon: usize,
    /// Formula invariants of the series.
    series: Series,
}

impl Composition {
    /// Reads the atom and hydrogen data into fixed and varying formula
    /// coordinates.
    fn read(molecule: &Smiles) -> Self {
        let mut composition = Self::default();
        for (index, atom) in molecule.nodes().iter().enumerate() {
            let element = atom.element().map_or(0, u8::from);
            composition.series.charge += i64::from(atom.charge_value());
            composition.series.hydrogen_balance += i64::from(atom.hydrogen_count())
                + i64::from(molecule.implicit_hydrogen_count(index));
            match (element, atom.isotope_mass_number()) {
                (1, None) => composition.series.hydrogen_balance += 1,
                (6, None) => {
                    composition.carbon += 1;
                    composition.series.hydrogen_balance -= 2;
                }
                species => *composition.series.species.entry(species).or_insert(0) += 1,
            }
        }
        composition
    }
}

/// Rebuilds canonical keys for every component of maximal atom count.
fn fragment_keys(molecule: &Smiles) -> BTreeSet<String> {
    let components = molecule.connected_components();
    if components.number_of_components() == 1 {
        return BTreeSet::from([molecule.non_isomeric().canonicalize().to_string()]);
    }
    let largest = components.largest_component_size();
    components
        .fragments()
        .filter_map(|fragment| {
            let molecule = fragment.smiles();
            (molecule.nodes().len() == largest)
                .then(|| molecule.non_isomeric().canonicalize().to_string())
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::{Fold, Graph, IdentityKind};
    use crate::folds::test_fixtures::{invalid_full_match, structures};

    /// The verifier retains a homologue conflict when the proof is invalid.
    ///
    /// # Panics
    ///
    /// Panics if the invalid witness certifies containment or clears the
    /// conflict.
    #[test]
    fn verifier_cannot_certify_an_invalid_full_match() {
        let (molecules, matches) = invalid_full_match();
        let [first, second] = structures(&molecules);
        let smaller = Graph::new(first, Fold::Training);
        let larger = Graph::new(second, Fold::Test);
        assert_eq!(
            smaller.containment_evidence(&larger, &matches, true),
            Some(IdentityKind::UnresolvedHomologue),
            "a completed search with an invalid full match still prevents separation",
        );
    }
}
