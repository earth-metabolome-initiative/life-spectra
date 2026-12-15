//! Bond bounds and atom-level witness validation for fold construction.

use std::collections::{BTreeMap, HashMap};

use geometric_traits::traits::{
    SparseMatrix2D, SparseValuedMatrix2D, TypedNode, algorithms::clique_ranking::MatchedEdgePair,
};
use smiles_rs::{atom::McesAtomType, smiles::BondEntry};

use super::{PairRow, Structure, Threshold};

/// A canonical pair of atom types with the compatible bond value.
type BondLabel = (McesAtomType, BondEntry, McesAtomType);

/// A structure's cached labels for the pair pass.
pub(super) struct Profile<'input> {
    /// Borrowed input structure.
    pub(super) structure: Structure<'input>,
    /// Number of undirected bonds.
    pub(super) bonds: usize,
    /// Atom labels indexed by molecular node identifier.
    pub(super) atom_types: Vec<McesAtomType>,
    /// Sorted frequencies of interned bond labels.
    bond_counts: Vec<(usize, usize)>,
}

impl<'input> Profile<'input> {
    /// Prepares a structure's labels and registers them in the shared universe.
    pub(super) fn new(
        structure: Structure<'input>,
        intern: &mut HashMap<BondLabel, usize>,
    ) -> Self {
        let atom_types =
            structure.smiles.nodes().iter().map(TypedNode::node_type).collect::<Vec<_>>();
        let matrix = structure.smiles.bond_matrix();
        let mut counts = BTreeMap::new();
        for (source, &source_type) in atom_types.iter().enumerate() {
            for (target, bond) in matrix.sparse_row(source).zip(matrix.sparse_row_values(source)) {
                if source < target {
                    let target_type = atom_types[target];
                    let next_label = intern.len();
                    let key = (source_type.min(target_type), bond, source_type.max(target_type));
                    let label = *intern.entry(key).or_insert(next_label);
                    *counts.entry(label).or_insert(0) += 1;
                }
            }
        }
        Self {
            structure,
            bonds: structure.smiles.number_of_bonds(),
            atom_types,
            bond_counts: counts.into_iter().collect(),
        }
    }

    /// Compares the pair at all thresholds in one search.
    pub(super) fn compare(&self, second: &Self, search_budget: usize) -> Option<PairRow<'input>> {
        let limit = Threshold::Fifteen.edits();
        if self.bonds.abs_diff(second.bonds) >= limit {
            return None;
        }
        let total = self.bonds + second.bonds;
        let screen_bound = total - 2 * common_label_limit(&self.bond_counts, &second.bond_counts);
        if screen_bound >= limit {
            return None;
        }
        let result = self
            .structure
            .smiles
            .mces_with(second.structure.smiles)
            .distance_threshold(14.0)
            .search_budget(search_budget)
            .compute();
        if result.search_completed()
            && result.search_nodes() == 0
            && result.all_cliques().is_empty()
        {
            return None;
        }
        let reported = total - 2 * result.matched_edges().len();
        let lower_bound = if result.search_completed() { reported } else { screen_bound };
        let upper_bound =
            (reported < limit && self.audits(second, result.matched_edges())).then_some(reported);
        Some(PairRow {
            first: self.structure.planar_key,
            second: second.structure.planar_key,
            lower_bound,
            upper_bound,
            search_completed: result.search_completed(),
        })
    }

    /// Checks whether the larger graph has enough compatible bonds for
    /// containment.
    pub(super) fn has_bond_supply_in(&self, larger: &Self) -> bool {
        common_label_limit(&self.bond_counts, &larger.bond_counts) == self.bonds
    }

    /// Checks that the given edge pairing admits an injective labeled atom map.
    ///
    /// MCES pairs only compatible bond labels. Atom images are forced at
    /// shared endpoints, so checking both directions permits each edge to be
    /// oriented independently without losing consistency or injectivity.
    pub(super) fn audits(&self, second: &Self, edges: &[MatchedEdgePair<usize>]) -> bool {
        if edges.is_empty() {
            return true;
        }
        let mut forward = vec![None; self.atom_types.len()];
        let mut reverse = vec![None; second.atom_types.len()];
        for &(first_edge, second_edge) in edges {
            if !restrict_choices(&mut forward[first_edge.0], second_edge)
                || !restrict_choices(&mut forward[first_edge.1], second_edge)
                || !restrict_choices(&mut reverse[second_edge.0], first_edge)
                || !restrict_choices(&mut reverse[second_edge.1], first_edge)
            {
                return false;
            }
        }
        let allowed = |source: usize, target: usize| {
            self.atom_types[source] == second.atom_types[target]
                && forward[source].is_some_and(|choices| choices.contains(&target))
                && reverse[target].is_some_and(|choices| choices.contains(&source))
        };
        edges.iter().all(|&((left, right), (start, end))| {
            (allowed(left, start) && allowed(right, end))
                || (allowed(left, end) && allowed(right, start))
        })
    }
}

/// Counts the maximum overlap possible from bond labels alone.
fn common_label_limit(first: &[(usize, usize)], second: &[(usize, usize)]) -> usize {
    let mut other = second.iter().copied().peekable();
    let mut overlap = 0;
    for &(label, count) in first {
        while other.next_if(|&(other_label, _)| other_label < label).is_some() {}
        if let Some((_, other_count)) = other.next_if(|&(other_label, _)| other_label == label) {
            overlap += count.min(other_count);
        }
    }
    overlap
}

/// Intersects an atom's possible images with the endpoints of another matched
/// bond.
fn restrict_choices(choices: &mut Option<[usize; 2]>, endpoints: (usize, usize)) -> bool {
    let latest: [usize; 2] = endpoints.into();
    let Some([first, second]) = *choices else {
        *choices = Some(latest);
        return true;
    };
    match (latest.contains(&first), latest.contains(&second)) {
        (true, true) => true,
        (true, false) => {
            *choices = Some([first; 2]);
            true
        }
        (false, true) => {
            *choices = Some([second; 2]);
            true
        }
        (false, false) => false,
    }
}

#[cfg(test)]
mod tests {
    use super::{HashMap, Profile};
    use crate::folds::test_fixtures::{invalid_full_match, structures};

    /// Rejects a bond pairing that cannot certify any near distance.
    ///
    /// # Panics
    ///
    /// Panics if the incompatible pairing passes the audit.
    #[test]
    fn incompatible_bond_pairing_cannot_certify_distance() {
        let (molecules, matches) = invalid_full_match();
        let mut labels = HashMap::new();
        let [first, second] =
            structures(&molecules).map(|structure| Profile::new(structure, &mut labels));
        assert!(
            !first.audits(&second, &matches),
            "one atom cannot map to all three corners of the triangle",
        );
    }
}
