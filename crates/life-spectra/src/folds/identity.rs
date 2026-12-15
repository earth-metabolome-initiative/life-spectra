//! Largest-fragment identity and bounded homologue containment.

use std::collections::BTreeMap;

use geometric_traits::traits::algorithms::clique_ranking::MatchedEdgePair;
use smiles_rs::{Smiles, atom::McesAtomType};

use super::{IdentityKind, distance};

/// Atomic number and optional mass number of one formula species.
type Species = (u8, Option<u16>);

/// Caches the identity information used across pair comparisons.
pub(super) struct Profile {
    /// Size in atoms of each retained largest fragment.
    fragment_size: usize,
    /// Sorted canonical non-isomeric notations of the largest fragments.
    fragments: Vec<String>,
    /// Isotope-sensitive composition with total hydrogens and charge.
    formula: Formula,
    /// Atom labels and available multiplicities for full containment.
    inventory: BTreeMap<McesAtomType, usize>,
}

impl Profile {
    /// Precomputes a structure's chemical identity keys.
    pub(super) fn new(profile: &distance::Profile<'_>) -> Self {
        let (fragment_size, fragments) = largest_fragments(profile.structure.smiles);
        let mut inventory = BTreeMap::new();
        for &atom_type in &profile.atom_types {
            *inventory.entry(atom_type).or_insert(0) += 1;
        }
        Self {
            fragment_size,
            fragments,
            formula: Formula::new(profile.structure.smiles),
            inventory,
        }
    }

    /// Returns the identity evidence requiring the pair to stay together.
    pub(super) fn compare(
        &self,
        other: &Self,
        first: &distance::Profile<'_>,
        second: &distance::Profile<'_>,
        search_budget: usize,
    ) -> Option<IdentityKind> {
        if self.fragment_size == other.fragment_size
            && self.fragments.iter().any(|fragment| other.fragments.binary_search(fragment).is_ok())
        {
            return Some(IdentityKind::SameLargestFragment);
        }
        if self.formula.precedes(&other.formula) {
            self.containment(other, first, second, search_budget)
        } else if other.formula.precedes(&self.formula) {
            other.containment(self, second, first, search_budget)
        } else {
            None
        }
    }

    /// Checks full atom and bond containment for a formula-compatible pair.
    fn containment(
        &self,
        larger: &Self,
        smaller_graph: &distance::Profile<'_>,
        larger_graph: &distance::Profile<'_>,
        search_budget: usize,
    ) -> Option<IdentityKind> {
        if !smaller_graph.has_bond_supply_in(larger_graph)
            || self.inventory.iter().any(|(label, count)| larger.inventory.get(label) < Some(count))
        {
            return None;
        }
        if smaller_graph.bonds == 0 {
            return Some(IdentityKind::Homologue);
        }
        let result = smaller_graph
            .structure
            .smiles
            .mces_with(larger_graph.structure.smiles)
            .search_budget(search_budget)
            .compute();
        containment_evidence(
            smaller_graph,
            larger_graph,
            result.matched_edges(),
            result.search_completed(),
        )
    }
}

/// Interprets the containment search with an atom-mapping audit.
fn containment_evidence(
    smaller: &distance::Profile<'_>,
    larger: &distance::Profile<'_>,
    matched_edges: &[MatchedEdgePair<usize>],
    search_completed: bool,
) -> Option<IdentityKind> {
    if matched_edges.len() == smaller.bonds {
        if smaller.audits(larger, matched_edges) {
            Some(IdentityKind::Homologue)
        } else {
            Some(IdentityKind::UnresolvedHomologue)
        }
    } else if search_completed {
        None
    } else {
        Some(IdentityKind::UnresolvedHomologue)
    }
}

/// Molecular formula separated into the species that can differ and those that
/// cannot.
struct Formula {
    /// Number of carbon atoms without an explicit isotope.
    carbon: usize,
    /// Number of hydrogen atoms without an explicit isotope.
    hydrogen: usize,
    /// Counts of every other species.
    remainder: BTreeMap<Species, usize>,
    /// Total formal charge across connected fragments.
    charge: i64,
}

impl Formula {
    /// Counts explicit species and the hydrogens represented on atoms.
    fn new(smiles: &Smiles) -> Self {
        let mut formula = Self { carbon: 0, hydrogen: 0, remainder: BTreeMap::new(), charge: 0 };
        for (atom, &implicit) in smiles.nodes().iter().zip(smiles.implicit_hydrogen_counts()) {
            let species = (atom.element().map_or(0, u8::from), atom.isotope_mass_number());
            match species {
                (6, None) => formula.carbon += 1,
                (1, None) => formula.hydrogen += 1,
                _ => *formula.remainder.entry(species).or_insert(0) += 1,
            }
            formula.hydrogen += usize::from(atom.hydrogen_count()) + usize::from(implicit);
            formula.charge += i64::from(atom.charge_value());
        }
        formula
    }

    /// Checks for a positive multiple of CH₂ from this formula to the other.
    fn precedes(&self, larger: &Self) -> bool {
        let Some(methylene) =
            larger.carbon.checked_sub(self.carbon).filter(|&difference| difference > 0)
        else {
            return false;
        };
        larger.hydrogen.checked_sub(self.hydrogen) == methylene.checked_mul(2)
            && self.charge == larger.charge
            && self.remainder == larger.remainder
    }
}

/// Returns the canonical non-isomeric notations of all co-largest fragments.
fn largest_fragments(smiles: &Smiles) -> (usize, Vec<String>) {
    let components = smiles.connected_components();
    let largest = components.largest_component_size();
    if components.number_of_components() == 1 {
        return (largest, vec![smiles.non_isomeric().canonicalize().to_string()]);
    }
    let mut keys: Vec<_> = components
        .fragments()
        .filter_map(|fragment| {
            let smiles = fragment.smiles();
            (smiles.nodes().len() == largest)
                .then(|| smiles.non_isomeric().canonicalize().to_string())
        })
        .collect();
    keys.sort_unstable();
    keys.dedup();
    (largest, keys)
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;

    use super::{IdentityKind, containment_evidence, distance};
    use crate::folds::test_fixtures::{invalid_full_match, structures};

    /// An invalid full match leaves the homologue relation unresolved.
    ///
    /// # Panics
    ///
    /// Panics if construction proves containment or treats the pair as
    /// unrelated.
    #[test]
    fn invalid_full_match_keeps_homologue_unresolved() {
        let (molecules, matches) = invalid_full_match();
        let mut labels = HashMap::new();
        let [smaller, larger] =
            structures(&molecules).map(|structure| distance::Profile::new(structure, &mut labels));
        assert_eq!(
            containment_evidence(&smaller, &larger, &matches, true),
            Some(IdentityKind::UnresolvedHomologue),
            "an invalid full match cannot prove containment or allow separation",
        );
    }
}
