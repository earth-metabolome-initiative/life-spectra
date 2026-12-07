//! Observable behavior of fold construction and verification.

use core::num::NonZeroUsize;

use life_spectra::folds::{Assignment, Fold, FoldError, PairClass, Structure, Threshold, assign};
use smiles_rs::Smiles;

/// Parses a fixed chemical fixture.
///
/// # Panics
///
/// Panics if the fixture is invalid SMILES.
#[expect(clippy::expect_used, reason = "the fixed fixture must be valid SMILES")]
fn molecule(notation: &str) -> Smiles {
    notation.parse().expect("valid molecular fixture")
}

/// Classifies one pair with the chosen search budget.
///
/// # Errors
///
/// Propagates fold construction errors.
fn pair_class(
    first: &Smiles,
    second: &Smiles,
    budget: usize,
    threshold: Threshold,
) -> Result<Option<PairClass>, FoldError> {
    let assignment = build_pair(first, second, budget)?;
    Ok(assignment.pairs.first().map(|pair| pair.class_at(threshold)))
}

/// Assigns two named structures for exact pair fixtures.
///
/// # Errors
///
/// Propagates fold construction errors.
fn build_pair<'input>(
    first: &'input Smiles,
    second: &'input Smiles,
    budget: usize,
) -> Result<Assignment<'input>, FoldError> {
    assign(
        &[fixture("first", first, None), fixture("second", second, None)],
        NonZeroUsize::MIN,
        budget,
    )
}

/// Exhausting the budget leaves a pair unresolved even when the shown distance
/// is large.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if an outcome disagrees with the known pair distance or search state.
#[test]
fn completed_and_budget_limited_pairs_have_distinct_proofs() -> Result<(), FoldError> {
    let first = molecule("c1ccccc1CCO");
    let second = molecule("c1ccccc1CCN");
    assert_eq!(
        pair_class(&first, &second, 0, Threshold::Five)?,
        Some(PairClass::Unresolved),
        "the empty incumbent at budget zero cannot prove separation",
    );
    assert_eq!(
        pair_class(&first, &second, 100_000, Threshold::Five)?,
        Some(PairClass::ProvenNear),
        "replacing the terminal oxygen with nitrogen costs two bond edits",
    );

    let first = molecule("C1CC1.N1NN1.OO.OO.OO.OO.OO.OO");
    let second = molecule("C1CCC1.N1NNN1.FF.FF.FF.FF.FF.FF");
    assert_eq!(
        pair_class(&first, &second, 100_000, Threshold::Fifteen)?,
        Some(PairClass::ProvenFar),
        "the completed search retains a far row for the pair at distance 18",
    );
    Ok(())
}

/// A pair rejected by a cheap screen needs no stored row.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if the screened pair is retained.
#[test]
fn screened_pairs_are_omitted() -> Result<(), FoldError> {
    assert_eq!(
        pair_class(&molecule("C"), &molecule("CCCCCCCCCCCCCCCC"), 0, Threshold::Fifteen)?,
        None,
        "the bond-count difference alone proves separation at every threshold",
    );
    Ok(())
}

/// A base and the same base in a salt mixture stay together beyond five bond
/// edits.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if distance or fragment grouping contradicts the fixture.
#[test]
fn largest_fragment_keeps_salt_and_free_base_together() -> Result<(), FoldError> {
    let first = molecule("CCN(CC)CC");
    let second = molecule("CCN(CC)CC.[Na+].CC(=O)[O-].[Na+].CC(=O)[O-]");
    let result = build_pair(&first, &second, 100_000)?;
    assert_eq!(
        result.pairs.first().map(|pair| pair.class_at(Threshold::Five)),
        Some(PairClass::ProvenFar),
        "six extra acetate bonds put the mixture above the fold distance",
    );
    assert_eq!(
        result.clusters,
        vec![vec!["first", "second"]],
        "the largest connected molecular graph is identical",
    );
    Ok(())
}

/// A longer alcohol shares the fold of the contained short-chain alcohol.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if the longer compound separates from its shorter homologue.
#[test]
fn a_six_methylene_homologue_is_in_the_same_cluster() -> Result<(), FoldError> {
    let first = molecule("CCO");
    let second = molecule("CCCCCCCCO");
    for budget in [0, 100_000] {
        let result = build_pair(&first, &second, budget)?;
        assert_eq!(
            result.pairs.first().map(|pair| pair.class_at(Threshold::Five)),
            Some(PairClass::ProvenFar),
            "six additional bonds are already a far proof",
        );
        assert_eq!(
            result.clusters,
            vec![vec!["first", "second"]],
            "both verified and unresolved containment join the cluster",
        );
    }
    Ok(())
}

/// The same formula delta does not override a proof of noncontainment.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if the noncontained pair ends up in one cluster.
#[test]
fn methylene_formula_difference_alone_does_not_join_clusters() -> Result<(), FoldError> {
    let first = molecule("C1CC1O");
    let second = molecule("CCCCCCCC=CO");
    let result = build_pair(&first, &second, 100_000)?;
    assert_eq!(
        result.clusters,
        vec![vec!["first"], vec!["second"]],
        "an acyclic compound cannot contain a cyclopropane ring",
    );
    Ok(())
}

/// An invalid clique is unresolved and therefore cannot separate two folds.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if the invalid witness certifies a distance or separates the pair.
#[test]
fn disconnected_triangle_star_witness_cannot_prove_near() -> Result<(), FoldError> {
    let first = molecule("C1CC1.NN(N)N");
    let second = molecule("CC(C)C.N1NN1");
    let result = build_pair(&first, &second, 100_000)?;
    assert_eq!(
        result.pairs.first().map(|pair| pair.class_at(Threshold::Five)),
        Some(PairClass::Unresolved),
        "opposite triangle and star exchanges do not admit an atom mapping",
    );
    assert_eq!(
        result.clusters,
        vec![vec!["first", "second"]],
        "both structures share a cluster when a near witness fails the audit",
    );
    Ok(())
}

/// An edge pairing must map a double bond to the same structural position.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if the invalid connected witness certifies a distance.
#[test]
fn connected_cycle_and_pendant_swap_fails_the_atom_mapping() -> Result<(), FoldError> {
    let first = molecule("C1=CC1C");
    let second = molecule("C1CC1=C");
    assert_eq!(
        pair_class(&first, &second, 100_000, Threshold::Five)?,
        Some(PairClass::Unresolved),
        "a bijection cannot map a double bond in the cycle to a pendant bond",
    );
    Ok(())
}

/// Associates a test molecule with its publication record.
const fn fixture<'input>(
    planar_key: &'input str,
    smiles: &'input Smiles,
    published_fold: Option<Fold>,
) -> Structure<'input> {
    Structure { planar_key, smiles, published_fold }
}

/// Near relations connect by paths even without a direct edge between
/// endpoints.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if the chain's three pairs or shared cluster disagree with the
/// fixture.
#[test]
fn near_chain_is_one_component() -> Result<(), FoldError> {
    let left = molecule("OOCCCCCCCCOO");
    let link = molecule("NNCCCCCCCCOO");
    let right = molecule("NNCCCCCCCCNN");
    let result = assign(
        &[
            fixture("left", &left, None),
            fixture("link", &link, None),
            fixture("right", &right, None),
        ],
        NonZeroUsize::MIN,
        100_000,
    )?;
    let classes: Vec<_> = result
        .pairs
        .iter()
        .map(|pair| (pair.first, pair.second, pair.class_at(Threshold::Five)))
        .collect();
    assert_eq!(
        classes,
        vec![
            ("left", "link", PairClass::ProvenNear),
            ("left", "right", PairClass::ProvenFar),
            ("link", "right", PairClass::ProvenNear),
        ],
        "each end-group replacement costs four edits",
    );
    assert_eq!(
        result.clusters,
        vec![vec!["left", "link", "right"]],
        "two near edges connect the three structures transitively",
    );
    Ok(())
}

/// Equal-sized unanchored clusters are routed deterministically toward
/// 80/10/10.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if scheduling changes the output or the target shares are missed.
#[test]
fn routing_targets_and_ties_are_independent_of_input_order() -> Result<(), FoldError> {
    let molecules = [
        "CCCC",
        "NNNN",
        "OOOO",
        "SSSS",
        "PPPP",
        "C=C=C=C",
        "C#CC#CC#CC#CC#C",
        "[SiH3][SiH2][SiH2][SiH3]",
        "[GeH3][GeH2][GeH2][GeH3]",
        "[SnH3][SnH2][SnH2][SnH3]",
    ]
    .map(molecule);
    let mut input: Vec<_> =
        ["amber", "blue", "cyan", "denim", "fawn", "gold", "jade", "lime", "mauve", "ochre"]
            .into_iter()
            .zip(&molecules)
            .map(|(key, smiles)| fixture(key, smiles, None))
            .collect();
    let first = assign(&input, NonZeroUsize::MIN, 100_000)?;
    input.rotate_right(3);
    input.reverse();
    let second = assign(&input, NonZeroUsize::new(4).unwrap_or(NonZeroUsize::MIN), 100_000)?;
    assert_eq!(first, second, "key order resolves ties independent of worker scheduling");
    assert_eq!(
        first.folds.into_values().collect::<Vec<_>>(),
        [vec![Fold::Training; 8], vec![Fold::Validation, Fold::Test]].concat(),
        "ten equally sized far clusters fill the three target shares",
    );
    Ok(())
}

/// A direct bridge has no fold while single-fold neighbors retain an anchor.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if an existing fold changes or either new structure is misrouted.
#[test]
fn published_folds_stay_fixed_when_a_bridge_is_added() -> Result<(), FoldError> {
    let left = molecule("OOCCCCCCCCOO");
    let right = molecule("NNCCCCCCCCNN");
    let bridge = molecule("NNCCCCCCCCOO");
    let neighbor = molecule("OCCCCCCCCOO");
    let previous =
        [fixture("left", &left, Some(Fold::Training)), fixture("right", &right, Some(Fold::Test))];
    let original = assign(&previous, NonZeroUsize::MIN, 100_000)?;
    let input = [
        previous[0],
        previous[1],
        fixture("bridge", &bridge, None),
        fixture("neighbor", &neighbor, None),
    ];
    let result = assign(&input, NonZeroUsize::MIN, 100_000)?;
    assert!(
        original.folds.iter().all(|(key, fold)| result.folds.get(key) == Some(fold)),
        "both published assignments survive the update",
    );
    assert_eq!(result.folds["bridge"], Fold::None, "the bridge touches both folds");
    assert_eq!(
        result.folds["neighbor"],
        Fold::Training,
        "the neighbor can join the only published fold it touches",
    );
    Ok(())
}

/// A bridge spanning multiple new structures cannot join distinct folds.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if the indirect bridge puts either new member in an assigned fold.
#[test]
fn indirect_bridge_leaves_the_new_cluster_unassigned() -> Result<(), FoldError> {
    let left = molecule("OOCCCCCCCCOO");
    let middle_left = molecule("NNCCCCCCCCOO");
    let middle_right = molecule("NNCCCCCCCCSS");
    let right = molecule("PPCCCCCCCCSS");
    let input = [
        fixture("left", &left, Some(Fold::Training)),
        fixture("middle-left", &middle_left, None),
        fixture("middle-right", &middle_right, None),
        fixture("right", &right, Some(Fold::Validation)),
    ];
    let result = assign(&input, NonZeroUsize::MIN, 100_000)?;
    assert_eq!(
        [result.folds["middle-left"], result.folds["middle-right"]],
        [Fold::None, Fold::None],
        "the whole unassigned component touches two distinct published folds",
    );
    Ok(())
}

/// One planar key cannot identify two different molecules.
///
/// # Panics
///
/// Panics if duplicate input is accepted or names the wrong key.
#[test]
fn duplicate_planar_keys_are_rejected_before_assignment() {
    let alcohol = molecule("CCO");
    let amine = molecule("CCN");
    let input = [fixture("duplicate", &alcohol, None), fixture("duplicate", &amine, None)];
    assert!(
        matches!(
            assign(&input, NonZeroUsize::MIN, 100_000),
            Err(FoldError::DuplicatePlanarKey(key)) if key == "duplicate"
        ),
        "a fold table needs one representative per planar key",
    );
}

/// Branching can prove two same-formula structures far before clique search.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if the pair survives the degree screen or creates a near edge.
#[test]
fn equal_bond_counts_do_not_prevent_a_degree_screen_proof() -> Result<(), FoldError> {
    let linear = molecule(&"C".repeat(26));
    let branched = molecule(&format!("C{}C", "C(C)(C)".repeat(8)));
    let result = build_pair(&linear, &branched, 0)?;
    assert!(
        result.pairs.is_empty(),
        "the linear and branched C26 alkanes have a degree bound of sixteen edits",
    );
    assert_eq!(
        result.clusters,
        vec![vec!["first"], vec!["second"]],
        "the screened isomer pair remains separate even with no search budget",
    );
    Ok(())
}
