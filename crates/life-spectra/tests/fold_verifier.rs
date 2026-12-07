//! Release verification against original molecular structures.

use core::num::NonZeroUsize;
use std::collections::BTreeMap;

use life_spectra::folds::{
    Fold, FoldError, IdentityKind, PairClass, Structure, Threshold, Verifier, ViolationKind, assign,
};
use proptest::{
    collection::btree_set,
    prelude::{ProptestConfig, TestCaseError, prop_assert, proptest},
    test_runner::RngSeed,
};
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

/// Independent witness checking accepts assignments and names planted leaks.
///
/// # Errors
///
/// Propagates verification errors.
///
/// # Panics
///
/// Panics if verification misses a planted failure or rejects the valid split.
#[test]
fn verifier_recomputes_distance_and_largest_fragment_violations() -> Result<(), FoldError> {
    let molecules = ["CCN(CC)CC", "CCN(CC)CC.[Na+].CC(=O)[O-].[Na+].CC(=O)[O-]", "C1CCC1", "C1CC1"]
        .map(molecule);
    let structures: Vec<_> = ["base", "salt", "square", "triangle"]
        .into_iter()
        .zip(&molecules)
        .map(|(planar_key, smiles)| Structure { planar_key, smiles, published_fold: None })
        .collect();
    let verifier = Verifier::new(NonZeroUsize::MIN, 100_000);
    let valid = BTreeMap::from([
        ("base", Fold::Training),
        ("salt", Fold::Training),
        ("square", Fold::Test),
        ("triangle", Fold::Test),
    ]);
    assert!(
        verifier.verify(&structures, &valid)?.is_empty(),
        "the base and salts share at most two bonds with either carbon ring",
    );

    let planted = BTreeMap::from([
        ("base", Fold::Training),
        ("salt", Fold::Test),
        ("square", Fold::Validation),
        ("triangle", Fold::Test),
    ]);
    let violations = verifier.verify(&structures, &planted)?;
    assert!(
        violations.iter().any(|violation| {
            violation.first == "square"
                && violation.second == "triangle"
                && violation.kind == ViolationKind::Near { upper_bound: 3 }
        }),
        "the four-cycle and triangle share a two-edge path and have distance three",
    );
    assert!(
        violations.iter().any(|violation| {
            violation.first == "base"
                && violation.second == "salt"
                && violation.kind == ViolationKind::Identity(IdentityKind::SameLargestFragment)
        }),
        "the two structures with the same largest fragment are reported even at distance six",
    );
    Ok(())
}

/// Cross-fold pairs that could be near fail verification at zero budget.
///
/// # Errors
///
/// Propagates verification errors.
///
/// # Panics
///
/// Panics if the zero-budget pair is not reported as unresolved.
#[test]
fn verifier_refuses_an_exhausted_distance_search() -> Result<(), FoldError> {
    let molecules = ["c1ccccc1CCO", "c1ccccc1CCN"].map(molecule);
    let structures = [
        Structure { planar_key: "left", smiles: &molecules[0], published_fold: None },
        Structure { planar_key: "right", smiles: &molecules[1], published_fold: None },
    ];
    let planted = BTreeMap::from([("left", Fold::Training), ("right", Fold::Test)]);
    let violations = Verifier::new(NonZeroUsize::MIN, 0).verify(&structures, &planted)?;
    assert_eq!(
        violations.iter().map(|violation| violation.kind).collect::<Vec<_>>(),
        vec![ViolationKind::UnresolvedDistance],
        "a zero-budget incumbent cannot certify this pair",
    );
    Ok(())
}

/// Homologue identity makes both proved containment and lack of proof relevant
/// to verification.
///
/// # Errors
///
/// Propagates verification errors.
///
/// # Panics
///
/// Panics if the identity conflict or its containment status is missed.
#[test]
fn verifier_reports_proved_and_unresolved_homologues() -> Result<(), FoldError> {
    let molecules = ["CCO", "CCCCCCCCO"].map(molecule);
    let structures = [
        Structure { planar_key: "small", smiles: &molecules[0], published_fold: None },
        Structure { planar_key: "large", smiles: &molecules[1], published_fold: None },
    ];
    let planted = BTreeMap::from([("small", Fold::Training), ("large", Fold::Validation)]);
    for (budget, expected) in
        [(0, IdentityKind::UnresolvedHomologue), (100_000, IdentityKind::Homologue)]
    {
        let violations = Verifier::new(NonZeroUsize::MIN, budget).verify(&structures, &planted)?;
        assert_eq!(
            violations.iter().map(|violation| violation.kind).collect::<Vec<_>>(),
            vec![ViolationKind::Identity(expected)],
            "containment or unresolved containment forbids separation despite six extra bonds",
        );
    }
    Ok(())
}

/// The verifier needs a one-to-one correspondence between input and final keys.
///
/// # Panics
///
/// Panics if an invalid key set is accepted or identifies the wrong key.
#[test]
fn verifier_rejects_duplicate_unknown_and_missing_planar_keys() {
    let alcohol = molecule("CCO");
    let amine = molecule("CCN");
    let first = Structure { planar_key: "first", smiles: &alcohol, published_fold: None };
    let duplicate = Structure { smiles: &amine, ..first };
    let verifier = Verifier::new(NonZeroUsize::MIN, 100_000);
    let assigned = BTreeMap::from([("first", Fold::Training)]);
    let unexpected = BTreeMap::from([("first", Fold::Training), ("unknown", Fold::None)]);
    assert!(
        matches!(
            verifier.verify(&[first, duplicate], &assigned),
            Err(FoldError::DuplicatePlanarKey(key)) if key == "first"
        ),
        "two different molecules cannot share the first key",
    );
    assert!(
        matches!(
            verifier.verify(&[first], &unexpected),
            Err(FoldError::UnexpectedAssignment(key)) if key == "unknown"
        ),
        "an exclusion still has to name an input molecule",
    );
    assert!(
        matches!(
            verifier.verify(&[first], &BTreeMap::new()),
            Err(FoldError::MissingAssignment(key)) if key == "first"
        ),
        "a missing entry does not implicitly exclude an input molecule",
    );
}

/// A published exclusion stays excluded and cannot anchor a near neighbor.
///
/// # Errors
///
/// Propagates fold construction and verification errors.
///
/// # Panics
///
/// Panics if the exclusion forces an unassigned neighbor or a verifier failure.
#[test]
fn published_exclusion_does_not_anchor_a_near_neighbor() -> Result<(), FoldError> {
    let molecules = ["c1ccccc1CCO", "c1ccccc1CCN"].map(molecule);
    let structures = [
        Structure {
            planar_key: "excluded",
            smiles: &molecules[0],
            published_fold: Some(Fold::None),
        },
        Structure { planar_key: "new", smiles: &molecules[1], published_fold: None },
    ];
    let result = assign(&structures, NonZeroUsize::MIN, 100_000)?;
    assert_eq!(result.clusters, vec![vec!["excluded", "new"]], "the molecules are near");
    assert_eq!(
        result.folds,
        BTreeMap::from([("excluded", Fold::None), ("new", Fold::Training)]),
        "the new structure gets an assigned fold despite its excluded neighbor",
    );
    let violations =
        Verifier::new(NonZeroUsize::MIN, 100_000).verify(&structures, &result.folds)?;
    assert!(violations.is_empty(), "excluded structures are outside the separation guarantee");
    Ok(())
}

/// A bondless homologue is contained when all its explicit atom types are
/// present.
///
/// # Errors
///
/// Propagates fold construction and verification errors.
///
/// # Panics
///
/// Panics if the isolated hydrogen is ignored or containment needs a search.
#[test]
fn explicit_hydrogen_is_counted_in_bondless_homologue_containment() -> Result<(), FoldError> {
    let molecules = ["[H].C", "[H]CCCCCCC.[H]"].map(molecule);
    let structures = [
        Structure { planar_key: "first", smiles: &molecules[0], published_fold: None },
        Structure { planar_key: "second", smiles: &molecules[1], published_fold: None },
    ];
    let result = assign(&structures, NonZeroUsize::MIN, 0)?;
    assert_eq!(
        result.identities.iter().map(|edge| edge.kind).collect::<Vec<_>>(),
        vec![IdentityKind::Homologue],
        "counting the extra explicit hydrogen preserves the C6H12 formula difference",
    );
    let planted = BTreeMap::from([("first", Fold::Training), ("second", Fold::Test)]);
    let violations = Verifier::new(NonZeroUsize::MIN, 0).verify(&structures, &planted)?;
    assert_eq!(
        violations.iter().map(|violation| violation.kind).collect::<Vec<_>>(),
        vec![ViolationKind::Identity(IdentityKind::Homologue)],
        "a bondless containment witness needs only an injective atom map",
    );
    Ok(())
}

/// Each triangle-to-star exchange costs two bond edits. Moving the double
/// bond out of the ring costs two, with one extra edit for the added methylene.
///
/// # Errors
///
/// Propagates fold construction and verification errors.
///
/// # Panics
///
/// Panics if a pair lacks the exact distance proof or can span two folds.
#[test]
fn atom_mapping_proves_near_for_triangle_and_star_exchanges() -> Result<(), FoldError> {
    let planted = BTreeMap::from([("first", Fold::Training), ("second", Fold::Validation)]);
    let verifier = Verifier::new(NonZeroUsize::MIN, 100_000);
    for (notations, distance) in [
        (["C1CC1.NN(N)N", "CC(C)C.N1NN1"], 4),
        (["C1=CC1C", "C1CC1=C"], 2),
        (["C1=CC1C", "CC1CC1=C"], 3),
    ] {
        let molecules = notations.map(molecule);
        let structures = [
            Structure { planar_key: "first", smiles: &molecules[0], published_fold: None },
            Structure { planar_key: "second", smiles: &molecules[1], published_fold: None },
        ];
        let result = assign(&structures, NonZeroUsize::MIN, 100_000)?;
        assert_eq!(
            result
                .pairs
                .first()
                .map(|pair| (pair.lower_bound, pair.upper_bound, pair.class_at(Threshold::Five),)),
            Some((distance, Some(distance), PairClass::ProvenNear)),
            "{notations:?} has an exact atom-mapped distance",
        );
        assert_eq!(
            result.clusters,
            vec![vec!["first", "second"]],
            "the near distance keeps {notations:?} together",
        );
        assert!(
            result.identities.is_empty(),
            "{notations:?} has neither a shared largest fragment nor homologue containment",
        );
        let violations = verifier.verify(&structures, &planted)?;
        assert_eq!(
            violations.iter().map(|violation| violation.kind).collect::<Vec<_>>(),
            vec![ViolationKind::Near { upper_bound: distance }],
            "the verifier independently finds the exact near distance for {notations:?}",
        );
    }
    Ok(())
}

/// Covers varied chemistry and the molecular shapes known to stress the search.
const MOLECULES: [&str; 40] = [
    "C",
    "CC",
    "CCC",
    "CCCC",
    "CCCCCCCCCCC",
    "CCO",
    "CCCCCCCCO",
    "CCN",
    "CCCN",
    "CC(=O)O",
    "CCC(=O)O",
    "COC",
    "CCOC",
    "C1CC1",
    "C1CCC1",
    "C1CC1O",
    "c1ccccc1",
    "Oc1ccccc1",
    "c1ccncc1",
    "c1ccc2ccccc2c1",
    "CC(=O)N",
    "CC(C)O",
    "CC(C)CC",
    "C#N",
    "CC#N",
    "N",
    "NN",
    "O",
    "OO",
    "P(=O)(O)(O)O",
    "CS(=O)(=O)C",
    "CCCl",
    "CCBr",
    "FCCF",
    "CCO.[Na+]",
    "[NH4+].[Cl-]",
    "C1CC1.NN(N)N",
    "CC(C)C.N1NN1",
    "C1=CC1C",
    "C1CC1=C",
];

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 64,
        rng_seed: RngSeed::Fixed(0x65a2_9571_f021_1bde),
        ..ProptestConfig::default()
    })]

    /// Both fresh and incremental assignments satisfy the independent verifier.
    #[test]
    fn generated_assignments_pass_independent_verification(
        members in btree_set(0..MOLECULES.len(), 1..=9),
        budget in proptest::sample::select(vec![0_usize, 50, 2_000]),
    ) {
        let keys: Vec<_> = members.into_iter().map(|index| MOLECULES[index]).collect();
        let molecules = keys.iter().map(|notation| molecule(notation)).collect::<Vec<_>>();
        let mut structures: Vec<_> = keys.iter().zip(&molecules).map(|(&planar_key, smiles)| {
            Structure { planar_key, smiles, published_fold: None }
        }).collect();
        let previous_count = structures.len() / 2;
        let threads = NonZeroUsize::MIN;
        let previous = assign(&structures[..previous_count], threads, budget)
            .map_err(|failure| TestCaseError::fail(failure.to_string()))?;
        let verifier = Verifier::new(threads, budget);
        let old_violations = verifier.verify(&structures[..previous_count], &previous.folds)
            .map_err(|failure| TestCaseError::fail(failure.to_string()))?;
        prop_assert!(old_violations.is_empty(), "fresh assignment violations {old_violations:?}");
        for structure in &mut structures[..previous_count] {
            structure.published_fold = previous.folds.get(structure.planar_key).copied();
        }
        let result = assign(&structures, threads, budget)
            .map_err(|failure| TestCaseError::fail(failure.to_string()))?;
        let violations = verifier.verify(&structures, &result.folds)
            .map_err(|failure| TestCaseError::fail(failure.to_string()))?;
        prop_assert!(violations.is_empty(), "incremental assignment violations {violations:?}");
    }
}
