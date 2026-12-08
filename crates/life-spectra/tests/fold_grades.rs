//! Separation grades at the strict held-out thresholds.

use core::num::NonZeroUsize;

use life_spectra::folds::{Fold, FoldError, Structure, Threshold, assign};
use smiles_rs::Smiles;

/// Distances equal to a threshold meet that threshold.
///
/// # Errors
///
/// Propagates fold construction errors.
///
/// # Panics
///
/// Panics if a fixture is invalid or the calculated grades disagree with its
/// distances.
#[test]
#[expect(clippy::expect_used, reason = "the fixed fixtures must be valid SMILES")]
fn each_held_out_structure_gets_its_largest_proved_threshold() -> Result<(), FoldError> {
    let molecules = ["CCCCC", "NN", "NNNNNNN", "NNNNNNNNNNNN"]
        .map(|notation| notation.parse::<Smiles>().expect("valid molecular fixture"));
    let input: Vec<_> = [
        ("training", Fold::Training),
        ("five", Fold::Validation),
        ("ten", Fold::Validation),
        ("fifteen", Fold::Test),
    ]
    .into_iter()
    .zip(&molecules)
    .map(|((planar_key, fold), smiles)| {
        Structure { planar_key, smiles, published_fold: Some(fold) }
    })
    .collect();
    let result = assign(&input, NonZeroUsize::MIN, 100_000)?;
    assert_eq!(
        result.grades,
        [
            ("five", Some(Threshold::Five)),
            ("ten", Some(Threshold::Ten)),
            ("fifteen", Some(Threshold::Fifteen)),
        ]
        .into_iter()
        .collect(),
        "without shared bond labels the three distances equal their bond-count sums",
    );
    Ok(())
}
