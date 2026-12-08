//! Opt-in verification against the public GNPS2 service.

use gnps_library::{Client, Error, GNPS_BASE_URL};

/// Downloads a small live library and verifies the on-disk length.
///
/// # Errors
///
/// Returns an error if the catalogue, transfer or filesystem is unavailable.
///
/// # Panics
///
/// Panics if the live library has no spectra or the published length differs.
#[tokio::test]
#[ignore = "requires network access to library.gnps2.org"]
async fn downloads_live_faulkner_legacy_library() -> Result<(), Error> {
    let client = Client::new(
        GNPS_BASE_URL,
        concat!(
            "gnps-library/",
            env!("CARGO_PKG_VERSION"),
            " (",
            env!("CARGO_PKG_REPOSITORY"),
            ")"
        ),
    )?;
    let catalogue = client.catalogue().await?;
    let library = catalogue
        .get("GNPS-FAULKNERLEGACY")
        .ok_or_else(|| std::io::Error::other("live catalogue omitted GNPS-FAULKNERLEGACY"))?;
    let directory = tempfile::tempdir()?;
    let download = client.download(library, directory.path()).await?;
    assert!(download.record_count > 0, "live library contains spectra");
    assert_eq!(
        std::fs::metadata(&download.path)?.len(),
        download.byte_len,
        "verified file is present on disk"
    );
    Ok(())
}
