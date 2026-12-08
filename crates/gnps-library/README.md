[![CI](https://github.com/earth-metabolome-initiative/life-spectra/actions/workflows/rust.yml/badge.svg)](https://github.com/earth-metabolome-initiative/life-spectra/actions/workflows/rust.yml) [![Coverage](https://codecov.io/gh/earth-metabolome-initiative/life-spectra/graph/badge.svg)](https://codecov.io/gh/earth-metabolome-initiative/life-spectra) [![MIT licence](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/earth-metabolome-initiative/life-spectra/blob/main/LICENSE) [![docs.rs](https://docs.rs/gnps-library/badge.svg)](https://docs.rs/gnps-library) [![crates.io](https://img.shields.io/crates/v/gnps-library.svg)](https://crates.io/crates/gnps-library) (not published yet)

`gnps-library` catalogues, fingerprints, downloads and compares GNPS spectral libraries.

```no_run
use std::path::Path;
use gnps_library::{Client, GNPS_BASE_URL};

#[tokio::main(flavor = "current_thread")]
async fn main() -> Result<(), gnps_library::Error> {
    let client = Client::new(GNPS_BASE_URL, "my-spectral-tool/0.1")?;
    let catalogue = client.catalogue().await?;
    let library = catalogue
        .get("GNPS-FAULKNERLEGACY")
        .ok_or_else(|| std::io::Error::other("library not found in the GNPS catalogue"))?;
    let download = client.download(library, Path::new(".")).await?;
    assert_eq!(download.record_count, library.spectra_count);
    Ok(())
}
```
