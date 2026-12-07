[![CI](https://github.com/earth-metabolome-initiative/life-spectra/actions/workflows/rust.yml/badge.svg)](https://github.com/earth-metabolome-initiative/life-spectra/actions/workflows/rust.yml) [![Coverage](https://codecov.io/gh/earth-metabolome-initiative/life-spectra/graph/badge.svg)](https://codecov.io/gh/earth-metabolome-initiative/life-spectra) [![MIT licence](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE) [![docs.rs](https://docs.rs/life-spectra/badge.svg)](https://docs.rs/life-spectra) [![crates.io](https://img.shields.io/crates/v/life-spectra.svg)](https://crates.io/crates/life-spectra) (not published yet)

`life-spectra` builds versioned datasets of GNPS library mass spectra labelled with the taxa their compounds occur in, using occurrence records from Wikidata.

| Crate | Responsibility |
| --- | --- |
| [`gnps-library`](crates/gnps-library) | Catalogue, fingerprint, download and compare GNPS spectral libraries. |
| [`wikidata-taxa`](crates/wikidata-taxa) | Retrieve compound and taxon pairs with lineage from Wikidata. |
| [`life-spectra`](crates/life-spectra) | Assemble versioned datasets of taxon-labelled spectra. |
