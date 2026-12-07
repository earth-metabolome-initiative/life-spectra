//! Change detection using independent catalogue snapshots.

use gnps_library::{Catalogue, ChangeSet, Error, Library};
use serde_json::json;

/// Constructs a catalogue from the metadata relevant to reconciliation.
///
/// # Errors
///
/// Returns an error if the fixture cannot be encoded or parsed.
fn snapshot(rows: &[(&str, u64, &str, &str)]) -> Result<Catalogue, Error> {
    let entries: Vec<_> = rows
        .iter()
        .map(|(name, count, imported, description)| {
            json!({
                "name": name,
                "type": "Standard",
                "data_source": "GNPS2",
                "display_source": "GNPS2",
                "description": description,
                "spectra_count": count,
                "imported_at": imported
            })
        })
        .collect();
    serde_json::to_string(&entries)?.parse()
}

/// Lists the service names in one change class.
fn names<'library>(libraries: &[&'library Library]) -> Vec<&'library str> {
    libraries.iter().map(|library| library.name.as_str()).collect()
}

/// Membership and the two download triggers determine all four change classes.
///
/// # Errors
///
/// Returns an error if a fixture catalogue cannot be constructed.
///
/// # Panics
///
/// Panics if a library appears in the wrong class or carries stale metadata.
#[test]
fn compares_catalogues_by_name_and_import_markers() -> Result<(), Error> {
    let previous_import = "2026-12-01T10:00:00Z";
    let current_import = "2026-12-02T10:00:00Z";
    let previous = snapshot(&[
        ("import changed", 5, previous_import, "description"),
        ("removed last", 7, previous_import, "description"),
        ("same", 5, previous_import, "previous description"),
        ("before first current entry", 7, previous_import, "description"),
        ("count changed", 5, previous_import, "description"),
    ])?;
    let current = snapshot(&[
        ("same", 5, "2026-12-01T11:00:00+01:00", "current description"),
        ("added", 1, current_import, "description"),
        ("count changed", 6, previous_import, "description"),
        ("import changed", 5, current_import, "description"),
    ])?;
    let changes = ChangeSet::between(&previous, &current);
    assert_eq!(names(&changes.added), ["added"], "new names");
    assert_eq!(
        names(&changes.removed),
        ["before first current entry", "removed last"],
        "names removed from the current catalogue"
    );
    assert_eq!(
        names(&changes.changed),
        ["count changed", "import changed"],
        "a new count or import instant triggers a download"
    );
    assert_eq!(
        changes.changed.first().map(|library| library.spectra_count),
        Some(6),
        "download uses current metadata"
    );
    assert_eq!(
        names(&changes.unchanged),
        ["same"],
        "description and equivalent timestamp spellings do not trigger downloads"
    );
    Ok(())
}
