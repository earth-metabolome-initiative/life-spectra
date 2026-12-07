//! Catalogue contracts using the GNPS2 response captured on 2026-12-07.
//! The capture source was <https://library.gnps2.org/api/libraries>.

use gnps_library::{Catalogue, Error, Library, LibraryKind};

/// Shared across checks of the same captured response.
const FIXTURE: &str = include_str!("fixtures/libraries.json");

/// A saved GNPS catalogue loads with its service metadata intact.
///
/// # Errors
///
/// Returns a decode error if the capture cannot be parsed.
///
/// # Panics
///
/// Panics if the capture's counts or sampled metadata differ.
#[test]
fn parses_measured_catalogue() -> Result<(), Error> {
    let catalogue: Catalogue = FIXTURE.parse()?;
    assert_eq!(catalogue.iter().count(), 108, "catalogue size");
    assert_eq!(catalogue.by_kind(&LibraryKind::Standard).count(), 76, "standard library count");
    let entry = catalogue.get("CEMBIO_OXYLIPINS").map(|library| {
        (
            library.name.as_str(),
            &library.kind,
            library.data_source.as_str(),
            library.display_source.as_str(),
            library.description.as_str(),
            library.spectra_count,
            library.imported_at.to_string(),
        )
    });
    assert_eq!(
        entry,
        Some((
            "CEMBIO_OXYLIPINS",
            &LibraryKind::Standard,
            "GNPS2",
            "GNPS2",
            "A library of Oxylipins",
            75,
            "2026-12-01T08:35:28Z".to_owned(),
        )),
        "service metadata for CEMBIO_OXYLIPINS"
    );
    assert!(catalogue.get("NO_SUCH_LIBRARY").is_none(), "missing name");
    Ok(())
}

/// Future service kinds remain identifiable and round-trip in their wire
/// spelling.
///
/// # Errors
///
/// Returns an error if the catalogue rejects the future kind.
///
/// # Panics
///
/// Panics if lookup, filtering or string conversion changes the spelling.
#[test]
fn preserves_unknown_kind() -> Result<(), Error> {
    let catalogue: Catalogue = r#"[{
        "name":"FUTURE", "type":"New Structure Source", "data_source":"GNPS2",
        "display_source":"GNPS2", "description":"Example", "spectra_count":2,
        "imported_at":"2026-12-01T08:35:28Z"
    }]"#
    .parse()?;
    let kind = LibraryKind::Other("New Structure Source".to_owned());
    assert_eq!(
        catalogue.get("FUTURE").map(|library| &library.kind),
        Some(&kind),
        "unknown catalogue kind"
    );
    assert_eq!(catalogue.by_kind(&kind).count(), 1, "filter by future kind");
    assert_eq!(kind.to_string(), "New Structure Source", "display spelling");
    assert_eq!("New Structure Source".parse::<LibraryKind>(), Ok(kind), "parsed spelling");
    Ok(())
}

/// Every documented service kind has its named enum variant and wire spelling.
///
/// # Panics
///
/// Panics if a known kind and its service spelling do not round-trip.
#[test]
fn known_kinds_round_trip() {
    for (kind, spelling) in [
        (LibraryKind::Standard, "Standard"),
        (LibraryKind::Propagated, "Propagated"),
        (LibraryKind::MassQlDerived, "MassQL Derived"),
        (LibraryKind::MultiplexSynthesis, "Multiplex Synthesis"),
    ] {
        assert_eq!(kind.to_string(), spelling, "wire spelling for {kind:?}");
        assert_eq!(spelling.parse::<LibraryKind>(), Ok(kind), "known kind");
    }
}

/// Syntax errors and bad field values are rejected with a decode error.
///
/// # Panics
///
/// Panics if invalid data does not produce a catalogue decode error.
#[test]
fn rejects_malformed_catalogue() {
    let malformed = r#"[{
        "name":"BROKEN", "type":"Standard", "data_source":"GNPS2",
        "display_source":"GNPS2", "description":"Example", "spectra_count":2,
        "imported_at":"yesterday"
    }]"#;
    for document in ["[", malformed] {
        assert!(
            matches!(document.parse::<Catalogue>(), Err(Error::CatalogueJson(_))),
            "rejected invalid document {document}"
        );
    }
}

/// A catalogue cannot silently assign two entries the same identity.
///
/// # Panics
///
/// Panics if duplicate names are accepted or the error loses the repeated name.
#[test]
fn rejects_duplicate_library_names() {
    let document = r#"[
        {"name":"DUPLICATE", "type":"Standard", "data_source":"GNPS2",
        "display_source":"GNPS2", "description":"First", "spectra_count":2,
        "imported_at":"2026-12-01T08:35:28Z"},
        {"name":"DUPLICATE", "type":"Standard", "data_source":"GNPS2",
        "display_source":"GNPS2", "description":"Second", "spectra_count":3,
        "imported_at":"2026-12-02T08:35:28Z"}
    ]"#;
    assert!(
        matches!(document.parse::<Catalogue>(), Err(Error::DuplicateLibrary { name }) if name == "DUPLICATE"),
        "duplicate library identity is rejected"
    );
}

/// Keeps an unfamiliar kind when deserializing an owned JSON entry.
///
/// # Errors
///
/// Returns an error if the JSON entry cannot be deserialized.
///
/// # Panics
///
/// Panics if the unfamiliar kind's spelling is lost.
#[test]
fn preserves_kind_in_owned_json_entry() -> Result<(), Error> {
    let entry: Library = serde_json::from_value(serde_json::json!({
        "name": "FUTURE",
        "type": "Community Curated",
        "data_source": "GNPS2",
        "display_source": "GNPS2",
        "description": "Example",
        "spectra_count": 2,
        "imported_at": "2026-12-01T08:35:28Z"
    }))?;
    assert_eq!(
        entry.kind,
        LibraryKind::Other("Community Curated".to_owned()),
        "preserved kind in an owned JSON entry"
    );
    Ok(())
}

/// Rejects a numeric kind with an error that identifies the expected field
/// type.
///
/// # Panics
///
/// Panics if parsing accepts a numeric kind or the diagnostic omits the
/// expectation.
#[test]
fn rejects_non_string_kind() {
    let document = r#"[{
        "name":"BROKEN", "type":42, "data_source":"GNPS2",
        "display_source":"GNPS2", "description":"Example", "spectra_count":2,
        "imported_at":"2026-12-01T08:35:28Z"
    }]"#;
    assert!(
        matches!(
            document.parse::<Catalogue>(),
            Err(Error::CatalogueJson(error))
                if error.is_data() && error.to_string().contains("expected a GNPS2 library kind")
        ),
        "the service kind must be a string"
    );
}

/// Filters a mixed service catalogue and yields propagated names in lookup
/// order.
///
/// # Errors
///
/// Returns an error if the captured catalogue cannot be parsed.
///
/// # Panics
///
/// Panics if the filter includes a wrong kind, drops an entry or changes the
/// order.
#[test]
fn filters_catalogue_in_name_order() -> Result<(), Error> {
    let catalogue: Catalogue = FIXTURE.parse()?;
    let names: Vec<_> =
        catalogue.by_kind(&LibraryKind::Propagated).map(|library| library.name.as_str()).collect();
    assert_eq!(
        names,
        [
            "GNPS-CONJUGATED-METABOLOME-NEGATIVE",
            "GNPS-CONJUGATED-METABOLOME-POSITIVE-PARTITION-1",
            "GNPS-CONJUGATED-METABOLOME-POSITIVE-PARTITION-2",
            "GNPS-CONJUGATED-METABOLOME-POSITIVE-PARTITION-3",
            "GNPS-DRUG-ANALOG",
            "GNPS-IIMN-PROPOGATED",
            "GNPS-LIPID-MAPS-PARTIAL-SPECTRA-DB",
            "GNPS-SUSPECTLIST",
            "REFRAME-NEGATIVE-LIBRARY",
            "REFRAME-POSITIVE-LIBRARY",
        ],
        "propagated libraries in name order"
    );
    Ok(())
}
