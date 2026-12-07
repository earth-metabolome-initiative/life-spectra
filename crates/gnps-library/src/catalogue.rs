//! Plain catalogue data and name-based lookup.

use core::{convert::Infallible, fmt, str::FromStr};

use chrono::{DateTime, Utc};
use serde::{Deserialize, Deserializer, de::Visitor};

use crate::Error;

/// Classification assigned by GNPS2 to a spectral library.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum LibraryKind {
    /// A standard GNPS2 library.
    Standard,
    /// A propagated library.
    Propagated,
    /// A library derived with `MassQL`.
    MassQlDerived,
    /// A multiplex synthesis library.
    MultiplexSynthesis,
    /// An unrecognised service spelling.
    Other(String),
}

impl LibraryKind {
    /// Matches known service spellings without allocating.
    fn known(spelling: &str) -> Option<Self> {
        match spelling {
            "Standard" => Some(Self::Standard),
            "Propagated" => Some(Self::Propagated),
            "MassQL Derived" => Some(Self::MassQlDerived),
            "Multiplex Synthesis" => Some(Self::MultiplexSynthesis),
            _ => None,
        }
    }
}

impl FromStr for LibraryKind {
    type Err = Infallible;

    fn from_str(spelling: &str) -> Result<Self, Self::Err> {
        Ok(Self::known(spelling).unwrap_or_else(|| Self::Other(spelling.to_owned())))
    }
}

impl fmt::Display for LibraryKind {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Standard => "Standard",
            Self::Propagated => "Propagated",
            Self::MassQlDerived => "MassQL Derived",
            Self::MultiplexSynthesis => "Multiplex Synthesis",
            Self::Other(spelling) => spelling,
        })
    }
}

impl<'de> Deserialize<'de> for LibraryKind {
    fn deserialize<Decoder: Deserializer<'de>>(decoder: Decoder) -> Result<Self, Decoder::Error> {
        decoder.deserialize_str(KindVisitor)
    }
}

/// Borrows the wire spelling where the input format permits it.
struct KindVisitor;

impl Visitor<'_> for KindVisitor {
    type Value = LibraryKind;

    fn expecting(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str("a GNPS2 library kind")
    }

    fn visit_str<DecodeError: serde::de::Error>(
        self,
        spelling: &str,
    ) -> Result<Self::Value, DecodeError> {
        Ok(LibraryKind::known(spelling).unwrap_or_else(|| LibraryKind::Other(spelling.to_owned())))
    }

    fn visit_string<DecodeError: serde::de::Error>(
        self,
        spelling: String,
    ) -> Result<Self::Value, DecodeError> {
        Ok(LibraryKind::known(&spelling).unwrap_or(LibraryKind::Other(spelling)))
    }
}

/// One spectral library entry from the GNPS2 catalogue.
#[derive(Clone, Debug, Deserialize, Eq, PartialEq)]
pub struct Library {
    /// Unique name used to look up and download this library.
    pub name: String,
    /// Classification assigned by GNPS2.
    #[serde(rename = "type")]
    pub kind: LibraryKind,
    /// Source identifier supplied by GNPS2.
    pub data_source: String,
    /// Source label intended for display.
    pub display_source: String,
    /// Library description supplied by GNPS2.
    pub description: String,
    /// Number of spectra declared by GNPS2.
    pub spectra_count: u64,
    /// Import instant supplied by GNPS2, represented in UTC.
    pub imported_at: DateTime<Utc>,
}

/// A validated GNPS2 catalogue with unique library names.
#[derive(Clone, Debug)]
pub struct Catalogue {
    /// Entries sorted by name for lookup without an auxiliary index.
    libraries: Vec<Library>,
}

impl Catalogue {
    /// Looks up the exact service name of a library.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<&Library> {
        self.libraries
            .binary_search_by(|library| library.name.as_str().cmp(name))
            .ok()
            .map(|index| &self.libraries[index])
    }

    /// Iterates over libraries in name order.
    pub fn iter(&self) -> impl Iterator<Item = &Library> {
        self.libraries.iter()
    }

    /// Iterates over libraries of the given kind in name order.
    pub fn by_kind<'catalogue>(
        &'catalogue self,
        kind: &'catalogue LibraryKind,
    ) -> impl Iterator<Item = &'catalogue Library> {
        self.libraries.iter().filter(move |library| &library.kind == kind)
    }

    /// Decodes and validates a catalogue response.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid catalogue JSON or a duplicate library name.
    pub(super) fn from_bytes(document: &[u8]) -> Result<Self, Error> {
        let mut libraries: Vec<Library> = serde_json::from_slice(document)?;
        libraries.sort_unstable_by(|left, right| left.name.cmp(&right.name));
        if let Some(index) = libraries.windows(2).position(|pair| pair[0].name == pair[1].name) {
            return Err(Error::DuplicateLibrary { name: libraries.swap_remove(index).name });
        }
        Ok(Self { libraries })
    }
}

impl FromStr for Catalogue {
    type Err = Error;

    /// Parses a JSON catalogue document as returned by GNPS2.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid catalogue JSON or a duplicate library name.
    fn from_str(document: &str) -> Result<Self, Self::Err> {
        Self::from_bytes(document.as_bytes())
    }
}

/// The differences between two catalogues, with each class in name order.
#[derive(Debug, Default)]
pub struct ChangeSet<'catalogue> {
    /// Current entries absent from the previous catalogue.
    pub added: Vec<&'catalogue Library>,
    /// Previous entries absent from the current catalogue.
    pub removed: Vec<&'catalogue Library>,
    /// Current entries with a different import instant or spectrum count.
    pub changed: Vec<&'catalogue Library>,
    /// Current entries with the same import instant and spectrum count.
    pub unchanged: Vec<&'catalogue Library>,
}

impl<'catalogue> ChangeSet<'catalogue> {
    /// Compares two catalogues by library name.
    #[must_use]
    pub fn between(previous: &'catalogue Catalogue, current: &'catalogue Catalogue) -> Self {
        let mut changes = Self::default();
        let mut previous = previous.iter().peekable();
        for library in current.iter() {
            while let Some(removed) = previous.next_if(|entry| entry.name < library.name) {
                changes.removed.push(removed);
            }
            match previous.next_if(|entry| entry.name == library.name) {
                Some(entry)
                    if entry.imported_at != library.imported_at
                        || entry.spectra_count != library.spectra_count =>
                {
                    changes.changed.push(library);
                }
                Some(_) => changes.unchanged.push(library),
                None => changes.added.push(library),
            }
        }
        changes.removed.extend(previous);
        changes
    }
}
