//! Errors shared by the GNPS client and catalogue.

/// A failed GNPS catalogue or download operation.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// The service response is not a valid JSON catalogue.
    #[error("invalid GNPS catalogue JSON")]
    CatalogueJson(#[from] serde_json::Error),
    /// A catalogue declares the same name more than once.
    #[error("duplicate GNPS library name {name:?}")]
    DuplicateLibrary {
        /// Repeated library name.
        name: String,
    },
    /// The base URL cannot identify a GNPS2 HTTP endpoint.
    #[error("GNPS base URL must be an HTTP(S) URL without a query, fragment or credentials")]
    InvalidBaseUrl,
    /// The library name cannot serve as a single file and URL segment.
    #[error("invalid GNPS library name {name:?} for download")]
    InvalidLibraryName {
        /// Name rejected before a download was attempted.
        name: String,
    },
    /// The HTTP client could not be built or a transfer failed.
    #[error("GNPS HTTP request failed")]
    Transport(#[from] reqwest::Error),
    /// The service returned an unsuccessful status.
    #[error("GNPS returned HTTP {status}")]
    HttpStatus {
        /// Status returned by GNPS2.
        status: reqwest::StatusCode,
    },
    /// A local filesystem operation failed.
    #[error("GNPS download filesystem operation failed")]
    Io(#[from] std::io::Error),
    /// The downloaded MGF has a different spectrum count than the catalogue.
    #[error("GNPS library {library:?} has {actual} MGF records, expected {expected}")]
    RecordCountMismatch {
        /// Name of the library that failed validation.
        library: String,
        /// Record count declared by the catalogue.
        expected: u64,
        /// Complete records counted in the transferred MGF.
        actual: u64,
    },
    /// A transient request failed and no further retry is permitted.
    #[error(
        "GNPS retry budget exhausted after {attempts} attempts for {}",
        library.as_deref().unwrap_or("the catalogue")
    )]
    RetryExhausted {
        /// Library name for a download, or `None` for a catalogue request.
        library: Option<String>,
        /// Number of HTTP attempts actually made.
        attempts: u8,
        /// Final transient error.
        #[source]
        source: Box<Self>,
    },
}
