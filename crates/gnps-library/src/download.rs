//! Streaming MGF fingerprinting and publication.

use std::path::{Path, PathBuf};

use memchr::memchr_iter;
use reqwest::Response;
use sha2::{Digest, Sha256};
use tempfile::NamedTempFile;
use tokio::{fs::File, io::AsyncWriteExt};

use crate::{Error, Library};

/// Metadata of an MGF download published to disk.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Download {
    /// Path to the published MGF file.
    pub path: PathBuf,
    /// SHA-256 digest of the file bytes in digest order.
    pub sha256: [u8; 32],
    /// Number of bytes written.
    pub byte_len: u64,
    /// Number of complete `BEGIN IONS` and `END IONS` blocks.
    pub record_count: u64,
}

/// Writes the body into the destination directory before atomically publishing
/// it.
///
/// # Errors
///
/// Returns an error on HTTP transfer failure, filesystem failure or a count
/// mismatch.
pub async fn save(
    mut response: Response,
    directory: &Path,
    library: &Library,
) -> Result<Download, Error> {
    let (file, staging_path) = NamedTempFile::new_in(directory)?.into_parts();
    let mut file = File::from_std(file);
    let mut sha256 = Sha256::new();
    let mut byte_len = 0;
    let mut records = MgfRecords::default();
    while let Some(bytes) = response.chunk().await? {
        records.update(&bytes);
        sha256.update(&bytes);
        byte_len += u64::try_from(bytes.len()).map_err(std::io::Error::other)?;
        file.write_all(&bytes).await?;
    }
    let record_count = records.finish();
    file.flush().await?;
    drop(file);
    if record_count != library.spectra_count {
        return Err(Error::RecordCountMismatch {
            library: library.name.clone(),
            expected: library.spectra_count,
            actual: record_count,
        });
    }
    let path = directory.join(format!("{}.mgf", library.name));
    staging_path.persist(&path).map_err(|error| error.error)?;
    Ok(Download { path, sha256: sha256.finalize().into(), byte_len, record_count })
}

/// Keeps only enough of a split line to recognise either MGF delimiter.
#[derive(Default)]
struct MgfRecords {
    /// Prefix of a line split across input chunks.
    prefix: [u8; b"BEGIN IONS\r".len()],
    /// Number of bytes retained, or a value past capacity for an oversized
    /// line.
    prefix_len: usize,
    /// A start delimiter has been seen without a matching end delimiter.
    inside_record: bool,
    /// Number of completed records.
    total: u64,
}

impl MgfRecords {
    /// Scans complete lines in place and retains any final split line.
    fn update(&mut self, chunk: &[u8]) {
        let mut start = 0;
        for newline in memchr_iter(b'\n', chunk) {
            self.complete_line(&chunk[start..newline]);
            start = newline + 1;
        }
        self.extend_prefix(&chunk[start..]);
    }

    /// Retains a line only while it could be a marker.
    fn extend_prefix(&mut self, suffix: &[u8]) {
        let end = self.prefix_len + suffix.len();
        if end <= self.prefix.len() {
            self.prefix[self.prefix_len..end].copy_from_slice(suffix);
            self.prefix_len = end;
        } else {
            self.prefix_len = self.prefix.len() + 1;
        }
    }

    /// Closes a line and updates the delimiter pairing state.
    fn complete_line(&mut self, suffix: &[u8]) {
        let line = if self.prefix_len == 0 {
            suffix
        } else {
            self.extend_prefix(suffix);
            self.prefix.get(..self.prefix_len).unwrap_or_default()
        };
        match line.strip_suffix(b"\r").unwrap_or(line) {
            b"BEGIN IONS" => self.inside_record = true,
            b"END IONS" if self.inside_record => {
                self.total += 1;
                self.inside_record = false;
            }
            _ => {}
        }
        self.prefix_len = 0;
    }

    /// Includes any terminal line without a newline.
    fn finish(mut self) -> u64 {
        self.complete_line(b"");
        self.total
    }
}
