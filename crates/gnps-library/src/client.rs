//! HTTP access to catalogue and download endpoints.
//!
//! A failed attempt is classified before any backoff.
//!
//! | Attempt outcome | Attempts and delay available | Retry budget exhausted |
//! | --- | --- | --- |
//! | Successful transfer and validation | Return result | Return result |
//! | HTTP 429, HTTP 5xx or timeout through the end of the body | Drop the response and staging file, then back off and restart | Return retry exhaustion |
//! | Other HTTP or transport error, invalid catalogue, count mismatch or filesystem error | Return the error | Return the error |
//!
//! The sleep uses the larger of exponential backoff and a valid `Retry-After`.
//! A server delay past the maximum retry wait exhausts the budget without an
//! early retry.

use core::{num::NonZeroU8, time::Duration};
use std::{path::Path, time::SystemTime};

use reqwest::{Response, StatusCode, Url, header::RETRY_AFTER};

use crate::{Catalogue, Download, Error, Library};

/// Pass this to [`Client::new`] to use the public GNPS2 service.
pub const GNPS_BASE_URL: &str = "https://library.gnps2.org";

/// Bounds attempts for one catalogue fetch or download, including the first
/// attempt.
const DEFAULT_MAX_ATTEMPTS: NonZeroU8 = NonZeroU8::MIN.saturating_add(2);

/// Bounds connection establishment for each attempt.
const DEFAULT_CONNECT_TIMEOUT: Duration = Duration::from_secs(10);

/// Bounds each HTTP attempt through the end of its response body.
const DEFAULT_REQUEST_TIMEOUT: Duration = Duration::from_mins(15);

/// Attempt and timeout limits for the GNPS2 client.
#[derive(Clone, Copy, Debug)]
pub struct Limits {
    /// Maximum attempts per operation, including the first request.
    pub max_attempts: NonZeroU8,
    /// Time allowed to establish a connection for each attempt.
    pub connect_timeout: Duration,
    /// Time allowed for each attempt from connection through reading the body.
    pub request_timeout: Duration,
}

impl Default for Limits {
    /// Allows three attempts, 10 seconds to connect and 15 minutes per attempt.
    fn default() -> Self {
        Self {
            max_attempts: DEFAULT_MAX_ATTEMPTS,
            connect_timeout: DEFAULT_CONNECT_TIMEOUT,
            request_timeout: DEFAULT_REQUEST_TIMEOUT,
        }
    }
}

/// Delays the first retry without materially slowing recovery from an isolated
/// failure.
const FIRST_BACKOFF: Duration = Duration::from_millis(125);

/// Bounds each wait even if the service asks for a later retry.
const MAX_RETRY_WAIT: Duration = Duration::from_secs(60);

/// Asynchronous client for the GNPS2 spectral library service.
#[derive(Clone, Debug)]
pub struct Client {
    /// Shared connection pool and timeout settings.
    http: reqwest::Client,
    /// Absolute URL of the catalogue endpoint.
    catalogue_url: Url,
    /// Maximum attempts per catalogue fetch or download.
    max_attempts: NonZeroU8,
}

impl Client {
    /// Builds a client with an identifying user agent and the default
    /// [`Limits`].
    ///
    /// The client makes up to three attempts per operation, with 10 seconds to
    /// connect and 15 minutes to complete each HTTP attempt.
    ///
    /// # Errors
    ///
    /// Returns an error for an invalid base URL, invalid user agent or HTTP
    /// client setup failure.
    pub fn new(base_url: &str, user_agent: &str) -> Result<Self, Error> {
        Self::with_limits(base_url, user_agent, Limits::default())
    }

    /// Builds a client with an identifying user agent and explicit limits.
    ///
    /// Retry waits are capped at 60 seconds. A `Retry-After` past that cap
    /// exhausts the budget without making an early request.
    ///
    /// # Errors
    ///
    /// Returns an error for an invalid base URL, invalid user agent or HTTP
    /// client setup failure.
    pub fn with_limits(base_url: &str, user_agent: &str, limits: Limits) -> Result<Self, Error> {
        let mut catalogue_url = Url::parse(base_url).map_err(|_| Error::InvalidBaseUrl)?;
        append_path(&mut catalogue_url, &["api", "libraries"])?;
        if !matches!(catalogue_url.scheme(), "http" | "https")
            || catalogue_url.query().is_some()
            || catalogue_url.fragment().is_some()
            || !catalogue_url.username().is_empty()
            || catalogue_url.password().is_some()
        {
            return Err(Error::InvalidBaseUrl);
        }
        let http = reqwest::Client::builder()
            .user_agent(user_agent)
            .tls_backend_rustls()
            .connect_timeout(limits.connect_timeout)
            .timeout(limits.request_timeout)
            .retry(reqwest::retry::never())
            .build()?;
        Ok(Self { http, catalogue_url, max_attempts: limits.max_attempts })
    }

    /// Fetches and parses the current GNPS2 catalogue.
    ///
    /// # Errors
    ///
    /// Returns an error if the request fails or the catalogue is invalid.
    pub async fn catalogue(&self) -> Result<Catalogue, Error> {
        self.get(&self.catalogue_url, None, async |response| {
            Catalogue::from_bytes(&response.bytes().await?)
        })
        .await
    }

    /// Downloads an MGF library into an existing directory.
    ///
    /// The response is fingerprinted as it is written. A verified download
    /// replaces an existing `<name>.mgf` file atomically.
    ///
    /// # Errors
    ///
    /// Returns an error for an invalid name, a failed HTTP transfer, a
    /// filesystem error or a record-count mismatch.
    pub async fn download(&self, library: &Library, directory: &Path) -> Result<Download, Error> {
        let name = &library.name;
        if name.is_empty()
            || matches!(name.as_str(), "." | "..")
            || name.contains(['/', '\\', ':', '\0'])
        {
            return Err(Error::InvalidLibraryName { name: name.clone() });
        }
        let mut url = self.catalogue_url.clone();
        append_path(&mut url, &[name.as_str(), "mgf"])?;
        self.get(&url, Some(name.as_str()), async |response| {
            crate::download::save(response, directory, library).await
        })
        .await
    }

    /// Applies the same retry policy to headers and body consumption.
    ///
    /// # Errors
    ///
    /// Returns the first permanent error or wraps the last transient error on
    /// exhaustion.
    async fn get<Output>(
        &self,
        url: &Url,
        library: Option<&str>,
        mut consume: impl AsyncFnMut(Response) -> Result<Output, Error>,
    ) -> Result<Output, Error> {
        let mut backoff = FIRST_BACKOFF;
        let mut attempts = 0;
        loop {
            attempts += 1;
            let (result, server_delay) = match self.http.get(url.clone()).send().await {
                Ok(response) if response.status().is_success() => (consume(response).await, None),
                Ok(response) => {
                    (Err(Error::HttpStatus { status: response.status() }), retry_after(&response))
                }
                Err(error) => (Err(error.into()), None),
            };
            let source = match result {
                Ok(output) => return Ok(output),
                Err(error) if is_retryable(&error) => error,
                Err(error) => return Err(error),
            };
            let delay = backoff.max(server_delay.unwrap_or_default());
            if attempts == self.max_attempts.get() || delay > MAX_RETRY_WAIT {
                return Err(Error::RetryExhausted {
                    library: library.map(str::to_owned),
                    attempts,
                    source: Box::new(source),
                });
            }
            // GNPS supplies a minimum retry interval without a readiness
            // signal.
            tokio::time::sleep(delay).await;
            backoff = (backoff * 2).min(MAX_RETRY_WAIT);
        }
    }
}

/// Appends encoded endpoint segments to a hierarchical base URL.
///
/// # Errors
///
/// Returns an error if the URL has an opaque path.
fn append_path(url: &mut Url, segments: &[&str]) -> Result<(), Error> {
    url.path_segments_mut()
        .map_err(|()| Error::InvalidBaseUrl)?
        .pop_if_empty()
        .extend(segments.iter().copied());
    Ok(())
}

/// Identifies failures that another request can recover from.
fn is_retryable(error: &Error) -> bool {
    match error {
        Error::HttpStatus { status } => {
            *status == StatusCode::TOO_MANY_REQUESTS || status.is_server_error()
        }
        Error::Transport(error) => error.is_timeout(),
        _ => false,
    }
}

/// Reads either form of `Retry-After` without letting an overflow trigger an
/// early retry.
fn retry_after(response: &Response) -> Option<Duration> {
    let value = response.headers().get(RETRY_AFTER)?.to_str().ok()?.trim();
    if !value.is_empty() && value.bytes().all(|byte| byte.is_ascii_digit()) {
        return Some(value.parse::<u64>().map_or(Duration::MAX, Duration::from_secs));
    }
    let deadline = httpdate::parse_http_date(value).ok()?;
    Some(deadline.duration_since(SystemTime::now()).unwrap_or_default())
}
