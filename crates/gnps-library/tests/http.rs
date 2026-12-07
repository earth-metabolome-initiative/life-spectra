//! GNPS HTTP behavior tested against a local server and filesystem.

use core::{num::NonZeroU8, time::Duration};
use std::{
    fs,
    time::{Instant, SystemTime},
};

use gnps_library::{Catalogue, Client, Error, Library, LibraryKind, Limits};
use tokio::{
    io::{AsyncBufReadExt, AsyncWriteExt, BufReader},
    net::{TcpListener, TcpStream},
};
use wiremock::{
    Mock, MockServer, ResponseTemplate,
    matchers::{header, method, path},
};

/// Gives the body test control of HTTP chunk delivery independently of headers.
const CHUNKED_HEADERS: &[u8] =
    b"HTTP/1.1 200 OK\r\nTransfer-Encoding: chunked\r\nConnection: close\r\n\r\n";

/// Identifies test requests so the mock can check the HTTP contract.
const USER_AGENT: &str = "gnps-library-test/0.1";

/// Avoids download data or catalogue fixtures from a live network in mock
/// tests.
const MGF: &str = "BEGIN IONS\nTITLE=reference\n100 20\nEND IONS\n";

/// Matches the MGF fixture by its independently computed SHA-256 fingerprint.
const FINGERPRINT: [u8; 32] = [
    0xd4, 0xde, 0xeb, 0xae, 0x69, 0x50, 0xaf, 0xc4, 0x07, 0xf2, 0xa1, 0x20, 0x2c, 0x70, 0x55, 0x01,
    0x7f, 0x2b, 0x2b, 0x44, 0x1f, 0x5b, 0x88, 0xdd, 0x16, 0x98, 0x73, 0x82, 0x7b, 0x80, 0x3f, 0x59,
];

/// Independent fingerprint for the retry fixture with a long MGF title.
const LONG_TITLE_FINGERPRINT: [u8; 32] = [
    0xa1, 0xa5, 0x10, 0x16, 0x82, 0x66, 0x22, 0x18, 0xd3, 0xe0, 0x92, 0x14, 0xd1, 0x50, 0xde, 0xa6,
    0xf1, 0xd5, 0x15, 0x3f, 0x43, 0x9b, 0x2e, 0x59, 0xf0, 0x3c, 0xd3, 0x60, 0x73, 0xfa, 0xb2, 0x45,
];

/// Exercises the same prefix handling used through HTTP reverse proxies.
///
/// # Errors
///
/// Returns an error if client configuration fails.
fn client(server: &MockServer, attempts: NonZeroU8) -> Result<Client, Error> {
    Client::with_limits(
        &format!("{}/gnps/", server.uri()),
        USER_AGENT,
        Limits {
            max_attempts: attempts,
            connect_timeout: Duration::from_secs(2),
            request_timeout: Duration::from_secs(2),
        },
    )
}

/// Serves a one-entry catalogue for an end-to-end download.
async fn serve_catalogue(server: &MockServer, count: u64) {
    Mock::given(method("GET"))
        .and(path("/gnps/api/libraries"))
        .and(header("User-Agent", USER_AGENT))
        .respond_with(ResponseTemplate::new(200).set_body_json(serde_json::json!([{
            "name": "LIBRARY", "type": "Standard", "data_source": "GNPS2",
            "display_source": "GNPS2", "description": "Example", "spectra_count": count,
            "imported_at": "2026-12-01T08:35:28Z"
        }])))
        .mount(server)
        .await;
}

/// Configures the download route for status and body fixtures.
fn download_route() -> wiremock::MockBuilder {
    Mock::given(method("GET"))
        .and(path("/gnps/api/libraries/LIBRARY/mgf"))
        .and(header("User-Agent", USER_AGENT))
}

/// Selects the fixture entry from a catalogue fetched through the public
/// client.
///
/// # Errors
///
/// Returns an error if the mock library is absent from the catalogue.
fn library(catalogue: &Catalogue) -> Result<&Library, Error> {
    catalogue
        .get("LIBRARY")
        .ok_or_else(|| std::io::Error::other("mock catalogue omitted LIBRARY").into())
}

/// Rejects addresses that cannot identify an HTTP service endpoint.
///
/// # Panics
///
/// Panics if a malformed address, opaque URL or unsupported scheme is accepted.
#[test]
fn rejects_invalid_service_base_urls() {
    for address in ["gnps.local", "mailto:library@example.org", "ftp://gnps.local"] {
        assert!(
            matches!(Client::new(address, USER_AGENT), Err(Error::InvalidBaseUrl)),
            "rejected invalid service base URL {address}"
        );
    }
}

/// A name containing a parent path cannot escape the download directory.
///
/// # Errors
///
/// Returns an error if catalogue or filesystem setup fails.
///
/// # Panics
///
/// Panics if the client makes a request, writes a file or loses the rejected
/// name.
#[tokio::test]
async fn rejects_unsafe_library_name_before_request() -> Result<(), Error> {
    let catalogue: Catalogue = r#"[{
        "name":"../outside", "type":"Standard", "data_source":"GNPS2",
        "display_source":"GNPS2", "description":"Example", "spectra_count":1,
        "imported_at":"2026-12-01T08:35:28Z"
    }]"#
    .parse()?;
    let library = catalogue
        .get("../outside")
        .ok_or_else(|| std::io::Error::other("fixture catalogue omitted the unsafe name"))?;
    let server = MockServer::start().await;
    Mock::given(method("GET"))
        .respond_with(ResponseTemplate::new(200).set_body_string(MGF))
        .expect(0)
        .mount(&server)
        .await;
    let client = client(&server, NonZeroU8::MIN)?;
    let parent = tempfile::tempdir()?;
    let destination = parent.path().join("downloads");
    fs::create_dir(&destination)?;

    assert!(
        matches!(
            client.download(library, &destination).await,
            Err(Error::InvalidLibraryName { name }) if name == "../outside"
        ),
        "the unsafe name is rejected"
    );
    assert_eq!(fs::read_dir(&destination)?.count(), 0, "nothing was published");
    assert!(!parent.path().join("outside.mgf").exists(), "no file escaped the directory");
    Ok(())
}

/// Failed publication preserves an existing directory and removes the staged
/// download.
///
/// # Errors
///
/// Returns an error if the catalogue or destination cannot be prepared.
///
/// # Panics
///
/// Panics if publication reports success, replaces the directory or leaks a
/// file.
#[tokio::test]
async fn removes_staged_file_if_publication_is_blocked() -> Result<(), Error> {
    let server = MockServer::start().await;
    serve_catalogue(&server, 1).await;
    download_route()
        .respond_with(ResponseTemplate::new(200).set_body_string(MGF))
        .expect(1)
        .mount(&server)
        .await;
    let client = client(&server, NonZeroU8::MIN)?;
    let catalogue = client.catalogue().await?;
    let directory = tempfile::tempdir()?;
    let destination = directory.path().join("LIBRARY.mgf");
    fs::create_dir(&destination)?;

    assert!(
        matches!(client.download(library(&catalogue)?, directory.path()).await, Err(Error::Io(_))),
        "a directory at the destination blocks file publication"
    );
    assert!(destination.is_dir(), "the destination directory remains intact");
    assert_eq!(fs::read_dir(directory.path())?.count(), 1, "no staged file remains");
    Ok(())
}

/// Checks that callers can fetch, find and fingerprint a library using the same
/// client.
///
/// # Errors
///
/// Returns an error if catalogue retrieval or the download fails.
///
/// # Panics
///
/// Panics if the published bytes, destination, fingerprint or record count
/// differ.
#[tokio::test]
async fn downloads_library_with_verified_fingerprint() -> Result<(), Error> {
    let server = MockServer::start().await;
    serve_catalogue(&server, 1).await;
    download_route()
        .respond_with(ResponseTemplate::new(200).set_body_string(MGF))
        .expect(1)
        .mount(&server)
        .await;
    let client = Client::new(&format!("{}/gnps/", server.uri()), USER_AGENT)?;
    let catalogue = client.catalogue().await?;
    let library = library(&catalogue)?;
    assert_eq!(library.kind, LibraryKind::Standard, "catalogue kind");
    let directory = tempfile::tempdir()?;
    let result = client.download(library, directory.path()).await?;
    assert_eq!(result.path, directory.path().join("LIBRARY.mgf"), "destination");
    assert_eq!(result.sha256, FINGERPRINT, "SHA-256 of the received bytes");
    assert_eq!(result.byte_len, 43, "received byte length");
    assert_eq!(result.record_count, 1, "number of complete MGF records");
    assert_eq!(fs::read(&result.path)?, MGF.as_bytes(), "saved bytes");
    assert_eq!(fs::read_dir(directory.path())?.count(), 1, "only the final MGF remains");
    Ok(())
}

/// A count mismatch preserves the previous file and leaves no staging file.
///
/// # Errors
///
/// Returns an error if catalogue retrieval or filesystem setup fails.
///
/// # Panics
///
/// Panics if the mismatch is not reported or any file is leaked or overwritten.
#[tokio::test]
async fn rejects_wrong_record_count_without_publishing() -> Result<(), Error> {
    let server = MockServer::start().await;
    serve_catalogue(&server, 2).await;
    download_route()
        .respond_with(
            ResponseTemplate::new(200)
                .set_body_string("BEGIN IONS\r\nTITLE=BEGIN IONS\r\nEND IONS"),
        )
        .expect(2)
        .mount(&server)
        .await;
    let client = client(&server, NonZeroU8::MIN)?;
    let catalogue = client.catalogue().await?;
    let library = library(&catalogue)?;
    let directory = tempfile::tempdir()?;
    let destination = directory.path().join("LIBRARY.mgf");

    for existing in [false, true] {
        if existing {
            fs::write(&destination, "previous MGF")?;
        }
        assert!(
            matches!(
                client.download(library, directory.path()).await,
                Err(Error::RecordCountMismatch { library, expected: 2, actual: 1 })
                    if library == "LIBRARY"
            ),
            "wrong catalogue count is reported for LIBRARY"
        );
        assert_eq!(
            fs::read_dir(directory.path())?.count(),
            usize::from(existing),
            "only a previously published file may remain"
        );
    }
    assert_eq!(fs::read(&destination)?, b"previous MGF", "preserved file");
    Ok(())
}

/// A rate-limited request waits at least the delay specified by GNPS.
///
/// # Errors
///
/// Returns an error if the download does not succeed after rate limiting.
///
/// # Panics
///
/// Panics if the retry occurs early or produces different bytes.
#[tokio::test]
async fn honours_retry_after_before_downloading() -> Result<(), Error> {
    let server = MockServer::start().await;
    serve_catalogue(&server, 1).await;
    download_route()
        .respond_with(ResponseTemplate::new(429).insert_header("Retry-After", "1"))
        .up_to_n_times(1)
        .expect(1)
        .mount(&server)
        .await;
    download_route()
        .respond_with(ResponseTemplate::new(200).set_body_string(MGF))
        .expect(1)
        .mount(&server)
        .await;
    let client = Client::new(&format!("{}/gnps/", server.uri()), USER_AGENT)?;
    let catalogue = client.catalogue().await?;
    let directory = tempfile::tempdir()?;

    let started = Instant::now();
    let download = client.download(library(&catalogue)?, directory.path()).await?;
    assert!(started.elapsed() >= Duration::from_secs(1), "server delay was respected");
    assert_eq!(download.sha256, FINGERPRINT, "bytes from the successful retry");
    Ok(())
}

/// Persistent server errors stop at the configured attempt limit.
///
/// # Errors
///
/// Returns an error if the catalogue or filesystem cannot be prepared.
///
/// # Panics
///
/// Panics if the attempt limit is not enforced or a file is published.
#[tokio::test]
async fn stops_retrying_at_the_attempt_limit() -> Result<(), Error> {
    let server = MockServer::start().await;
    serve_catalogue(&server, 1).await;
    download_route().respond_with(ResponseTemplate::new(500)).expect(2).mount(&server).await;
    let client = client(&server, NonZeroU8::MIN.saturating_add(1))?;
    let catalogue = client.catalogue().await?;
    let directory = tempfile::tempdir()?;
    let result = client.download(library(&catalogue)?, directory.path()).await;

    assert!(
        matches!(
            result,
            Err(Error::RetryExhausted { library: Some(name), attempts: 2, source })
                if name == "LIBRARY" && matches!(*source, Error::HttpStatus { status } if status.as_u16() == 500)
        ),
        "retry exhaustion retains the library name, attempt count and status"
    );
    assert_eq!(fs::read_dir(directory.path())?.count(), 0, "nothing was published");
    Ok(())
}

/// A timeout on one HTTP attempt can be recovered within the configured budget.
///
/// # Errors
///
/// Returns an error if the download does not recover from the timeout.
///
/// # Panics
///
/// Panics if the retry downloads different bytes.
#[tokio::test]
async fn retries_a_request_timeout() -> Result<(), Error> {
    let server = MockServer::start().await;
    serve_catalogue(&server, 1).await;
    download_route()
        .respond_with(ResponseTemplate::new(200).set_delay(Duration::from_secs(1)))
        .up_to_n_times(1)
        .expect(1)
        .mount(&server)
        .await;
    download_route()
        .respond_with(ResponseTemplate::new(200).set_body_string(MGF))
        .expect(1)
        .mount(&server)
        .await;
    let client = Client::with_limits(
        &format!("{}/gnps/", server.uri()),
        USER_AGENT,
        Limits {
            max_attempts: NonZeroU8::MIN.saturating_add(1),
            connect_timeout: Duration::from_millis(500),
            request_timeout: Duration::from_millis(500),
        },
    )?;
    let catalogue = client.catalogue().await?;
    let directory = tempfile::tempdir()?;
    let download = client.download(library(&catalogue)?, directory.path()).await?;

    assert_eq!(download.sha256, FINGERPRINT, "retry downloaded the requested library");
    Ok(())
}

/// An HTTP date beyond the waiting budget is respected without waiting
/// indefinitely.
///
/// # Errors
///
/// Returns an error if the catalogue or destination cannot be prepared.
///
/// # Panics
///
/// Panics if the client retries or fails to identify exhaustion for the
/// library.
#[tokio::test]
async fn refuses_to_retry_before_a_distant_http_date() -> Result<(), Error> {
    let server = MockServer::start().await;
    serve_catalogue(&server, 1).await;
    let distant = httpdate::fmt_http_date(SystemTime::now() + Duration::from_secs(3600));
    download_route()
        .respond_with(ResponseTemplate::new(503).insert_header("Retry-After", distant.as_str()))
        .expect(1)
        .mount(&server)
        .await;
    let client = client(&server, NonZeroU8::MIN.saturating_add(1))?;
    let catalogue = client.catalogue().await?;
    let directory = tempfile::tempdir()?;
    let result = client.download(library(&catalogue)?, directory.path()).await;

    assert!(
        matches!(result, Err(Error::RetryExhausted { library: Some(name), attempts: 1, .. }) if name == "LIBRARY"),
        "a distant retry date cannot trigger an early retry"
    );
    Ok(())
}

/// Accepts an attempt and consumes its request headers before sending body
/// fragments.
///
/// # Errors
///
/// Returns an error if the connection or headers cannot be read.
///
/// # Panics
///
/// Panics if the request does not target the mock library download.
async fn accept_mgf_request(listener: &TcpListener) -> Result<TcpStream, Error> {
    let (socket, _) = listener.accept().await?;
    let mut input = BufReader::new(socket);
    let mut line = String::new();
    input.read_line(&mut line).await?;
    assert_eq!(
        line, "GET /api/libraries/LIBRARY/mgf HTTP/1.1\r\n",
        "only the requested library is downloaded"
    );
    loop {
        line.clear();
        if input.read_line(&mut line).await? == 0 || line == "\r\n" {
            return Ok(input.into_inner());
        }
    }
}

/// Keeps a long title and split markers intact after retrying a timed-out body.
///
/// # Errors
///
/// Returns an error if the transfer cannot recover from an interrupted body.
///
/// # Panics
///
/// Panics on an incorrect count, fingerprint or leftover file.
#[tokio::test]
async fn restarts_after_body_timeout_and_counts_split_markers() -> Result<(), Error> {
    let catalogue: Catalogue = r#"[{
        "name":"LIBRARY", "type":"Standard", "data_source":"GNPS2",
        "display_source":"GNPS2", "description":"Example", "spectra_count":1,
        "imported_at":"2026-12-01T08:35:28Z"
    }]"#
    .parse()?;
    let listener = TcpListener::bind("127.0.0.1:0").await?;
    let client = Client::with_limits(
        &format!("http://{}", listener.local_addr()?),
        USER_AGENT,
        Limits {
            max_attempts: NonZeroU8::MIN.saturating_add(1),
            connect_timeout: Duration::from_millis(500),
            request_timeout: Duration::from_millis(500),
        },
    )?;
    let directory = tempfile::tempdir()?;
    let serve_attempts = async {
        let mut first = accept_mgf_request(&listener).await?;
        first.write_all(CHUNKED_HEADERS).await?;
        first.write_all(b"7\r\nBEGIN I\r\n").await?;

        let mut second = accept_mgf_request(&listener).await?;
        second.write_all(CHUNKED_HEADERS).await?;
        for chunk in [
            "BEGIN I",
            "ONS\nTITLE=example with a library title",
            " longer than a delimiter\n100 20\nEND ",
            "IONS\n",
        ] {
            second.write_all(format!("{:x}\r\n{chunk}\r\n", chunk.len()).as_bytes()).await?;
        }
        second.write_all(b"0\r\n\r\n").await?;
        drop(first);
        Ok::<(), Error>(())
    };
    let ((), download) = tokio::time::timeout(Duration::from_secs(3), async {
        tokio::try_join!(serve_attempts, client.download(library(&catalogue)?, directory.path()))
    })
    .await
    .map_err(std::io::Error::other)??;
    assert_eq!(download.record_count, 1, "markers spanning chunks pair correctly");
    assert_eq!(download.sha256, LONG_TITLE_FINGERPRINT, "long title and body bytes are intact");
    assert_eq!(fs::read_dir(directory.path())?.count(), 1, "the partial attempt left no file");
    Ok(())
}
