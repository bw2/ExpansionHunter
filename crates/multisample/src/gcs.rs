//! Reading files in Google Cloud Storage through its JSON API.
//!
//! Requests carry the access token in `GCS_OAUTH_TOKEN` (which htslib reads too), or, if that isn't set or has expired,
//! the one that `gcloud auth application-default print-access-token` prints, or, without gcloud, the one that the metadata
//! server of a Google Cloud virtual machine gives. As in Google's client libraries, `STORAGE_EMULATOR_HOST` replaces the
//! server, for tests; it gets no token.

use std::cell::RefCell;
use std::io::{self, Read};
use std::path::Path;
use std::process::Command;
use std::sync::Mutex;
use std::time::Duration;

use curl::easy::{Easy, List};
use serde::Deserialize;

use crate::{failed, failed_at, Result};

/// Bytes fetched per request. Each open file holds one such chunk in memory.
const CHUNK_BYTES: u64 = 2 * 1024 * 1024;
/// How long to wait before each new attempt at a request that failed in a way that may pass.
const RETRY_PAUSES_SECONDS: [u64; 5] = [1, 2, 4, 8, 16];
/// The certificate bundles of common systems, for the libcurl linked into this program, which has none of its own.
const CERTIFICATE_BUNDLES: [&str; 4] = [
    "/etc/ssl/certs/ca-certificates.crt",
    "/etc/pki/tls/certs/ca-bundle.crt",
    "/etc/ssl/ca-bundle.pem",
    "/etc/ssl/cert.pem",
];

/// Google Cloud virtual machines get access tokens for their service account from this server.
const METADATA_SERVER: &str = "metadata.google.internal";

/// The access token in use, shared by every file. A token expires after an hour, and is then replaced.
static ACCESS_TOKEN: Mutex<Option<String>> = Mutex::new(None);

thread_local! {
    /// The thread's connection to the server, for all the files it reads: a connection takes about five of the files that a
    /// process may have open.
    static CONNECTION: RefCell<Easy> = RefCell::new(Easy::new());
}

/// A file being read, a chunk at a time.
pub struct GcsFile {
    url: String,
    size: u64,
    /// How much of the file has been fetched, including `chunk`.
    fetched: u64,
    chunk: io::Cursor<Vec<u8>>,
}

impl GcsFile {
    /// Opens a gs://bucket/name file. Returns None if there is no such file.
    pub fn open(path: &str) -> Result<Option<Self>> {
        #[derive(Deserialize)]
        struct Metadata {
            size: String,
        }
        let Some((bucket, name)) = path
            .strip_prefix("gs://")
            .and_then(|path| path.split_once('/'))
        else {
            return failed(format!("{path} isn't a gs://<bucket>/<name> path"));
        };
        let server = std::env::var("STORAGE_EMULATOR_HOST")
            .unwrap_or_else(|_| "https://storage.googleapis.com".to_string());
        let url = format!(
            "{server}/storage/v1/b/{}/o/{}",
            percent_encode(bucket),
            percent_encode(name)
        );
        let (status, body) = get(&format!("{url}?fields=size"), None).map_err(failed_at(path))?;
        if status == 404 {
            return Ok(None);
        }
        let metadata: Metadata = serde_json::from_slice(&body).map_err(failed_at(path))?;
        Ok(Some(Self {
            url: format!(
                "{server}/download/storage/v1/b/{}/o/{}?alt=media",
                percent_encode(bucket),
                percent_encode(name)
            ),
            size: metadata.size.parse().map_err(failed_at(path))?,
            fetched: 0,
            chunk: io::Cursor::default(),
        }))
    }

    pub fn size(&self) -> u64 {
        self.size
    }
}

impl Read for GcsFile {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if self.chunk.position() == self.chunk.get_ref().len() as u64 && self.fetched < self.size {
            let end = self.size.min(self.fetched + CHUNK_BYTES);
            let range = format!("{}-{}", self.fetched, end - 1);
            let (status, body) = get(&self.url, Some(&range)).map_err(io::Error::other)?;
            if status == 404 || body.len() as u64 != end - self.fetched {
                return Err(io::Error::other(format!(
                    "Google Cloud Storage sent {} bytes (status {status}) for bytes {range} of a {}-byte file",
                    body.len(),
                    self.size
                )));
            }
            self.fetched = end;
            self.chunk = io::Cursor::new(body);
        }
        self.chunk.read(buffer)
    }
}

/// Encodes everything but the characters that are safe anywhere in a URL.
fn percent_encode(text: &str) -> String {
    text.bytes()
        .map(|byte| match byte {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'.' | b'_' | b'~' => {
                char::from(byte).to_string()
            }
            _ => format!("%{byte:02X}"),
        })
        .collect()
}

/// Requests a URL, or a range of its bytes, and returns the status and the body: 200 or 206 with the contents, or 404 if
/// there is no such file. A request that fails in a way that may pass is repeated after a pause.
fn get(url: &str, range: Option<&str>) -> std::result::Result<(u32, Vec<u8>), String> {
    let uses_token = std::env::var_os("STORAGE_EMULATOR_HOST").is_none();
    let mut pauses = RETRY_PAUSES_SECONDS.iter();
    let mut rejected_token = None;
    loop {
        let token = if uses_token {
            Some(access_token(rejected_token.as_deref())?)
        } else {
            None
        };
        // Asks for a file stored with "Content-Encoding: gzip" as it is stored, rather than decompressed
        let mut headers = vec!["Accept-Encoding: gzip".to_string()];
        headers.extend(
            token
                .iter()
                .map(|token| format!("Authorization: Bearer {token}")),
        );
        headers.extend(range.map(|range| format!("Range: bytes={range}")));
        let response = get_once(url, &headers);
        let problem = match response {
            Ok((status @ (200 | 206 | 404), body)) => return Ok((status, body)),
            // An expired token is replaced once; if the new one is rejected too, that is reported
            Ok((401, _)) if uses_token && rejected_token.is_none() => {
                rejected_token = token;
                continue;
            }
            Ok((status, body)) => {
                let problem = format!(
                    "Google Cloud Storage answered with status {status}: {}",
                    String::from_utf8_lossy(&body[..body.len().min(500)]).trim()
                );
                if !matches!(status, 408 | 429 | 500..=599) {
                    return Err(problem);
                }
                problem
            }
            Err(error) => format!("the request to Google Cloud Storage failed: {error}"),
        };
        let Some(&seconds) = pauses.next() else {
            return Err(problem);
        };
        std::thread::sleep(Duration::from_secs(seconds));
    }
}

fn get_once(url: &str, headers: &[String]) -> std::result::Result<(u32, Vec<u8>), curl::Error> {
    CONNECTION.with_borrow_mut(|connection| get_with(connection, url, headers))
}

fn get_with(
    connection: &mut Easy,
    url: &str,
    headers: &[String],
) -> std::result::Result<(u32, Vec<u8>), curl::Error> {
    connection.reset();
    connection.url(url)?;
    connection.connect_timeout(Duration::from_secs(30))?;
    // Gives up on a connection that has stalled
    connection.low_speed_limit(1)?;
    connection.low_speed_time(Duration::from_secs(60))?;
    if let Some(bundle) = CERTIFICATE_BUNDLES
        .iter()
        .find(|path| Path::new(path).is_file())
    {
        connection.cainfo(bundle)?;
    }
    let mut list = List::new();
    for header in headers {
        list.append(header)?;
    }
    connection.http_headers(list)?;
    let mut body = Vec::new();
    {
        let mut transfer = connection.transfer();
        transfer.write_function(|data| {
            body.extend_from_slice(data);
            Ok(data.len())
        })?;
        transfer.perform()?;
    }
    Ok((connection.response_code()?, body))
}

/// Returns the access token in use, making a new one if there is none or the one in use is the rejected one.
fn access_token(rejected: Option<&str>) -> std::result::Result<String, String> {
    current_or_new_token(
        &mut ACCESS_TOKEN
            .lock()
            .expect("no thread panics while it holds the lock"),
        rejected,
        std::env::var("GCS_OAUTH_TOKEN").ok(),
        new_token,
    )
}

fn current_or_new_token(
    current: &mut Option<String>,
    rejected: Option<&str>,
    token_in_environment: Option<String>,
    new_token: impl FnOnce() -> std::result::Result<String, String>,
) -> std::result::Result<String, String> {
    if let Some(token) = current.as_deref().filter(|&token| Some(token) != rejected) {
        return Ok(token.to_string());
    }
    let token = match token_in_environment {
        // It is used first, so once there has been a token, it has expired
        Some(token) if current.is_none() => token,
        _ => new_token()?,
    };
    *current = Some(token.clone());
    Ok(token)
}

fn new_token() -> std::result::Result<String, String> {
    let help = "Reading gs:// paths needs an access token: run \"gcloud auth application-default login\", or set \
                GCS_OAUTH_TOKEN";
    let output = match Command::new("gcloud")
        .args(["auth", "application-default", "print-access-token"])
        .output()
    {
        Ok(output) => output,
        Err(gcloud_error) => {
            return token_from_metadata_server(METADATA_SERVER).map_err(|error| {
                format!(
                    "{help} (couldn't run gcloud: {gcloud_error}, or get a token from {METADATA_SERVER}, which only \
                     Google Cloud virtual machines have: {error})"
                )
            })
        }
    };
    if !output.status.success() {
        return Err(format!(
            "{help} (gcloud: {})",
            String::from_utf8_lossy(&output.stderr).trim()
        ));
    }
    Ok(String::from_utf8_lossy(&output.stdout).trim().to_string())
}

fn token_from_metadata_server(host: &str) -> std::result::Result<String, String> {
    #[derive(Deserialize)]
    struct Token {
        access_token: String,
    }
    let url = format!("http://{host}/computeMetadata/v1/instance/service-accounts/default/token");
    match get_once(&url, &["Metadata-Flavor: Google".to_string()]) {
        Ok((200, body)) => serde_json::from_slice::<Token>(&body)
            .map(|token| token.access_token)
            .map_err(|error| error.to_string()),
        Ok((status, _)) => Err(format!("it answered with status {status}")),
        Err(error) => Err(error.to_string()),
    }
}

#[cfg(test)]
mod tests {
    use std::io::{BufRead, BufReader, Write};
    use std::net::TcpListener;

    use super::*;

    #[test]
    fn slashes_and_spaces_in_names_are_encoded() {
        assert_eq!(
            percent_encode("runs/sample 1.json.gz"),
            "runs%2Fsample%201.json.gz"
        );
    }

    #[test]
    fn each_expired_token_is_replaced_with_a_new_one() {
        let mut current = None;
        let mut token = |rejected, printed: &str| {
            current_or_new_token(
                &mut current,
                rejected,
                Some("environment".to_string()),
                || Ok(printed.to_string()),
            )
            .unwrap()
        };
        assert_eq!(token(None, "unused"), "environment");
        assert_eq!(token(Some("environment"), "gcloud 1"), "gcloud 1");
        // Another thread's request was rejected before the token was replaced
        assert_eq!(token(Some("environment"), "unused"), "gcloud 1");
        assert_eq!(token(Some("gcloud 1"), "gcloud 2"), "gcloud 2");
        assert_eq!(token(None, "unused"), "gcloud 2");
        assert_eq!(
            current_or_new_token(&mut None, None, None, || Ok("gcloud".to_string())),
            Ok("gcloud".to_string())
        );
    }

    #[test]
    fn a_virtual_machine_gets_tokens_from_its_metadata_server() {
        let server = TcpListener::bind("127.0.0.1:0").unwrap();
        let host = server.local_addr().unwrap().to_string();
        let answers = std::thread::spawn(move || {
            for (status, body) in [
                (
                    "200 OK",
                    r#"{"access_token": "ya29.a", "expires_in": 3599, "token_type": "Bearer"}"#,
                ),
                ("404 Not Found", ""),
            ] {
                let mut connection = server.accept().unwrap().0;
                let request: Vec<String> = BufReader::new(&connection)
                    .lines()
                    .map(|line| line.unwrap())
                    .take_while(|line| !line.is_empty())
                    .collect();
                assert_eq!(
                    request[0],
                    "GET /computeMetadata/v1/instance/service-accounts/default/token HTTP/1.1"
                );
                assert!(request.contains(&"Metadata-Flavor: Google".to_string()));
                write!(
                    connection,
                    "HTTP/1.1 {status}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",
                    body.len()
                )
                .unwrap();
            }
        });
        assert_eq!(token_from_metadata_server(&host), Ok("ya29.a".to_string()));
        assert_eq!(
            token_from_metadata_server(&host),
            Err("it answered with status 404".to_string())
        );
        answers.join().unwrap();
    }

    #[test]
    fn a_path_without_a_file_name_is_an_error() {
        assert!(GcsFile::open("gs://bucket").is_err());
    }
}
