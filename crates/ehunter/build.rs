//! Passes the build's commit to the program: `EH_GIT_COMMIT_SHA` (short SHA) and `EH_GIT_COMMIT_DATE` (YYYY-MM-DD).
//! As in the C++ CMake build, each is taken from the build environment, else from GitArchiveVersion.txt when building
//! from a `git archive` or a GitHub source download, else from git when building in a git checkout, else is "unknown".

use std::process::Command;

/// The value that `git archive` filled in for `key` in GitArchiveVersion.txt, or None in a git checkout, where the file
/// holds the `$Format:...$` placeholders
fn git_archive_value(key: &str) -> Option<String> {
    include_str!("GitArchiveVersion.txt")
        .lines()
        .find_map(|line| line.strip_prefix(key)?.strip_prefix('='))
        .filter(|value| value.starts_with(|c: char| c.is_ascii_hexdigit()))
        .map(str::to_string)
}

/// The trimmed standard output of `git <args>`, run in this package's directory, or None if git fails or prints nothing
fn git(args: &[&str]) -> Option<String> {
    let output = Command::new("git").args(args).output().ok()?;
    let text = String::from_utf8(output.stdout).ok()?.trim().to_string();
    (output.status.success() && !text.is_empty()).then_some(text)
}

fn main() {
    for (name, archive_key, git_args) in [
        (
            "EH_GIT_COMMIT_SHA",
            "commit_sha",
            ["rev-parse", "--short", "HEAD"],
        ),
        (
            "EH_GIT_COMMIT_DATE",
            "commit_date",
            ["log", "-1", "--format=%cs"],
        ),
    ] {
        println!("cargo:rerun-if-env-changed={name}");
        let value = std::env::var(name)
            .ok()
            .or_else(|| git_archive_value(archive_key))
            .or_else(|| git(&git_args))
            .unwrap_or_else(|| "unknown".to_string());
        println!("cargo:rustc-env={name}={value}");
    }
    // Run again when HEAD moves: git appends to HEAD's reflog on every commit, checkout and pull. In a checkout that
    // keeps no reflog the file does not exist, and Cargo then runs the script again on every build.
    if let Some(path) = git(&["rev-parse", "--git-path", "logs/HEAD"]) {
        println!("cargo:rerun-if-changed={path}");
    }
}
