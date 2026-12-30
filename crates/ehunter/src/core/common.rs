//! Basic enums and helpers shared across the code base (port of `core/Common.{hh,cpp}`).

use std::fmt;

use crate::{Error, Result};

/// How a read relates to a repeat (`core/Common.hh:36-42`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum ReadType {
    Spanning,
    Flanking,
    Repeat,
    Other,
}

impl fmt::Display for ReadType {
    /// `core/Common.cpp:70-87`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            ReadType::Flanking => "FLANKING",
            ReadType::Repeat => "INREPEAT",
            ReadType::Spanning => "SPANNING",
            ReadType::Other => "OTHER",
        })
    }
}

/// Sample sex (`core/Common.hh:44-48`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Sex {
    Male,
    #[default]
    Female,
}

impl fmt::Display for Sex {
    /// `core/Common.cpp:55-68`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Sex::Female => "Female",
            Sex::Male => "Male",
        })
    }
}

/// Decodes `--sex` ("male" or "female"). Port of `decodeSampleSex` (`core/Common.cpp:39-53`).
pub fn decode_sample_sex(encoding: &str) -> Result<Sex> {
    match encoding {
        "male" => Ok(Sex::Male),
        "female" => Ok(Sex::Female),
        _ => Err(Error::msg(format!(
            "{encoding} is invalid sex; must be either male or female"
        ))),
    }
}

/// The kind of chromosome a locus is on (`core/Common.hh:50-58`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ChromType {
    X,
    Y,
    Autosome,
    /// A chrX locus that the catalog marks `"IsInsidePseudoautosomalRegion": true`. It is genotyped with two alleles,
    /// like an autosomal locus, whatever the sample's sex.
    PseudoautosomalRegion,
}

/// Number of alleles expected at a locus (`core/Common.hh:62-66`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum AlleleCount {
    One = 1,
    Two = 2,
}

/// The number of alleles expected for a locus on a chromosome of the given type: one on chrY, one on chrX in a male
/// sample, otherwise two. Port of `determineExpectedAlleleCount` (`core/LocusStats.cpp:95-109`); it lives here because
/// it only involves the types of this module.
pub fn determine_expected_allele_count(chrom_type: ChromType, sex: Sex) -> AlleleCount {
    match chrom_type {
        ChromType::Y => AlleleCount::One,
        ChromType::X if sex == Sex::Female => AlleleCount::Two,
        ChromType::X => AlleleCount::One,
        ChromType::Autosome | ChromType::PseudoautosomalRegion => AlleleCount::Two,
    }
}

/// An integer interval (`core/Common.hh:68-91`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct NumericInterval {
    pub start: i32,
    pub end: i32,
}

impl fmt::Display for NumericInterval {
    /// `core/Common.cpp:102-106`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}-{}", self.start, self.end)
    }
}

/// Whether the path is a URL rather than a local file; the URL is not checked for being well formed. Port of `isURL`
/// (`core/Common.cpp:108-112`), which fully matches the ECMAScript regex `.*?://.*`. Its `.` matches any character
/// except `\n` and `\r`, so the regex matches exactly the strings that contain "://" and no line break.
pub fn is_url(path: &str) -> bool {
    path.contains("://") && !path.contains(['\n', '\r'])
}

/// Current wall-clock time as epoch seconds (`core/Common.cpp:114-117`).
pub fn current_epoch_seconds() -> i64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |elapsed| elapsed.as_secs() as i64)
}

/// Formats epoch seconds as local time "YYYY-MM-DDTHH:MM:SS", the timestamp format of the log lines
/// (`core/Common.cpp:119-126`).
pub fn format_local_timestamp(epoch_seconds: i64) -> String {
    let time = epoch_seconds as libc::time_t;
    // SAFETY: localtime_r only writes to the tm we pass; an all-zero tm is a valid value for it to overwrite.
    let mut local: libc::tm = unsafe { std::mem::zeroed() };
    unsafe { libc::localtime_r(&time, &mut local) };
    format!(
        "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}",
        local.tm_year + 1900,
        local.tm_mon + 1,
        local.tm_mday,
        local.tm_hour,
        local.tm_min,
        local.tm_sec
    )
}

/// Formats a duration in seconds as `<H>h <M>m <S>s`, leaving out hours and minutes while they are zero and no larger
/// unit is nonzero ("35s", "5m 35s", "3h 0m 35s"). A negative duration (a backward clock step) is shown as "0s". Port of
/// `formatRuntime` (`core/Common.cpp:128-148`).
pub fn format_runtime(duration_seconds: i64) -> String {
    let total = duration_seconds.max(0);
    let (hours, minutes, seconds) = (total / 3600, (total % 3600) / 60, total % 60);
    let mut text = String::new();
    if hours > 0 {
        text += &format!("{hours}h ");
    }
    if hours > 0 || minutes > 0 {
        text += &format!("{minutes}m ");
    }
    text + &format!("{seconds}s")
}

/// Peak resident set size of the whole process in MB, rounded to one decimal (`core/Common.cpp:150-163`).
pub fn peak_rss_memory_mb() -> f64 {
    // SAFETY: getrusage only writes to the struct we pass.
    let mut usage: libc::rusage = unsafe { std::mem::zeroed() };
    unsafe { libc::getrusage(libc::RUSAGE_SELF, &mut usage) };
    // ru_maxrss is in bytes on macOS and in KB on Linux
    let bytes = if cfg!(target_os = "macos") {
        usage.ru_maxrss as f64
    } else {
        usage.ru_maxrss as f64 * 1024.0
    };
    (bytes / (1024.0 * 1024.0) * 10.0).round() / 10.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn urls_are_recognized_by_their_scheme_separator() {
        assert!(is_url("gs://bucket/sample.cram"));
        assert!(is_url("https://host/x.bam?query=1"));
        assert!(is_url("://"));
        assert!(!is_url("/data/sample.cram"));
        assert!(!is_url("gs:/bucket"));
        assert!(!is_url("gs://bucket\n/sample.cram"));
    }

    #[test]
    fn runtimes_leave_out_leading_zero_units() {
        assert_eq!(format_runtime(35), "35s");
        assert_eq!(format_runtime(5 * 60 + 35), "5m 35s");
        assert_eq!(format_runtime(3 * 3600 + 35), "3h 0m 35s");
        assert_eq!(format_runtime(-3600), "0s");
    }

    #[test]
    fn local_timestamps_have_the_log_format() {
        let timestamp = format_local_timestamp(current_epoch_seconds());
        assert_eq!(timestamp.len(), 19, "{timestamp}");
        assert_eq!(&timestamp[10..11], "T");
    }

    #[test]
    fn sex_is_decoded_and_printed() {
        assert_eq!(decode_sample_sex("male"), Ok(Sex::Male));
        assert_eq!(decode_sample_sex("female"), Ok(Sex::Female));
        assert_eq!(
            decode_sample_sex("Male").unwrap_err().to_string(),
            "Male is invalid sex; must be either male or female"
        );
        assert_eq!(Sex::Female.to_string(), "Female");
    }

    #[test]
    fn expected_allele_counts_follow_the_haploid_rules() {
        use AlleleCount::{One, Two};
        assert_eq!(
            determine_expected_allele_count(ChromType::Y, Sex::Female),
            One
        );
        assert_eq!(
            determine_expected_allele_count(ChromType::X, Sex::Female),
            Two
        );
        assert_eq!(
            determine_expected_allele_count(ChromType::X, Sex::Male),
            One
        );
        assert_eq!(
            determine_expected_allele_count(ChromType::Autosome, Sex::Male),
            Two
        );
    }
}
