//! The log: every message on its own line on stdout as `<local time>,[<message>]`, the spdlog pattern
//! `%Y-%m-%dT%H:%M:%S,[%v]` of the C++ tool (`app/ExpansionHunter.cpp:233`), with no level shown. Messages below the
//! `--log-level` are dropped (`setLogLevel`, `app/ExpansionHunter.cpp:193-213`).

use std::io::Write;

use crate::core::common::{current_epoch_seconds, format_local_timestamp};
use crate::core::params::LogLevel;

struct Logger;

static LOGGER: Logger = Logger;

impl log::Log for Logger {
    fn enabled(&self, metadata: &log::Metadata) -> bool {
        metadata.level() <= log::max_level()
    }

    fn log(&self, record: &log::Record) {
        if !self.enabled(record.metadata()) {
            return;
        }
        let line = format!(
            "{},[{}]\n",
            format_local_timestamp(current_epoch_seconds()),
            record.args()
        );
        // One write per line, so lines from different threads don't mix; like spdlog, a failed write is ignored
        let _ = std::io::stdout().lock().write_all(line.as_bytes());
    }

    fn flush(&self) {
        let _ = std::io::stdout().flush();
    }
}

/// Installs the logger at the info level, spdlog's default. Does nothing if a logger is already installed.
pub fn init() {
    if log::set_logger(&LOGGER).is_ok() {
        log::set_max_level(log::LevelFilter::Info);
    }
}

/// Sets the lowest level of the messages that are logged (`setLogLevel`, `app/ExpansionHunter.cpp:193-213`).
pub fn set_level(level: LogLevel) {
    log::set_max_level(match level {
        LogLevel::Trace => log::LevelFilter::Trace,
        LogLevel::Debug => log::LevelFilter::Debug,
        LogLevel::Info => log::LevelFilter::Info,
        LogLevel::Warn => log::LevelFilter::Warn,
        LogLevel::Error => log::LevelFilter::Error,
    });
}
