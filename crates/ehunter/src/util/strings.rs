//! String helpers.

use std::fmt::Display;

/// Formats an integer with a comma between each group of three digits, e.g. 1234567 as "1,234,567" and -100000 as
/// "-100,000". Port of `io/StringUtils.cpp:4-25` with the fix from C++ commit 44b3607: no comma right after a leading
/// minus sign (the old code wrote -100 as "-,100").
pub fn add_commas_at_thousands<T: Display>(number: T) -> String {
    let mut text = number.to_string();
    let first_digit = usize::from(text.starts_with('-'));
    let mut index = text.len();
    while index >= first_digit + 4 {
        index -= 3;
        text.insert(index, ',');
    }
    text
}

/// A double as a C++ output stream with its default settings writes it (`out << value`, as `streamToString` does,
/// `core/Common.hh:110-115`): printf's `%g`, 6 significant digits (e.g. "40.2624", "1e-05", "inf").
pub fn format_like_ostream(value: f64) -> String {
    c_format_double(c"%g", value)
}

/// A double as `std::to_string` writes it: printf's `%f` (e.g. "99.648649").
pub fn format_like_std_to_string(value: f64) -> String {
    c_format_double(c"%f", value)
}

/// `snprintf(format, value)`, with the C library the C++ streams use, so the digits and their rounding are the same.
fn c_format_double(format: &std::ffi::CStr, value: f64) -> String {
    // %f of the largest double has 309 integer digits
    let mut buffer = [0u8; 512];
    // SAFETY: the buffer's length is passed, and the format takes exactly one double.
    let length = unsafe {
        libc::snprintf(
            buffer.as_mut_ptr().cast(),
            buffer.len(),
            format.as_ptr(),
            value,
        )
    };
    let length = usize::try_from(length).map_or(0, |length| length.min(buffer.len() - 1));
    String::from_utf8_lossy(&buffer[..length]).into_owned()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn doubles_are_formatted_like_cpp_streams() {
        assert_eq!(format_like_ostream(40.26242712), "40.2624");
        assert_eq!(format_like_ostream(0.0), "0");
        assert_eq!(format_like_ostream(-3.5), "-3.5");
        assert_eq!(format_like_ostream(1e-5), "1e-05");
        assert_eq!(format_like_ostream(1234567.0), "1.23457e+06");
        assert_eq!(format_like_ostream(999999.5), "1e+06");
        assert_eq!(format_like_ostream(f64::INFINITY), "inf");
        assert_eq!(format_like_std_to_string(99.64864864864865), "99.648649");
        assert_eq!(format_like_std_to_string(0.0), "0.000000");
        assert_eq!(format_like_std_to_string(1e300).len(), 308);
    }

    // StringUtilsTest.cpp (added in C++ commit 44b3607)
    #[test]
    fn non_negative_numbers_grouped_by_thousands() {
        assert_eq!("0", add_commas_at_thousands(0));
        assert_eq!("999", add_commas_at_thousands(999));
        assert_eq!("1,000", add_commas_at_thousands(1000));
        assert_eq!("123,456", add_commas_at_thousands(123456i64));
        assert_eq!("1,234,567", add_commas_at_thousands(1234567u64));
        assert_eq!("12,345,678", add_commas_at_thousands(12345678usize));
    }

    #[test]
    fn negative_numbers_no_comma_after_minus_sign() {
        assert_eq!("-1", add_commas_at_thousands(-1));
        assert_eq!("-100", add_commas_at_thousands(-100));
        assert_eq!("-999", add_commas_at_thousands(-999));
        assert_eq!("-1,000", add_commas_at_thousands(-1000));
        assert_eq!("-100,000", add_commas_at_thousands(-100000i64));
        assert_eq!("-1,234,567", add_commas_at_thousands(-1234567));
    }
}
