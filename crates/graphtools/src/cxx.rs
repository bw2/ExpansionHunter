//! C++ standard-library semantics that graph-tools relies on: `std::stoi` prefix parsing and `std::string::substr`
//! clamping.

use crate::error::{Error, Result};

/// `std::stoi`: skips C `isspace` characters, accepts one optional sign, then the longest run of decimal digits; trailing
/// characters are ignored. Fails if no digit follows or the value does not fit in an `i32`, with libstdc++'s `what()`
/// text for both `invalid_argument` and `out_of_range`.
pub(crate) fn stoi(text: &str) -> Result<i32> {
    let text = text.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
    let sign_length = usize::from(text.starts_with(['+', '-']));
    let digit_count = text[sign_length..]
        .bytes()
        .take_while(u8::is_ascii_digit)
        .count();
    // Without digits this parses "" or a sign, which fails
    text[..sign_length + digit_count]
        .parse()
        .map_err(|_| Error::new("stoi"))
}

/// `std::string::substr(pos, len)`: `len` is clamped to the end of the string.
///
/// # Panics
///
/// If `pos` is past the end of the string (C++ throws `std::out_of_range`), which only happens when an alignment
/// does not fit its sequences, that is, on an internal bug.
pub(crate) fn substr(text: &str, pos: usize, len: usize) -> &str {
    assert!(
        pos <= text.len(),
        "substr: position {pos} is past the end of a string of length {}",
        text.len()
    );
    &text[pos..pos + len.min(text.len() - pos)]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integer_prefix_parsing_matches_stoi() {
        assert_eq!(Ok(3), stoi("3"));
        assert_eq!(Ok(12), stoi(" \t12abc"));
        assert_eq!(Ok(-7), stoi("-7"));
        assert_eq!(Ok(5), stoi("+5"));
        assert!(stoi("").is_err());
        assert!(stoi("-").is_err());
        assert!(stoi("abc").is_err());
        assert!(stoi("2147483648").is_err());
    }

    #[test]
    fn substr_clamps_length() {
        assert_eq!("CD", substr("ABCD", 2, 10));
        assert_eq!("", substr("ABCD", 4, 1));
        assert_eq!("B", substr("ABCD", 1, 1));
    }
}
