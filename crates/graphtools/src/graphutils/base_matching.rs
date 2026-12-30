//! Reference/query base codes and matching rules (port of graph-tools `BaseMatching.hh`).
//!
//! Query side: only A/C/G/T in either case are bases; everything else, including N, is coded X and mismatches
//! everything. Reference side: uppercase IUPAC codes match their bases, lowercase a/c/g/t match like uppercase, and
//! every other symbol (including lowercase IUPAC codes) is coded X.

/// Base codes (port of graph-tools `BaseMatching.hh:30-58`)
pub mod codes {
    pub type BaseCode = u8;

    // Core base codes
    pub const A: BaseCode = 0;
    pub const C: BaseCode = 1;
    pub const G: BaseCode = 2;
    pub const T: BaseCode = 3;
    pub const X: BaseCode = 4;

    // Degenerate base codes
    pub const B: BaseCode = 5;
    pub const D: BaseCode = 6;
    pub const H: BaseCode = 7;
    pub const K: BaseCode = 8;
    pub const M: BaseCode = 9;
    pub const N: BaseCode = 10;
    pub const R: BaseCode = 11;
    pub const S: BaseCode = 12;
    pub const V: BaseCode = 13;
    pub const W: BaseCode = 14;
    pub const Y: BaseCode = 15;

    pub const MAX_QUERY_BASE_CODE: i32 = 4;
    pub const MAX_REFERENCE_BASE_CODE: i32 = 15;
}

use codes::BaseCode;

const fn make_reference_base_encoding_table() -> [BaseCode; 256] {
    let mut table = [codes::X; 256];
    table[b'A' as usize] = codes::A;
    table[b'B' as usize] = codes::B;
    table[b'C' as usize] = codes::C;
    table[b'D' as usize] = codes::D;
    table[b'G' as usize] = codes::G;
    table[b'H' as usize] = codes::H;
    table[b'K' as usize] = codes::K;
    table[b'M' as usize] = codes::M;
    table[b'N' as usize] = codes::N;
    table[b'R' as usize] = codes::R;
    table[b'S' as usize] = codes::S;
    table[b'T' as usize] = codes::T;
    table[b'V' as usize] = codes::V;
    table[b'W' as usize] = codes::W;
    table[b'Y' as usize] = codes::Y;
    table[b'a' as usize] = codes::A;
    table[b'c' as usize] = codes::C;
    table[b'g' as usize] = codes::G;
    table[b't' as usize] = codes::T;
    table
}

const fn make_query_base_encoding_table() -> [BaseCode; 256] {
    let mut table = [codes::X; 256];
    table[b'A' as usize] = codes::A;
    table[b'C' as usize] = codes::C;
    table[b'G' as usize] = codes::G;
    table[b'T' as usize] = codes::T;
    table[b'a' as usize] = codes::A;
    table[b'c' as usize] = codes::C;
    table[b'g' as usize] = codes::G;
    table[b't' as usize] = codes::T;
    table
}

/// Port of graph-tools `BaseMatching.hh:63-73`
pub const REFERENCE_BASE_ENCODING_TABLE: [BaseCode; 256] = make_reference_base_encoding_table();

/// Port of graph-tools `BaseMatching.hh:75-84`
pub const QUERY_BASE_ENCODING_TABLE: [BaseCode; 256] = make_query_base_encoding_table();

/// Standard matching rules for degenerate bases; the X query code mismatches everything (port of graph-tools
/// `BaseMatching.hh:86-109`). Rows are reference codes, columns are query codes A, C, G, T, X.
#[rustfmt::skip]
pub const REFERENCE_QUERY_CODE_MATCH_LOOKUP_TABLE: [[bool; codes::MAX_QUERY_BASE_CODE as usize + 1];
    codes::MAX_REFERENCE_BASE_CODE as usize + 1] = [
    //   A      C      G      T      X
    [true,  false, false, false, false], // A
    [false, true,  false, false, false], // C
    [false, false, true,  false, false], // G
    [false, false, false, true,  false], // T
    [false, false, false, false, false], // X
    [false, true,  true,  true,  false], // B
    [true,  false, true,  true,  false], // D
    [true,  true,  false, true,  false], // H
    [false, false, true,  true,  false], // K
    [true,  true,  false, false, false], // M
    [true,  true,  true,  true,  false], // N
    [true,  false, true,  false, false], // R
    [false, true,  true,  false, false], // S
    [true,  true,  true,  false, false], // V
    [true,  false, false, true,  false], // W
    [false, true,  false, true,  false], // Y
];

/// Port of graph-tools `BaseMatching.hh:112`
pub fn encode_reference_base(base: u8) -> BaseCode {
    REFERENCE_BASE_ENCODING_TABLE[usize::from(base)]
}

/// Port of graph-tools `BaseMatching.hh:114`
pub fn encode_query_base(base: u8) -> BaseCode {
    QUERY_BASE_ENCODING_TABLE[usize::from(base)]
}

/// Port of graph-tools `BaseMatching.hh:126-133`
pub fn check_if_reference_base_code_matches_query_base_code(
    reference_code: BaseCode,
    query_code: BaseCode,
) -> bool {
    REFERENCE_QUERY_CODE_MATCH_LOOKUP_TABLE[usize::from(reference_code)][usize::from(query_code)]
}

/// Port of graph-tools `BaseMatching.hh:135-138`
pub fn check_if_reference_base_matches_query_base(reference_base: u8, query_base: u8) -> bool {
    check_if_reference_base_code_matches_query_base_code(
        encode_reference_base(reference_base),
        encode_query_base(query_base),
    )
}

/// Port of graph-tools `BaseMatching.hh:147-163`
pub fn check_if_reference_and_query_sequences_match(reference: &str, query: &str) -> bool {
    reference.len() == query.len()
        && reference
            .bytes()
            .zip(query.bytes())
            .all(|(reference_base, query_base)| {
                check_if_reference_base_matches_query_base(reference_base, query_base)
            })
}

#[cfg(test)]
mod tests {
    use super::*;

    // Port of graph-tools tests/BaseMatchingTest.cpp

    #[test]
    fn matching_bases_core_bases_matched() {
        assert!(check_if_reference_base_matches_query_base(b'A', b'A'));
        assert!(check_if_reference_base_matches_query_base(b'T', b't'));
        assert!(check_if_reference_base_matches_query_base(b'c', b'C'));
        assert!(check_if_reference_base_matches_query_base(b'G', b'g'));

        assert!(!check_if_reference_base_matches_query_base(b'T', b'c'));
    }

    #[test]
    fn matching_bases_degenerate_bases_matched() {
        assert!(check_if_reference_base_matches_query_base(b'Y', b'c'));
        assert!(check_if_reference_base_matches_query_base(b'Y', b'T'));
        assert!(check_if_reference_base_matches_query_base(b'W', b'a'));
        assert!(check_if_reference_base_matches_query_base(b'N', b'A'));

        assert!(!check_if_reference_base_matches_query_base(b'Y', b'a'));
    }

    #[test]
    fn matching_strings_typical_strings_matched() {
        assert!(check_if_reference_and_query_sequences_match(
            "RRTCS", "AaTCG"
        ));
        assert!(!check_if_reference_and_query_sequences_match("WG", "CG"));
        assert!(!check_if_reference_and_query_sequences_match("CC", "CCC"));
    }

    // Not in the C++ suite: the tables, dumped from the compiled C++ (one hex digit per ASCII code, and one 5-bit row
    // per reference code), must match byte for byte

    #[test]
    fn encoding_and_match_tables_match_cpp() {
        let reference_dump = "4444444444444444444444444444444444444444444444444444444444444444\
                              40516442744849a444bc34de4f44444440414442444444444444344444444444\
                              4444444444444444444444444444444444444444444444444444444444444444\
                              4444444444444444444444444444444444444444444444444444444444444444";
        let query_dump = "4444444444444444444444444444444444444444444444444444444444444444\
                          4041444244444444444434444444444440414442444444444444344444444444\
                          4444444444444444444444444444444444444444444444444444444444444444\
                          4444444444444444444444444444444444444444444444444444444444444444";
        let match_dump = "10000 01000 00100 00010 00000 01110 10110 11010 00110 11000 11110 10100 01100 11100 10010 01010";

        let to_hex = |table: &[BaseCode; 256]| {
            table
                .iter()
                .map(|code| format!("{code:x}"))
                .collect::<String>()
        };
        assert_eq!(reference_dump, to_hex(&REFERENCE_BASE_ENCODING_TABLE));
        assert_eq!(query_dump, to_hex(&QUERY_BASE_ENCODING_TABLE));
        let match_rows = REFERENCE_QUERY_CODE_MATCH_LOOKUP_TABLE
            .iter()
            .map(|row| {
                row.iter()
                    .map(|&matches| if matches { '1' } else { '0' })
                    .collect::<String>()
            })
            .collect::<Vec<_>>()
            .join(" ");
        assert_eq!(match_dump, match_rows);
    }
}
