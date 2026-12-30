//! String and nucleotide-sequence helpers (port of graph-tools `SequenceOperations.hh/.cpp`).

use crate::error::{Error, Result};

/// Returns the reversed sequence (port of graph-tools `SequenceOperations.hh:47-51`). Reverses characters rather
/// than bytes so the result stays valid UTF-8; the two are the same for the ASCII sequences graph-tools handles.
pub fn reverse_string(seq: &str) -> String {
    seq.chars().rev().collect()
}

/// Port of graph-tools `SequenceOperations.cpp:60-103`
const fn complement_base(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'a' => b't',
        b'C' => b'G',
        b'c' => b'g',
        b'G' => b'C',
        b'g' => b'c',
        b'T' => b'A',
        b't' => b'a',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'S' => b'S',
        b'W' => b'W',
        b'B' => b'V',
        b'D' => b'H',
        b'H' => b'D',
        b'V' => b'B',
        _ => b'N',
    }
}

/// Returns the reverse complement; every byte without a complement (including each byte of a non-ASCII character)
/// becomes N (port of graph-tools `SequenceOperations.cpp:105-110`)
pub fn reverse_complement(seq: &str) -> String {
    /// `complement_base` of every byte
    const COMPLEMENTS: [u8; 256] = {
        let mut complements = [0; 256];
        let mut base = 0;
        while base < 256 {
            complements[base] = complement_base(base as u8);
            base += 1;
        }
        complements
    };
    let complement: Vec<u8> = seq
        .bytes()
        .rev()
        .map(|base| COMPLEMENTS[usize::from(base)])
        .collect();
    String::from_utf8(complement).expect("complements are ASCII")
}

/// `kSymbolExpansion` lookup: the nucleotides each reference symbol matches (port of graph-tools
/// `SequenceOperations.cpp:112-115`)
const fn symbol_expansion(symbol: u8) -> Option<&'static str> {
    Some(match symbol {
        b'A' => "A",
        b'C' => "C",
        b'T' => "T",
        b'G' => "G",
        b'R' => "AG",
        b'Y' => "CT",
        b'K' => "GT",
        b'M' => "AC",
        b'S' => "CG",
        b'W' => "AT",
        b'B' => "CGT",
        b'D' => "AGT",
        b'H' => "ACT",
        b'V' => "ACG",
        b'N' => "ACGT",
        b'X' => "X",
        _ => return None,
    })
}

/// Port of graph-tools `SequenceOperations.cpp:122-139`
pub(crate) fn has_expandable_symbols(seq: &str) -> bool {
    /// Whether each byte is a symbol that expands to more than one nucleotide
    const IS_EXPANDABLE: [bool; 256] = {
        let mut is_expandable = [false; 256];
        let mut symbol = 0;
        while symbol < 256 {
            if let Some(expansion) = symbol_expansion(symbol as u8) {
                is_expandable[symbol] = expansion.len() > 1;
            }
            symbol += 1;
        }
        is_expandable
    };
    seq.bytes().any(|symbol| IS_EXPANDABLE[usize::from(symbol)])
}

/// Fails where [`expand_reference_sequence`] would, without building the expansions: when the sequence has a
/// degenerate symbol and a symbol that is not a reference symbol (such as a lowercase base); the error names the first
/// such symbol
pub fn check_reference_sequence_expandable(seq: &str) -> Result<()> {
    if has_expandable_symbols(seq) {
        for symbol in seq.bytes() {
            expand_reference_symbol(symbol)?;
        }
    }
    Ok(())
}

/// Checks if the sequence consists of uppercase A, C, G and T (port of graph-tools `SequenceOperations.cpp:141-151`)
pub fn check_if_nucleotide_reference_sequence(seq: &str) -> bool {
    seq.bytes()
        .all(|symbol| matches!(symbol, b'A' | b'C' | b'T' | b'G'))
}

/// Expands a reference symbol into the nucleotides it matches (port of graph-tools `SequenceOperations.cpp:167-175`)
pub fn expand_reference_symbol(symbol: u8) -> Result<&'static str> {
    symbol_expansion(symbol).ok_or_else(|| {
        Error::new(format!(
            "Symbol {} is not a valid reference symbol",
            char::from(symbol)
        ))
    })
}

/// Expands a reference sequence into every nucleotide sequence it matches, in the C++ order. A sequence without
/// degenerate symbols is returned as is, without validating its symbols (port of graph-tools
/// `SequenceOperations.cpp:177-212`).
pub fn expand_reference_sequence(seq: &str) -> Result<Vec<String>> {
    if !has_expandable_symbols(seq) {
        return Ok(vec![seq.to_string()]);
    }
    let mut expanded_sequences = vec![String::with_capacity(2 * seq.len())];

    for symbol in seq.bytes() {
        let expansions = expand_reference_symbol(symbol)?.as_bytes();

        // First expansion: append to all
        for expanded_sequence in &mut expanded_sequences {
            expanded_sequence.push(char::from(expansions[0]));
        }

        // More than one expansion: create an expanded copy for each of them
        let sequences_to_expand = expanded_sequences.len();
        for &expansion in &expansions[1..] {
            for to_copy_pos in 0..sequences_to_expand {
                let mut to_copy = expanded_sequences[to_copy_pos].clone();
                to_copy.pop();
                to_copy.push(char::from(expansion));
                expanded_sequences.push(to_copy);
            }
        }
    }
    Ok(expanded_sequences)
}

#[cfg(test)]
mod tests {
    use super::*;

    // Port of graph-tools tests/SequenceOperationsTest.cpp

    #[test]
    fn checking_sequence_composition_typical_sequences_composition_determined() {
        let reference_nucleotide_sequence = "ACTG";
        let reference_sequence = "ACWG";

        assert!(check_if_nucleotide_reference_sequence(
            reference_nucleotide_sequence
        ));
        assert!(!check_if_nucleotide_reference_sequence(reference_sequence));
    }

    #[test]
    fn expanding_degenerate_symbols_typical_symbol_symbol_expanded() {
        let symbol_expansions = [
            (b'A', "A"),
            (b'C', "C"),
            (b'T', "T"),
            (b'G', "G"),
            (b'R', "AG"),
            (b'Y', "CT"),
            (b'K', "GT"),
            (b'M', "AC"),
            (b'S', "CG"),
            (b'W', "AT"),
            (b'B', "CGT"),
            (b'D', "AGT"),
            (b'H', "ACT"),
            (b'V', "ACG"),
            (b'N', "ACGT"),
            (b'X', "X"),
        ];
        for (symbol, expansion) in symbol_expansions {
            assert_eq!(Ok(expansion), expand_reference_symbol(symbol));
        }
    }

    #[test]
    fn expanding_degenerate_symbols_non_reference_symbol_exception_thrown() {
        assert!(expand_reference_symbol(b'a').is_err());
    }

    #[test]
    fn expanding_degenerate_sequences_sequence_with_degenerate_bases_sequence_expanded() {
        // The C++ test pre-fills its output vector with the expected value, so it passes even if nothing is expanded;
        // here the output is fresh
        let expected_expansion = vec!["AAG", "GAG", "AAT", "GAT"];
        assert_eq!(
            expected_expansion,
            expand_reference_sequence("RAK").unwrap()
        );
    }

    #[test]
    fn reverse_complementing_sequences_typical_query_and_reference_sequences_reverse_complemented()
    {
        assert_eq!("AAGGCGAT", reverse_complement("ATCGCCTT"));
        assert_eq!("aaggcgat", reverse_complement("atcgcctt"));
        assert_eq!("RYKMSWBDHVN", reverse_complement("NBDHVWSKMRY"));
    }

    // Not in the C++ suite: the unvalidated pass-through of sequences without degenerate symbols

    #[test]
    fn expand_reference_sequence_edge_cases() {
        assert_eq!(vec!["ZZZ"], expand_reference_sequence("ZZZ").unwrap());
        assert!(expand_reference_sequence("Na").is_err());
        assert_eq!(vec!["AC", "TC"], expand_reference_sequence("WC").unwrap());
    }
}
