//! The LocusStructure grammar: tokenizing a structure such as `ATGC(CAG)+GTCG(AAA|TTT)(AGTC)?(CAG)*` and turning
//! the tokens into a graph blueprint (port of `io/GraphBlueprint.{hh,cpp}`).

use std::fmt;

use graphtools::NodeId;

use crate::{Error, Result};

/// The kinds of LocusStructure features (`io/GraphBlueprint.hh:35-44`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum GraphBlueprintFeatureType {
    LeftFlank,
    RightFlank,
    SkippableRepeat,
    UnskippableRepeat,
    InsertionOrDeletion,
    Swap,
    Interruption,
}

impl fmt::Display for GraphBlueprintFeatureType {
    /// `io/GraphBlueprint.cpp:159-189`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            GraphBlueprintFeatureType::LeftFlank => "GraphBlueprintFeatureType::kLeftFlank",
            GraphBlueprintFeatureType::RightFlank => "GraphBlueprintFeatureType::kRightFlank",
            GraphBlueprintFeatureType::InsertionOrDeletion => {
                "GraphBlueprintFeatureType::kInsertionOrDeletion"
            }
            GraphBlueprintFeatureType::Interruption => "GraphBlueprintFeatureType::kInterruption",
            GraphBlueprintFeatureType::SkippableRepeat => {
                "GraphBlueprintFeatureType::kSkippableRepeat"
            }
            GraphBlueprintFeatureType::UnskippableRepeat => {
                "GraphBlueprintFeatureType::kUnskippableRepeat"
            }
            GraphBlueprintFeatureType::Swap => "GraphBlueprintFeatureType::kSwap",
        })
    }
}

/// Whether a feature of this type is a variant (`io/GraphBlueprint.cpp:254-274`).
pub fn does_feature_define_variant(feature_type: GraphBlueprintFeatureType) -> bool {
    match feature_type {
        GraphBlueprintFeatureType::InsertionOrDeletion
        | GraphBlueprintFeatureType::SkippableRepeat
        | GraphBlueprintFeatureType::UnskippableRepeat
        | GraphBlueprintFeatureType::Swap => true,
        GraphBlueprintFeatureType::LeftFlank
        | GraphBlueprintFeatureType::RightFlank
        | GraphBlueprintFeatureType::Interruption => false,
    }
}

/// Whether a path through the graph may skip a feature of this type (`io/GraphBlueprint.cpp:191-207`).
pub fn is_skippable(feature_type: GraphBlueprintFeatureType) -> bool {
    matches!(
        feature_type,
        GraphBlueprintFeatureType::SkippableRepeat | GraphBlueprintFeatureType::InsertionOrDeletion
    )
}

/// A feature type with the sequence of each of its nodes (`io/GraphBlueprint.hh:46`).
pub type FeatureTypeAndSequences = (GraphBlueprintFeatureType, Vec<String>);

/// The bases allowed in a LocusStructure: upper-case IUPAC codes (`io/GraphBlueprint.cpp:37`).
const BASE_SYMBOLS: &[u8] = b"ACGTBDHKMNSRVWY";

fn is_count_quantifier(symbol: u8) -> bool {
    b"*+?".contains(&symbol)
}

/// Whether `sequence` is a non-empty run of IUPAC bases (`io/GraphBlueprint.cpp:39-42`).
fn is_iupac_sequence(sequence: &str) -> bool {
    !sequence.is_empty()
        && sequence
            .bytes()
            .all(|symbol| BASE_SYMBOLS.contains(&symbol))
}

/// Splits a LocusStructure into tokens. A token ends at the last symbol, at a quantifier (`*`, `+`, `?`), at a `)`
/// that no quantifier follows, and before a `(`. Port of `tokenizeRegex` and `TokenizationHelper`
/// (`io/GraphBlueprint.cpp:46-118`).
pub fn tokenize_regex(regex: &str) -> Vec<String> {
    let symbols = regex.as_bytes();
    let is_token_terminator = |index: usize| {
        let symbol = symbols[index];
        match symbols.get(index + 1) {
            None => true,
            Some(_) if is_count_quantifier(symbol) => true,
            Some(&next) => (symbol == b')' && !is_count_quantifier(next)) || next == b'(',
        }
    };
    let mut tokens = Vec::new();
    let mut token_start = 0;
    for index in 0..symbols.len() {
        if is_token_terminator(index) {
            // Tokens end after an ASCII symbol or before '(', so they always end on a character boundary
            tokens.push(regex[token_start..=index].to_string());
            token_start = index + 1;
        }
    }
    tokens
}

/// Parses one token (`TokenParser::parse`, `io/GraphBlueprint.cpp:120-157`): `(S)?` is an insertion/deletion, `(S)*`
/// a skippable repeat, `(S)+` an unskippable repeat, `(S1|S2)` a swap, and a bare `S` an interruption, where S, S1 and
/// S2 are non-empty runs of upper-case IUPAC bases.
pub fn parse_token(token: &str) -> Result<FeatureTypeAndSequences> {
    let symbols = token.as_bytes();
    let len = symbols.len();
    if len >= 4 && symbols[0] == b'(' && symbols[len - 2] == b')' {
        let quantifier = symbols[len - 1];
        let sequence = &token[1..len - 2];
        if is_count_quantifier(quantifier) && is_iupac_sequence(sequence) {
            let feature_type = match quantifier {
                b'?' => GraphBlueprintFeatureType::InsertionOrDeletion,
                b'*' => GraphBlueprintFeatureType::SkippableRepeat,
                _ => GraphBlueprintFeatureType::UnskippableRepeat,
            };
            return Ok((feature_type, vec![sequence.to_string()]));
        }
    } else if len >= 5 && symbols[0] == b'(' && symbols[len - 1] == b')' {
        if let Some((first, second)) = token[1..len - 1].split_once('|') {
            if is_iupac_sequence(first) && is_iupac_sequence(second) {
                return Ok((
                    GraphBlueprintFeatureType::Swap,
                    vec![first.to_string(), second.to_string()],
                ));
            }
        }
    } else if is_iupac_sequence(token) {
        return Ok((
            GraphBlueprintFeatureType::Interruption,
            vec![token.to_string()],
        ));
    }
    Err(Error::unusable_locus(
        "locus_definition_invalid_locus_structure",
        format!("Could not parse the token {token}"),
    ))
}

/// One LocusStructure feature with its sequences and the ids of the graph nodes they become
/// (`io/GraphBlueprint.hh:61-73`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GraphBlueprintFeature {
    pub feature_type: GraphBlueprintFeatureType,
    pub sequences: Vec<String>,
    pub node_ids: Vec<NodeId>,
}

/// The features of a LocusStructure, in order (`io/GraphBlueprint.hh:75`).
pub type GraphBlueprint = Vec<GraphBlueprintFeature>;

/// Parses a LocusStructure into a blueprint. A leading or trailing interruption is a flank, and node ids are assigned
/// consecutively from 0, one per sequence. Port of `decodeFeaturesFromRegex` (`io/GraphBlueprint.cpp:209-252`).
pub fn decode_features_from_regex(regex: &str) -> Result<GraphBlueprint> {
    let tokens = tokenize_regex(regex);
    let mut blueprint = GraphBlueprint::with_capacity(tokens.len());
    let mut first_unused_node_id: NodeId = 0;
    for (index, token) in tokens.iter().enumerate() {
        let (mut feature_type, sequences) = parse_token(token)?;
        if feature_type == GraphBlueprintFeatureType::Interruption {
            if index == 0 {
                feature_type = GraphBlueprintFeatureType::LeftFlank;
            } else if index == tokens.len() - 1 {
                feature_type = GraphBlueprintFeatureType::RightFlank;
            }
        }
        let node_ids =
            (first_unused_node_id..first_unused_node_id + sequences.len() as NodeId).collect();
        first_unused_node_id += sequences.len() as NodeId;
        blueprint.push(GraphBlueprintFeature {
            feature_type,
            sequences,
            node_ids,
        });
    }
    Ok(blueprint)
}

#[cfg(test)]
mod tests {
    use super::*;
    use GraphBlueprintFeatureType::*;

    // GraphBlueprintTest.cpp

    #[test]
    fn valid_strings_split() {
        let tokens = tokenize_regex("ATGC(CAG)+GTCG(AAA|TTT)(AGTC)?(CAG)*");
        let expected_tokens = ["ATGC", "(CAG)+", "GTCG", "(AAA|TTT)", "(AGTC)?", "(CAG)*"];
        assert_eq!(tokens, expected_tokens);
    }

    #[test]
    fn typical_tokens_parsed() {
        let parsed = |token| parse_token(token).unwrap();
        assert_eq!(
            parsed("(AGTC)?"),
            (InsertionOrDeletion, vec!["AGTC".to_string()])
        );
        assert_eq!(parsed("(CAG)*"), (SkippableRepeat, vec!["CAG".to_string()]));
        assert_eq!(
            parsed("(CAG)+"),
            (UnskippableRepeat, vec!["CAG".to_string()])
        );
        assert_eq!(parsed("GTCG"), (Interruption, vec!["GTCG".to_string()]));
        assert_eq!(
            parsed("(AAA|TTT)"),
            (Swap, vec!["AAA".to_string(), "TTT".to_string()])
        );

        // All IUPAC codes [ACGTBDHKMNSRVWY] accepted; invalid tokens rejected
        assert_eq!(
            parsed("(ACGTBDHKMNSRVWY)*"),
            (SkippableRepeat, vec!["ACGTBDHKMNSRVWY".to_string()])
        );
        for invalid in ["", "()*", "(|A)", "(A|)", "(A|C|G)", "(cag)*", "(CAGX)*"] {
            assert!(parse_token(invalid).is_err(), "{invalid}");
        }
    }

    // Rust-only tests

    #[test]
    fn flanks_and_node_ids_are_assigned() {
        let blueprint = decode_features_from_regex("ATGC(CAG)+(AAA|TTT)GTCG").unwrap();
        let types: Vec<_> = blueprint
            .iter()
            .map(|feature| feature.feature_type)
            .collect();
        assert_eq!(types, [LeftFlank, UnskippableRepeat, Swap, RightFlank]);
        let node_ids: Vec<_> = blueprint
            .iter()
            .map(|feature| feature.node_ids.clone())
            .collect();
        assert_eq!(node_ids, [vec![0], vec![1], vec![2, 3], vec![4]]);
    }

    #[test]
    fn a_lone_interruption_is_a_left_flank() {
        let blueprint = decode_features_from_regex("CAG").unwrap();
        assert_eq!(blueprint[0].feature_type, LeftFlank);
        assert!(decode_features_from_regex("").unwrap().is_empty());
    }

    #[test]
    fn unparsable_tokens_are_errors() {
        assert_eq!(
            decode_features_from_regex("(CAG)*(cag)*")
                .unwrap_err()
                .to_string(),
            "Could not parse the token (cag)*"
        );
        assert_eq!(tokenize_regex("(CAG)(CCG)"), ["(CAG)", "(CCG)"]);
        assert!(decode_features_from_regex("(CAG)(CCG)").is_err());
    }

    #[test]
    fn feature_types_are_classified() {
        assert!(does_feature_define_variant(Swap));
        assert!(!does_feature_define_variant(Interruption));
        assert!(is_skippable(InsertionOrDeletion));
        assert!(!is_skippable(UnskippableRepeat));
        assert_eq!(
            SkippableRepeat.to_string(),
            "GraphBlueprintFeatureType::kSkippableRepeat"
        );
    }
}
