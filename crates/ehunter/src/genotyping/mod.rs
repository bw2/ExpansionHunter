//! Genotyping math: STR alignment summaries, the alignment matrix, fragment likelihoods, the one- and two-allele STR
//! genotypers, and the small-variant genotyper and allele checker (port of `genotyping/*`).

pub mod align_matrix;
pub mod align_matrix_filtering;
pub mod allele_checker;
pub mod frag_logliks;
pub mod one_allele_str_genotyper;
pub mod repeat_genotype;
pub mod small_variant_genotype;
pub mod small_variant_genotyper;
pub mod str_align;
pub mod str_genotyper;
pub mod two_allele_str_genotyper;

#[cfg(test)]
pub(crate) mod test_util {
    use graphtools::graphalign::graph_alignment_operations::decode_graph_alignment;
    use graphtools::{Graph, GraphAlignment};

    /// The graph of the regex `<left>(<motif>)*<right>`: nodes 0 (left flank), 1 (repeat unit with a self-loop) and
    /// 2 (right flank), as `makeRegionGraph(decodeFeaturesFromRegex(...))` builds it in the C++ tests
    pub(crate) fn str_graph(left_flank: &str, motif: &str, right_flank: &str) -> Graph {
        graphtools::test_support::make_str_graph(left_flank, motif, right_flank)
    }

    /// `decodeGraphAlignment` for test inputs, which are always well formed
    pub(crate) fn align(first_node_start: i32, graph_cigar: &str, graph: &Graph) -> GraphAlignment {
        decode_graph_alignment(first_node_start, graph_cigar, graph).expect("valid graph CIGAR")
    }
}
