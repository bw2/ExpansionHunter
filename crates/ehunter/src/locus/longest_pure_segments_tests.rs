//! Tests of the longest pure segments (port of `ehunter/tests/LongestPureSegmentsTest.cpp`).

use std::collections::BTreeMap;

use super::*;

fn repeat(unit: &str, times: usize) -> String {
    unit.repeat(times)
}

/// Motif counts of one group, keyed by motif ID, each seen in the given number of reads
fn make_counts(occurrences_by_motif_id: &[(i32, i32)], reads: i32) -> MotifCompositionCounts {
    MotifCompositionCounts {
        motifs: occurrences_by_motif_id
            .iter()
            .map(|&(motif_id, occurrences)| (motif_id, (occurrences, reads)))
            .collect(),
        ..MotifCompositionCounts::default()
    }
}

fn make_composition(motifs: &[&str], locus_counts: MotifCompositionCounts) -> MotifComposition {
    MotifComposition {
        motifs: motifs.iter().map(|motif| motif.to_string()).collect(),
        locus: locus_counts,
        ..MotifComposition::default()
    }
}

fn make_composition_with_allele_groups(
    motifs: &[&str],
    locus_counts: MotifCompositionCounts,
    allele1: MotifCompositionCounts,
    allele2: MotifCompositionCounts,
) -> MotifComposition {
    MotifComposition {
        has_allele_blocks: true,
        allele1,
        allele2,
        ..make_composition(motifs, locus_counts)
    }
}

/// A genotype with the given allele sizes (short allele first) and confidence intervals; an empty interval list means
/// each interval is the allele's size alone
fn make_genotype(motif_size: i32, sizes: &[i32], intervals: &[(i32, i32)]) -> RepeatGenotype {
    let mut genotype = RepeatGenotype::new(motif_size, sizes).unwrap();
    if let (Some(&(short_start, short_end)), Some(&(long_start, long_end))) =
        (intervals.first(), intervals.last())
    {
        genotype.set_short_allele_size_in_units_ci(short_start, short_end);
        genotype.set_long_allele_size_in_units_ci(long_start, long_end);
    }
    genotype
}

struct Call {
    consensuses: Vec<String>,
    composition: MotifComposition,
    genotype: RepeatGenotype,
    parts_missing: Vec<PartsOfAlleleMissingFromConsensus>,
    read_support: Vec<String>,
    /// A base is trusted within 30 bp of either end
    read_length: i32,
    is_fast_path_call: bool,
}

impl Call {
    fn new(
        consensuses: &[String],
        composition: MotifComposition,
        genotype: RepeatGenotype,
    ) -> Self {
        Self {
            consensuses: consensuses.to_vec(),
            composition,
            genotype,
            parts_missing: Vec::new(),
            read_support: Vec::new(),
            read_length: 40,
            is_fast_path_call: false,
        }
    }
}

/// Each written motif's values as "<LPS> <range>", with the alleles separated by "/" and "." for an unknown LPS, as the
/// C++ JSON writer formats them; every base of each consensus is
/// supported by 9 reads unless the call gives the read support, and no part of an allele is missing unless it says so
fn estimate(call: &Call) -> BTreeMap<String, String> {
    let mut parts_missing = call.parts_missing.clone();
    if parts_missing.is_empty() {
        parts_missing.resize(
            call.consensuses.len(),
            PartsOfAlleleMissingFromConsensus::default(),
        );
    }
    let mut read_support = call.read_support.clone();
    if read_support.is_empty() {
        read_support = call
            .consensuses
            .iter()
            .map(|consensus| "9".repeat(consensus.len()))
            .collect();
    }
    let segments = estimate_longest_pure_segments(
        &call.consensuses,
        &read_support,
        &parts_missing,
        &call.composition,
        &call.genotype,
        call.read_length,
        call.is_fast_path_call,
    );
    segments
        .into_iter()
        .map(|MotifLongestPureSegments { motif, alleles }| {
            let lps: Vec<String> = alleles
                .iter()
                .map(|segment| segment.lps.map_or(".".to_string(), |lps| lps.to_string()))
                .collect();
            let ranges: Vec<String> = alleles
                .iter()
                .map(|segment| format!("{}-{}", segment.lowest_lps, segment.highest_lps))
                .collect();
            (motif, format!("{} {}", lps.join("/"), ranges.join("/")))
        })
        .collect()
}

fn values(entries: &[(&str, &str)]) -> BTreeMap<String, String> {
    entries
        .iter()
        .map(|&(motif, value)| (motif.to_string(), value.to_string()))
        .collect()
}

/// Units missing at the edges, all of which continue the repeat's period
fn units_missing_at_the_edges(left: i32, right: i32) -> PartsOfAlleleMissingFromConsensus {
    PartsOfAlleleMissingFromConsensus {
        units_missing_at_the_left_edge: left,
        units_missing_at_the_right_edge: right,
        units_missing_at_the_left_edge_that_continue_the_period: left,
        units_missing_at_the_right_edge_that_continue_the_period: right,
        interrupting_indels: Vec::new(),
    }
}

fn evidence(
    total_reads: i32,
    total_spanning_reads: i32,
    max_runs: &[i32],
    spanning_max_runs: &[i32],
    truncated_max_runs: &[i32],
) -> MotifReadRunEvidence {
    MotifReadRunEvidence {
        max_run_per_read: max_runs.to_vec(),
        spanning_max_run_per_read: spanning_max_runs.to_vec(),
        max_truncated_run_per_read: truncated_max_runs.to_vec(),
        total_reads_in_group: total_reads,
        total_spanning_reads_in_group: total_spanning_reads,
        run_in_spanning_consensus: None,
    }
}

#[test]
fn heterozygous_call_uses_each_alleles_counts() {
    let short_allele = repeat("CAG", 4) + "CAA" + &repeat("CAG", 3);
    // A full-genotyper call: allele 1's range also reaches what its counts allow (CAG is 5/6 of its units, so up to 7
    // of its 8 units). CAA, whose LPS of 1 is below the minimum of 3, is no allele's main motif, so it is not written.
    let call = Call::new(
        &[short_allele, repeat("CAG", 40)],
        make_composition_with_allele_groups(
            &["CAG", "CAA"],
            make_counts(&[(1, 500), (2, 10)], 1),
            make_counts(&[(1, 50), (2, 10)], 1),
            make_counts(&[(1, 450)], 1),
        ),
        make_genotype(3, &[8, 40], &[]),
    );
    assert_eq!(estimate(&call), values(&[("CAG", "4/40 4-7/10-40")]));
}

#[test]
fn homozygous_call_gives_both_alleles_its_consensus_values() {
    let consensus = repeat("CAG", 4) + "CAA" + &repeat("CAG", 3);
    // The counts allow a CAG run of up to 7 of the 8 units (7/8 of the counted units are CAG)
    let call = Call::new(
        &[consensus.clone(), consensus],
        make_composition(&["CAG", "CAA"], make_counts(&[(1, 70), (2, 10)], 1)),
        make_genotype(3, &[8, 8], &[]),
    );
    assert_eq!(estimate(&call), values(&[("CAG", "4/4 4-7/4-7")]));
}

#[test]
fn homozygous_alleles_get_their_own_interval_upper_ends() {
    let call = Call::new(
        &[repeat("CAG", 40), repeat("CAG", 40)],
        make_composition(&["CAG"], make_counts(&[(1, 500)], 1)),
        make_genotype(3, &[40, 40], &[(38, 42), (40, 45)]),
    );
    assert_eq!(estimate(&call)["CAG"], "40/40 10-42/10-45");
}

#[test]
fn hemizygous_call_has_one_value() {
    let call = Call::new(
        &[repeat("CAG", 6)],
        make_composition(&["CAG"], make_counts(&[(1, 60)], 1)),
        make_genotype(3, &[6], &[]),
    );
    assert_eq!(estimate(&call), values(&[("CAG", "6 6-6")]));
}

#[test]
fn allele_without_assigned_reads_gets_consensus_only_values() {
    let call = Call::new(
        &[repeat("CAG", 30), repeat("CAG", 40)],
        make_composition_with_allele_groups(
            &["CAG"],
            make_counts(&[(1, 500)], 1),
            MotifCompositionCounts::default(),
            make_counts(&[(1, 450)], 1),
        ),
        make_genotype(3, &[30, 40], &[]),
    );
    assert_eq!(estimate(&call)["CAG"], "10/40 10-30/10-40");
}

#[test]
fn heterozygous_call_without_allele_groups_uses_the_locus_counts() {
    // Both alleles have an untrusted middle, which the locus counts (only CAG) fill in
    let call = Call::new(
        &[repeat("CAG", 30), repeat("CAG", 31)],
        make_composition(&["CAG"], make_counts(&[(1, 610)], 1)),
        make_genotype(3, &[30, 31], &[]),
    );
    assert_eq!(estimate(&call)["CAG"], "30/31 10-30/10-31");
}

#[test]
fn per_allele_inputs_of_the_wrong_size_give_nothing() {
    let call = Call::new(
        &[repeat("CAG", 8)],
        make_composition(&["CAG"], make_counts(&[(1, 80)], 1)),
        make_genotype(3, &[8, 8], &[]),
    );
    assert!(estimate(&call).is_empty());
    let call_without_counts = Call::new(
        &[repeat("CAG", 8)],
        make_composition(&["CAG"], MotifCompositionCounts::default()),
        make_genotype(3, &[8], &[]),
    );
    assert!(estimate(&call_without_counts).is_empty());
}

#[test]
fn motif_only_in_the_consensus_is_written() {
    // CAA is a motif at the locus (it is in the locus counts) but not in allele 1's counts. A full-genotyper call, so
    // the ranges also span what the counts allow: allele 1's counts have no CAA at all.
    let call = Call::new(
        &[repeat("CAA", 3) + &repeat("CAG", 5), repeat("CAG", 12)],
        make_composition_with_allele_groups(
            &["CAG", "CAA"],
            make_counts(&[(1, 500), (2, 5)], 1),
            make_counts(&[(1, 50)], 1),
            make_counts(&[(1, 450), (2, 5)], 1),
        ),
        make_genotype(3, &[8, 12], &[]),
    );
    assert_eq!(estimate(&call)["CAA"], "3/0 0-3/0-1");
}

#[test]
fn each_motif_is_scored_in_its_own_frame() {
    // The CAG units start at offset 0 and the GGA units after one extra base, at offset 1
    let consensus = repeat("CAG", 6) + "T" + &repeat("GGA", 4) + "GG";
    let mut call = Call::new(
        &[consensus.clone(), consensus],
        make_composition(&["CAG", "GGA"], make_counts(&[(1, 60), (2, 40)], 1)),
        make_genotype(3, &[11, 11], &[]),
    );
    call.read_length = 100;
    let values = estimate(&call);
    assert_eq!(&values["CAG"][..4], "6/6 ");
    assert_eq!(&values["GGA"][..4], "4/4 ");
}

#[test]
fn range_is_widened_when_the_counts_hold_a_motif_the_consensus_lacks() {
    let counts = MotifCompositionCounts {
        motifs: [(1, (70, 10)), (2, (20, 5))].into_iter().collect(),
        ..MotifCompositionCounts::default()
    };
    let mut call = Call::new(
        &[repeat("CAG", 8), repeat("CAG", 8)],
        make_composition(&["CAG", "CTG"], counts),
        make_genotype(3, &[8, 8], &[(7, 9), (7, 10)]),
    );
    assert_eq!(estimate(&call)["CAG"], "8/8 1-9/1-10");
    // A missing motif seen in fewer than 3 reads does not make the consensus incomplete; the range then only spans
    // what the counts allow (CAG is 7/9 of the units: average run 6 of the 8, at most 7 of the 9 possible units)
    call.composition.locus.motifs.get_mut(&2).unwrap().1 = 2;
    assert_eq!(estimate(&call)["CAG"], "8/8 6-8/6-8");
}

#[test]
fn pooled_counts_are_checked_against_both_consensuses() {
    // The locus counts of a heterozygous call without allele groups pool both alleles, so CAA, seen only in allele 2,
    // does not make allele 1's pure consensus look incomplete: its range is only widened by the counts (CAG is
    // 255/315 of the units, so 8 of its 10)
    let counts = MotifCompositionCounts {
        motifs: [(1, (255, 30)), (2, (60, 15))].into_iter().collect(),
        ..MotifCompositionCounts::default()
    };
    let mut call = Call::new(
        &[repeat("CAG", 10), repeat("CAG", 7) + &repeat("CAA", 4)],
        make_composition(&["CAG", "CAA"], counts),
        make_genotype(3, &[10, 11], &[]),
    );
    call.read_length = 100;
    assert_eq!(estimate(&call)["CAG"], "10/7 8-10/7-9");
}

#[test]
fn average_run_length_that_is_a_whole_number_is_not_rounded_down() {
    // 576 of the 648 CAG units followed by a counted unit are followed by CAG, so CAG runs average 1 / (1 - 8/9) = 9
    // units, which floating-point arithmetic would round down to 8
    let counts = MotifCompositionCounts {
        motifs: [(1, (719, 30)), (2, (73, 20))].into_iter().collect(),
        motif_pairs: [((1, 1), (576, 30)), ((1, 2), (72, 20))]
            .into_iter()
            .collect(),
        ..MotifCompositionCounts::default()
    };
    let mut call = Call::new(
        &[repeat("CAG", 17) + "CAA"],
        make_composition(&["CAG", "CAA"], counts),
        make_genotype(3, &[18], &[]),
    );
    call.read_length = 100;
    assert_eq!(estimate(&call)["CAG"], "17 9-17");
}

#[test]
fn other_motifs_below_the_minimum_lps_are_left_out() {
    let consensus = repeat("CAG", 4) + "CAA" + &repeat("CAG", 3);
    // CAA's LPS of 1 is below the minimum of 3, and CAA is no allele's main motif
    let call = Call::new(
        &[consensus.clone(), consensus],
        make_composition(&["CAG", "CAA"], make_counts(&[(1, 70), (2, 10)], 1)),
        make_genotype(3, &[8, 8], &[]),
    );
    assert!(!estimate(&call).contains_key("CAA"));
    assert!(estimate(&call).contains_key("CAG"));
}

#[test]
fn other_motifs_are_written_by_their_lps_not_their_highest_lps() {
    // CAA's LPS is 1, but its highest LPS counts the 20 untrusted units of the 40-unit allele as CAA
    let consensus = "CAA".to_string() + &repeat("CAG", 39);
    let call = Call::new(
        &[consensus.clone(), consensus],
        make_composition(&["CAG", "CAA"], make_counts(&[(1, 400), (2, 5)], 1)),
        make_genotype(3, &[40, 40], &[]),
    );
    assert!(!estimate(&call).contains_key("CAA"));
    assert!(estimate(&call).contains_key("CAG"));
}

#[test]
fn each_alleles_main_motif_is_written() {
    // The expanded allele makes AAGGG the most common motif at the locus, but the short allele is AAAAG. Each allele's
    // counts hold only its own motif, so its untrusted middle is ruled out for the other motif.
    let mut call = Call::new(
        &[repeat("AAAAG", 2), repeat("AAGGG", 60)],
        make_composition_with_allele_groups(
            &["AAGGG", "AAAAG"],
            make_counts(&[(1, 900), (2, 20)], 1),
            make_counts(&[(2, 20)], 1),
            make_counts(&[(1, 880)], 1),
        ),
        make_genotype(5, &[2, 60], &[]),
    );
    call.read_length = 100;
    assert_eq!(
        estimate(&call),
        values(&[("AAGGG", "0/60 0-0/18-60"), ("AAAAG", "2/0 2-2/0-0")])
    );
}

#[test]
fn main_motif_without_counts_is_the_one_with_the_most_trusted_units() {
    // Allele 1 has no counts. Its 3 CAA units outnumber its 2 CAG units, so CAA, whose LPS of 1 is below the minimum
    // of 3, is written as its main motif.
    let call = Call::new(
        &["CAACAGCAACAGCAA".to_string(), repeat("CAG", 40)],
        make_composition_with_allele_groups(
            &["CAG", "CAA"],
            make_counts(&[(1, 500), (2, 50)], 1),
            MotifCompositionCounts::default(),
            make_counts(&[(1, 450)], 1),
        ),
        make_genotype(3, &[5, 40], &[]),
    );
    let values = estimate(&call);
    assert_eq!(&values["CAA"][..4], "1/0 ");
    assert_eq!(&values["CAG"][..5], "1/40 ");
}

#[test]
fn allele_without_a_trusted_base_has_an_unknown_lps_unless_the_counts_fill_it_in() {
    // Every base is supported by only 1 read, below the minimum of 2. A fast-path call, so the counts do not widen the
    // range.
    let mut call = Call::new(
        &[repeat("CTG", 17)],
        make_composition(&["CTG", "TTG"], make_counts(&[(1, 136), (2, 10)], 1)),
        make_genotype(3, &[17], &[]),
    );
    call.read_support = vec!["1".repeat(51)];
    call.read_length = 100;
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call)["CTG"], ". 0-17");
    call.composition.locus = make_counts(&[(1, 136)], 1);
    assert_eq!(estimate(&call)["CTG"], "17 0-17");
    // Counts holding only another motif fill every unit in as that motif, so this motif's LPS is known to be 0
    let mut call_with_another_motif = Call::new(
        &[repeat("CTG", 17), repeat("CTG", 30)],
        make_composition_with_allele_groups(
            &["CTG", "TTG"],
            make_counts(&[(1, 300), (2, 136)], 1),
            make_counts(&[(2, 136)], 1),
            make_counts(&[(1, 300)], 1),
        ),
        make_genotype(3, &[17, 30], &[]),
    );
    call_with_another_motif.read_support = vec!["1".repeat(51), "9".repeat(90)];
    call_with_another_motif.read_length = 100;
    call_with_another_motif.is_fast_path_call = true;
    assert_eq!(&estimate(&call_with_another_motif)["CTG"][..8], "0/30 0-0");
}

#[test]
fn zero_unit_allele_has_lps_0_but_an_empty_tract_short_of_the_allele_does_not() {
    let mut call = Call::new(
        &[String::new(), String::new()],
        make_composition(&["CTG", "TTG"], make_counts(&[(1, 136), (2, 10)], 1)),
        make_genotype(3, &[0, 4], &[]),
    );
    call.parts_missing = vec![
        PartsOfAlleleMissingFromConsensus::default(),
        units_missing_at_the_edges(4, 0),
    ];
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call)["CTG"], "0/. 0-0/0-4");
}

#[test]
fn units_continuing_the_period_at_an_edge_extend_the_lps_only_when_they_are_the_motif() {
    // Both consensuses are 12 T's, and the long allele has a missing unit at its left edge that continues the period:
    // it is TTTT, not the motif TTGT, so it adds no TTGT unit, although TTGT is the only motif in the counts
    let mut call = Call::new(
        &["T".repeat(12), "T".repeat(12)],
        make_composition(&["TTGT"], make_counts(&[(1, 6)], 1)),
        make_genotype(4, &[3, 4], &[]),
    );
    call.parts_missing = vec![
        PartsOfAlleleMissingFromConsensus::default(),
        units_missing_at_the_edges(1, 0),
    ];
    call.read_support = vec!["3".repeat(12), "3".repeat(12)];
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call)["TTGT"], "0/0 0-0/0-1");
}

#[test]
fn each_end_of_the_range_is_the_largest_over_the_frames() {
    // Frame 0 shows 3 trusted AAG units, then a C that ends the run before 3 untrusted units. Frame 1 sees no AAG unit
    // but 4 untrusted units, so the highest LPS is 4 while the LPS and lowest LPS stay at frame 0's 3.
    let mut call = Call::new(
        &["AAGAAGAAGC".to_string() + &"N".repeat(12)],
        make_composition(&["AAG", "CAG"], make_counts(&[(1, 10), (2, 5)], 1)),
        make_genotype(3, &[7], &[]),
    );
    call.read_support = vec!["9".repeat(10) + &"0".repeat(12)];
    call.read_length = 110;
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call)["AAG"], "3 3-4");
}

#[test]
fn untrusted_unit_left_of_the_center_unit_does_not_widen_the_range() {
    // Of 9 GAA units, only the 4th has an untrusted base; the 5th, the center, is trusted, so the range does not allow
    // for 6 more units up to the upper end of the confidence interval. Whether the middle is unseen does not depend on
    // the frame, so GAG, which only the partly trusted GA. unit allows, gets no extra units either (and is not
    // written).
    let mut call = Call::new(
        &[repeat("GAA", 9)],
        make_composition(&["GAA", "GAG"], make_counts(&[(1, 10), (2, 5)], 1)),
        make_genotype(3, &[9], &[(9, 15)]),
    );
    call.read_support = vec!["2".repeat(11) + "1" + &"2".repeat(15)];
    call.read_length = 110;
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call), values(&[("GAA", "5 5-9")]));
}

#[test]
fn extra_units_for_the_highest_lps_go_where_they_give_the_longest_run() {
    // Units: CAG CAG CAA CAA CAA ... CT. ... ... ... CAG CAG (... = untrusted). At the midpoint (before CT.), 5 extra
    // units join only 1 untrusted unit; after CT., which rules out CAG, they join 3 untrusted units and 2 CAG units.
    let units = [
        "CAG", "CAG", "CAA", "CAA", "CAA", "CAG", "CTG", "CAG", "CAG", "CAG", "CAG", "CAG",
    ];
    let support = [
        "999", "999", "999", "999", "999", "000", "991", "000", "000", "000", "999", "999",
    ];
    let mut call = Call::new(
        &[units.concat()],
        make_composition(&["CAG", "CAA"], make_counts(&[(1, 10), (2, 5)], 1)),
        make_genotype(3, &[12], &[(12, 17)]),
    );
    call.read_support = vec![support.concat()];
    call.read_length = 110;
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call)["CAG"], "2 2-10");
}

#[test]
fn fast_path_consensus_with_a_partial_unit_is_used() {
    let mut call = Call::new(
        &["CC".to_string() + &repeat("GCC", 12), repeat("GCC", 13)],
        make_composition(&["GCC"], make_counts(&[(1, 250)], 1)),
        make_genotype(3, &[12, 13], &[]),
    );
    call.read_length = 100;
    call.is_fast_path_call = true;
    assert_eq!(&estimate(&call)["GCC"][..6], "12/13 ");
}

#[test]
fn fast_path_consensus_longer_than_the_allele_is_capped_by_the_genotype_and_its_interval() {
    let mut call = Call::new(
        &[repeat("GCC", 14), repeat("GCC", 14)],
        make_composition(&["GCC"], make_counts(&[(1, 250)], 1)),
        make_genotype(3, &[12, 12], &[(12, 13), (11, 12)]),
    );
    call.read_length = 100;
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call)["GCC"], "12/12 12-13/12-12");
    // Without a wider interval, the allele's size is the cap for the highest LPS too
    call.genotype = make_genotype(3, &[12, 12], &[]);
    assert_eq!(estimate(&call)["GCC"], "12/12 12-12/12-12");
}

#[test]
fn other_motifs_are_written_by_their_capped_lps() {
    // The fast-path tract holds 3 CAA units, but the call is 2 units, so CAA's capped LPS is 2
    let consensus = repeat("CAG", 2) + &repeat("CAA", 3);
    let mut call = Call::new(
        &[consensus.clone(), consensus],
        make_composition(&["CAG", "CAA"], make_counts(&[(1, 100), (2, 10)], 1)),
        make_genotype(3, &[2, 2], &[]),
    );
    call.read_length = 100;
    call.is_fast_path_call = true;
    assert!(!estimate(&call).contains_key("CAA"));
}

#[test]
fn fast_path_units_missing_at_an_edge_extend_the_run_at_that_edge() {
    // The 20-unit allele's tract has 16 units; its reads place the other 4 at its right edge
    let mut call = Call::new(
        &[repeat("GCC", 12), repeat("GCC", 16)],
        make_composition(&["GCC"], make_counts(&[(1, 250)], 1)),
        make_genotype(3, &[12, 20], &[]),
    );
    call.parts_missing = vec![
        PartsOfAlleleMissingFromConsensus::default(),
        units_missing_at_the_edges(0, 4),
    ];
    call.read_length = 100;
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call)["GCC"], "12/20 12-12/16-20");
    // Another motif in the counts does not change what the reads show: the 4 units repeat the tract's trusted GCC edge
    // unit, so they still extend the LPS, and the tract's intact run of 16 is still the lowest LPS
    call.composition = make_composition(&["GCC", "GCA"], make_counts(&[(1, 250), (2, 10)], 1));
    assert_eq!(estimate(&call)["GCC"], "12/20 12-12/16-20");
}

#[test]
fn fast_path_units_missing_at_an_edge_do_not_extend_a_run_of_another_motif() {
    // The tract ends in a GCA unit, which the 4 units the reads place at its right edge repeat, so they are not GCC
    let mut call = Call::new(
        &[repeat("GCC", 12), repeat("GCC", 15) + "GCA"],
        make_composition(&["GCC", "GCA"], make_counts(&[(1, 250), (2, 10)], 1)),
        make_genotype(3, &[12, 20], &[]),
    );
    call.parts_missing = vec![
        PartsOfAlleleMissingFromConsensus::default(),
        units_missing_at_the_edges(0, 4),
    ];
    call.read_length = 100;
    call.is_fast_path_call = true;
    assert_eq!(&estimate(&call)["GCC"][..6], "12/15 ");
}

#[test]
fn fast_path_missing_edge_units_extend_the_lps_only_as_far_as_they_continue_the_period() {
    // As above, but the reads show only 3 of the 4 missing units continuing the GCC period (the 4th is interrupted):
    // the LPS reaches 19, while the highest LPS still allows all 4
    let mut parts_missing = units_missing_at_the_edges(0, 4);
    parts_missing.units_missing_at_the_right_edge_that_continue_the_period = 3;
    let mut call = Call::new(
        &[repeat("GCC", 12), repeat("GCC", 16)],
        make_composition(&["GCC"], make_counts(&[(1, 250)], 1)),
        make_genotype(3, &[12, 20], &[]),
    );
    call.parts_missing = vec![PartsOfAlleleMissingFromConsensus::default(), parts_missing];
    call.read_length = 100;
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call)["GCC"], "12/19 12-12/16-20");
}

#[test]
fn fast_path_units_missing_at_the_edge_of_an_interruption_do_not_extend_the_run() {
    // The 6/6 call's tract holds 4 units, AGCCTG then 3 GGCCTG. Its 2 missing units extend the GGCCTG run when they sit
    // at the right edge, but not at the left edge, beyond the AGCCTG.
    let consensus = "AGCCTG".to_string() + &repeat("GGCCTG", 3);
    let mut call = Call::new(
        &[consensus.clone(), consensus],
        make_composition(&["GGCCTG"], make_counts(&[(1, 100)], 1)),
        make_genotype(6, &[6, 6], &[]),
    );
    call.parts_missing = vec![
        units_missing_at_the_edges(0, 2),
        units_missing_at_the_edges(0, 2),
    ];
    call.read_length = 100;
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call)["GGCCTG"], "5/5 3-5/3-5");
    call.parts_missing = vec![
        units_missing_at_the_edges(2, 0),
        units_missing_at_the_edges(2, 0),
    ];
    assert_eq!(estimate(&call)["GGCCTG"], "3/3 3-3/3-3");
}

#[test]
fn interrupting_indel_ends_the_run() {
    let indel = |leftmost_pos, rightmost_pos, deleted_length| InterruptingIndel {
        leftmost_pos,
        rightmost_pos,
        deleted_length,
    };
    // The consensus shows 10 CAG units, but most reads carry an insertion before position 9, between the 3rd and 4th
    // units, so the longest run is the 7 units after it
    let mut call = Call::new(
        &[repeat("CAG", 10)],
        make_composition(&["CAG"], make_counts(&[(1, 100)], 1)),
        make_genotype(3, &[10], &[]),
    );
    call.parts_missing = vec![PartsOfAlleleMissingFromConsensus {
        interrupting_indels: vec![indel(9, 9, 0)],
        ..PartsOfAlleleMissingFromConsensus::default()
    }];
    call.read_length = 100;
    call.is_fast_path_call = true;
    assert_eq!(estimate(&call)["CAG"], "7 7-7");
    // An insertion fixed strictly inside the 4th unit (at position 10) destroys the 4th unit, so the longest run is 6
    call.parts_missing[0].interrupting_indels = vec![indel(10, 10, 0)];
    assert_eq!(estimate(&call)["CAG"], "6 6-6");
    // A sliding insertion with equivalence interval [9, 10] can sit at the boundary 9 (before the 4th unit), so the 4th
    // unit remains intact and the longest run is 7 rather than 6
    call.parts_missing[0].interrupting_indels = vec![indel(9, 10, 0)];
    assert_eq!(estimate(&call)["CAG"], "7 7-7");
    // A 1 bp deletion strictly inside the 4th unit [9, 12) has equivalence interval [10, 11] and deleted length 1: it
    // destroys the 4th unit, leaving 3 units before and 6 after
    call.parts_missing[0].interrupting_indels = vec![indel(10, 11, 1)];
    assert_eq!(estimate(&call)["CAG"], "6 6-6");
    // A 1 bp deletion at the first base of the 4th unit [9, 10) has deleted length 1, so its leftmost end 10 > 9 and
    // its rightmost start 9 < 12: it destroys the 4th unit (leaving 3 before, 6 after)
    call.parts_missing[0].interrupting_indels = vec![indel(9, 10, 1)];
    assert_eq!(estimate(&call)["CAG"], "6 6-6");
    // A sliding 1 bp deletion spanning [7, 11] across unit 2 [6, 9) and unit 3 [9, 12) can sit inside unit 2 (leaving
    // units 3..9 intact: 7 units) or inside unit 3 (leaving units 0..2 intact: 3 units), so the LPS is 7
    call.parts_missing[0].interrupting_indels = vec![indel(7, 11, 1)];
    assert_eq!(estimate(&call)["CAG"], "7 7-7");
    // A deletion can reach one edge: here the last base of the repeat, which destroys the 10th unit (not in C++)
    call.parts_missing[0].interrupting_indels = vec![indel(29, 30, 1)];
    assert_eq!(estimate(&call)["CAG"], "9 9-9");
    call.parts_missing[0].interrupting_indels = vec![indel(0, 1, 1)];
    assert_eq!(estimate(&call)["CAG"], "9 9-9");
    // An insertion next to an untrusted base is ignored, as an interruption there would be
    call.read_support = vec!["9".repeat(8) + "1" + &"9".repeat(21)];
    call.parts_missing[0].interrupting_indels = vec![indel(9, 9, 0)];
    assert_eq!(estimate(&call)["CAG"], "10 7-10");
}

#[test]
fn gap_transitions_widen_full_genotyper_lower_bound() {
    // Single-motif repeat where the motif composition saw only CAG (no other motif), yet 50 transitions into interior
    // gaps alongside 150 same-motif pairs: the average run length is (150 + 50) / 50 = 4
    let mut counts = make_counts(&[(1, 200)], 10);
    counts.motif_pairs.insert((1, 1), (150, 10));
    counts.pairs_into_gap.insert(1, 50);
    let mut call = Call::new(
        &[repeat("CAG", 20), repeat("CAG", 20)],
        make_composition(&["CAG"], counts),
        make_genotype(3, &[20, 20], &[(20, 20), (20, 20)]),
    );
    call.read_length = 150;
    assert_eq!(estimate(&call)["CAG"], "20/20 4-20/4-20");
}

#[test]
fn raw_read_run_evidence_refines_and_caps_non_truncated_full_genotyper_call() {
    // Inflated 25-unit consensus with a wide CI [25-200], while 12 clean spanning raw reads show a longest pure run of
    // 6 (with one +1 stutter read at 7) and none is read-end truncated
    let mut counts = make_counts(&[(1, 120), (2, 20)], 12);
    counts.motif_pairs.insert((1, 1), (100, 12));
    counts.motif_pairs.insert((1, 2), (12, 12));
    let runs = [7, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6];
    counts
        .read_run_evidence
        .insert(1, evidence(12, 12, &runs, &runs, &[]));

    let mut call = Call::new(
        &[repeat("CAG", 25), repeat("CAG", 25)],
        make_composition(&["CAG", "CAA"], counts.clone()),
        make_genotype(3, &[25, 25], &[(25, 200), (25, 200)]),
    );
    call.read_length = 150;
    // The contradicted consensus drops the lowest LPS to 1; the upper-tertile spanning rank (4th of 12) is 6; the cap
    // of the highest LPS is max(locus k + 2, locus max) = max(8, 7) = 8
    assert_eq!(estimate(&call)["CAG"], "6/6 1-8/1-8");

    // Non-contradicted consensus (a single motif with the same wide CI, no missing motif): the lowest LPS stays at 6
    counts.motifs.remove(&2);
    counts.motif_pairs.remove(&(1, 2));
    call.composition = make_composition(&["CAG"], counts);
    assert_eq!(estimate(&call)["CAG"], "6/6 6-8/6-8");
}

#[test]
fn raw_read_run_evidence_does_not_cap_unspanned_single_motif_expansion() {
    // Pure 70-unit CAG expansion (210 bp > 150 bp read length) with a single motif and no spanning reads: even if
    // sequencing errors break in-repeat reads at 30 units, raw reads must not cap the consensus LPS or upper bound
    let mut counts = make_counts(&[(1, 300)], 10);
    counts.motif_pairs.insert((1, 1), (290, 10));
    counts.read_run_evidence.insert(
        1,
        evidence(
            10,
            0,
            &[32, 30, 30, 29, 28, 28, 27, 26, 25, 25],
            &[],
            &[30, 28],
        ),
    );

    let mut call = Call::new(
        &[repeat("CAG", 70), repeat("CAG", 70)],
        make_composition(&["CAG"], counts),
        make_genotype(3, &[70, 70], &[(65, 95), (65, 95)]),
    );
    call.read_length = 150;
    assert_eq!(estimate(&call)["CAG"], "70/70 70-95/70-95");
}

#[test]
fn raw_read_run_evidence_does_not_cap_when_top_runs_are_read_end_censored() {
    // Pure 3-unit 38 bp VNTR (114 bp): flanking reads only fit 2 complete units before reaching a read end (a majority
    // of the reads reaching a run of 2 are truncated, and spanning reads are not a majority), so raw reads are
    // censored and must not lower the consensus LPS of 3 to 2
    let motif = "CAAACCCACATACACCACACACACCAAACACACAACCG";
    let mut counts = make_counts(&[(1, 24)], 10);
    counts.motif_pairs.insert((1, 1), (12, 8));
    counts.pairs_into_gap.insert(1, 2);
    counts.read_run_evidence.insert(
        1,
        evidence(
            10,
            1,
            &[2, 2, 2, 2, 2, 2, 1, 1, 1, 1],
            &[2],
            &[2, 2, 2, 2, 1, 1],
        ),
    );

    let mut call = Call::new(
        &[repeat(motif, 3), repeat(motif, 3)],
        make_composition(&[motif], counts),
        make_genotype(motif.len() as i32, &[3, 3], &[(3, 4), (3, 4)]),
    );
    call.read_length = 150;
    assert_eq!(estimate(&call)[motif], "3/3 3-4/3-4");
}

#[test]
fn full_genotyper_consistent_call_caps_at_ci_upper_and_tight_ci_caps_at_genotype() {
    // Consistent single-motif call with a wide CI (GT 8/8, CI 8-11) where raw spanning reads show 10 units: the LPS is
    // allowed up to the CI upper end (10 <= 11). With a tight CI (8-8), the gap-free single-motif consensus is already
    // certain (LPS 8, range 8-8), so the raw reads leave it as it is.
    let mut counts = make_counts(&[(1, 100)], 10);
    counts.motif_pairs.insert((1, 1), (90, 10));
    let runs = [10; 10];
    counts
        .read_run_evidence
        .insert(1, evidence(10, 10, &runs, &runs, &[]));

    let mut wide_ci_call = Call::new(
        &[repeat("CAG", 8), repeat("CAG", 8)],
        make_composition(&["CAG"], counts.clone()),
        make_genotype(3, &[8, 8], &[(8, 11), (8, 11)]),
    );
    wide_ci_call.read_length = 150;
    assert_eq!(estimate(&wide_ci_call)["CAG"], "10/10 8-11/8-11");

    let mut tight_ci_call = Call::new(
        &[repeat("CAG", 8), repeat("CAG", 8)],
        make_composition(&["CAG"], counts.clone()),
        make_genotype(3, &[8, 8], &[(8, 8), (8, 8)]),
    );
    tight_ci_call.read_length = 150;
    assert_eq!(estimate(&tight_ci_call)["CAG"], "8/8 8-8/8-8");

    // Gap transitions in the counts make the consensus uncertain, so the raw spanning reads' estimate (10) is used,
    // and the tight CI caps it at the genotype (8); uncapped, the LPS would be 10
    counts.pairs_into_gap.insert(1, 10);
    tight_ci_call.composition = make_composition(&["CAG"], counts);
    assert_eq!(estimate(&tight_ci_call)["CAG"], "8/8 8-8/8-8");

    // Read-end-truncated consistent call: a wide CI (20-30) allows the raw-read lower bound (25) up to the CI upper end
    // (capped at 29 by the counts and the CI); a tight CI (20-20) caps the LPS at the called allele size (20)
    let mut truncated_counts = make_counts(&[(1, 200), (2, 10)], 10);
    truncated_counts.motif_pairs.insert((1, 1), (180, 10));
    truncated_counts.motif_pairs.insert((1, 2), (10, 10));
    let truncated_runs = [25; 10];
    truncated_counts
        .read_run_evidence
        .insert(1, evidence(10, 0, &truncated_runs, &[], &truncated_runs));

    let interrupted_consensus = repeat("CAG", 10) + "CAA" + &repeat("CAG", 9);
    let mut truncated_wide_ci = Call::new(
        &[interrupted_consensus.clone(), interrupted_consensus.clone()],
        make_composition(&["CAG", "CAA"], truncated_counts.clone()),
        make_genotype(3, &[20, 20], &[(20, 30), (20, 30)]),
    );
    truncated_wide_ci.read_length = 150;
    assert_eq!(estimate(&truncated_wide_ci)["CAG"], "25/25 10-29/10-29");

    let mut truncated_tight_ci = Call::new(
        &[interrupted_consensus.clone(), interrupted_consensus.clone()],
        make_composition(&["CAG", "CAA"], truncated_counts.clone()),
        make_genotype(3, &[20, 20], &[(20, 20), (20, 20)]),
    );
    truncated_tight_ci.read_length = 150;
    assert_eq!(estimate(&truncated_tight_ci)["CAG"], "20/20 10-20/10-20");

    // A read-end-truncated consistent call whose raw runs (40) exceed the wide CI's upper end (30) is still capped
    // there
    let longer_runs = [40; 10];
    truncated_counts
        .read_run_evidence
        .insert(1, evidence(10, 0, &longer_runs, &[], &longer_runs));
    let mut truncated_exceeds_ci = Call::new(
        &[interrupted_consensus.clone(), interrupted_consensus],
        make_composition(&["CAG", "CAA"], truncated_counts),
        make_genotype(3, &[20, 20], &[(20, 30), (20, 30)]),
    );
    truncated_exceeds_ci.read_length = 150;
    assert_eq!(estimate(&truncated_exceeds_ci)["CAG"], "30/30 10-30/10-30");
}

#[test]
fn full_genotyper_zero_call_with_zero_ci_still_caps_lps_at_zero() {
    // GT 0/0 with CI 0-0 (an upper end of 0): raw reads must not bypass the cap and raise the LPS above 0
    let mut counts = make_counts(&[(1, 8), (2, 4)], 8);
    counts.motif_pairs.insert((1, 1), (4, 4));
    let runs = [3, 3, 3, 3, 2, 2, 2, 2];
    counts
        .read_run_evidence
        .insert(1, evidence(8, 8, &runs, &runs, &[]));

    let mut call = Call::new(
        &[String::new(), String::new()],
        make_composition(&["CAG", "CAA"], counts),
        make_genotype(3, &[0, 0], &[(0, 0), (0, 0)]),
    );
    call.read_length = 150;
    assert_eq!(estimate(&call)["CAG"], "0/0 0-0/0-0");
}

#[test]
fn full_genotyper_incomplete_consensus_leaves_long_allele_uncapped_but_caps_het_short_allele() {
    // The non-reference motif AAGGG is missing from both consensuses (an incomplete consensus): at the het call 10/15
    // (CI 10-12 / 15-18), allele 1 (the short allele) stays capped at its genotype (10), while allele 2 (the long
    // allele) stays uncapped and reports the raw-read pure run (25)
    let mut locus_counts = make_counts(&[(1, 300), (2, 100)], 12);
    let mut allele1_counts = make_counts(&[(2, 100), (1, 20)], 6);
    let mut allele2_counts = make_counts(&[(1, 280)], 6);
    locus_counts.read_run_evidence.insert(
        1,
        evidence(
            12,
            6,
            &[25, 25, 25, 25, 25, 25, 14, 14, 14, 14, 14, 14],
            &[14; 6],
            &[25; 6],
        ),
    );
    allele1_counts
        .read_run_evidence
        .insert(1, evidence(6, 6, &[14; 6], &[14; 6], &[]));
    allele2_counts
        .read_run_evidence
        .insert(1, evidence(6, 0, &[25; 6], &[], &[25; 6]));

    let mut call = Call::new(
        &[repeat("AAAAG", 10), repeat("AAAAG", 15)],
        make_composition_with_allele_groups(
            &["AAGGG", "AAAAG"],
            locus_counts.clone(),
            allele1_counts.clone(),
            allele2_counts.clone(),
        ),
        make_genotype(5, &[10, 15], &[(10, 12), (15, 18)]),
    );
    call.read_length = 150;
    assert_eq!(estimate(&call)["AAGGG"], "10/25 0-10/0-25");

    // Also when allele 1's runs are read-end-truncated, the het short allele is still capped at its genotype (10)
    let allele1_evidence = allele1_counts.read_run_evidence.get_mut(&1).unwrap();
    allele1_evidence.total_spanning_reads_in_group = 0;
    allele1_evidence.spanning_max_run_per_read.clear();
    allele1_evidence.max_truncated_run_per_read = vec![14; 6];
    let mut truncated_het_call = Call::new(
        &[repeat("AAAAG", 10), repeat("AAAAG", 15)],
        make_composition_with_allele_groups(
            &["AAGGG", "AAAAG"],
            locus_counts,
            allele1_counts,
            allele2_counts,
        ),
        make_genotype(5, &[10, 15], &[(10, 12), (15, 18)]),
    );
    truncated_het_call.read_length = 150;
    assert_eq!(estimate(&truncated_het_call)["AAGGG"], "10/25 0-10/0-25");
}

#[test]
fn full_genotyper_reads_of_the_other_allele_do_not_cap_an_allele_without_reads() {
    // Het 10/60 call: the short allele's 5 spanning reads and 1 other read are all the locus's reads, and the long
    // allele, whose consensus is unknown, has no reads of its own. Those reads must not cap its range at 10 + 2.
    let mut locus_counts = make_counts(&[(1, 56)], 6);
    let mut allele1_counts = make_counts(&[(1, 50)], 5);
    locus_counts
        .read_run_evidence
        .insert(1, evidence(6, 5, &[10, 10, 10, 10, 10, 6], &[10; 5], &[]));
    allele1_counts
        .read_run_evidence
        .insert(1, evidence(5, 5, &[10; 5], &[10; 5], &[]));

    let mut call = Call::new(
        &[repeat("CAG", 10), "N".repeat(180)],
        make_composition_with_allele_groups(
            &["CAG"],
            locus_counts,
            allele1_counts,
            MotifCompositionCounts::default(),
        ),
        make_genotype(3, &[10, 60], &[(10, 10), (50, 70)]),
    );
    call.read_length = 150;
    assert_eq!(estimate(&call)["CAG"], "10/. 10-10/0-70");
}

#[test]
fn full_genotyper_unphased_het_and_empty_short_allele_are_still_capped_by_locus_reads() {
    // Unphased het 55/57 call (no allele blocks): the locus reads all show short interrupted runs (at most 7), so both
    // alleles' consensus LPS and highest LPS must still be capped by the locus's evidence rather than inflating to the
    // consensus
    let mut locus_counts = make_counts(&[(1, 700), (2, 100)], 20);
    locus_counts.motif_pairs.insert((1, 1), (600, 20));
    locus_counts.motif_pairs.insert((1, 2), (100, 20));
    locus_counts
        .read_run_evidence
        .insert(1, evidence(20, 6, &[7; 20], &[7; 6], &[]));

    let mut unphased_call = Call::new(
        &[
            repeat("AT", 34) + "GT" + &repeat("AT", 20),
            repeat("AT", 36) + "GT" + &repeat("AT", 20),
        ],
        make_composition(&["AT", "GT"], locus_counts.clone()),
        make_genotype(2, &[55, 57], &[(47, 66), (55, 81)]),
    );
    unphased_call.read_length = 148;
    assert_eq!(estimate(&unphased_call)["AT"], "7/7 7-9/7-9");

    // Phased het 40/50 call where allele 1 (the short allele) has no reads of its own while allele 2 has 12 reads:
    // allele 1's inflated consensus LPS (30) is still capped by the locus's evidence (7)
    let mut allele2_counts = make_counts(&[(1, 400), (2, 60)], 12);
    allele2_counts.motif_pairs.insert((1, 1), (340, 12));
    allele2_counts.motif_pairs.insert((1, 2), (60, 12));
    allele2_counts
        .read_run_evidence
        .insert(1, evidence(12, 6, &[7; 12], &[7; 6], &[]));

    let mut empty_short_allele = Call::new(
        &[
            repeat("AT", 30) + "GT" + &repeat("AT", 9),
            repeat("AT", 7) + "GT" + &repeat("AT", 7),
        ],
        make_composition_with_allele_groups(
            &["AT", "GT"],
            locus_counts,
            MotifCompositionCounts::default(),
            allele2_counts,
        ),
        make_genotype(2, &[40, 50], &[(35, 50), (45, 65)]),
    );
    empty_short_allele.read_length = 148;
    assert_eq!(estimate(&empty_short_allele)["AT"], "7/7 7-9/6-9");
}

#[test]
fn full_genotyper_non_truncated_incomplete_consensus_caps_at_ci_upper() {
    // Incomplete consensus (the motif AAGG is missing from the consensus) without at least 2 long read-end-truncated
    // runs: with a tight CI (9-9), the LPS and highest LPS are capped at the CI upper end (9), whether 0 reads are
    // truncated (the non-truncated branch) or only 1 is (preventing contraction and adjacent-repeat blow-ups)
    let mut counts = make_counts(&[(1, 200), (2, 100)], 12);
    counts.read_run_evidence.insert(
        2,
        evidence(
            12,
            0,
            &[21, 21, 20, 18, 18, 15, 15, 14, 13, 13, 12, 12],
            &[],
            &[],
        ),
    );

    let mut tight_ci_no_truncation = Call::new(
        &[repeat("AAGA", 9), repeat("AAGA", 9)],
        make_composition(&["AAGA", "AAGG"], counts.clone()),
        make_genotype(4, &[9, 9], &[(9, 9), (9, 9)]),
    );
    tight_ci_no_truncation.read_length = 150;
    assert_eq!(estimate(&tight_ci_no_truncation)["AAGG"], "9/9 0-9/0-9");

    // With only 1 truncated read (fewer than 2 truncated runs at the reference run), a tight CI still caps the LPS at 9
    counts
        .read_run_evidence
        .get_mut(&2)
        .unwrap()
        .max_truncated_run_per_read = vec![21];
    let mut tight_ci_one_truncation = Call::new(
        &[repeat("AAGA", 9), repeat("AAGA", 9)],
        make_composition(&["AAGA", "AAGG"], counts.clone()),
        make_genotype(4, &[9, 9], &[(9, 9), (9, 9)]),
    );
    tight_ci_one_truncation.read_length = 150;
    assert_eq!(estimate(&tight_ci_one_truncation)["AAGG"], "9/9 0-9/0-9");

    // With a wide CI (9-30), the LPS can still exceed the genotype (9) up to the raw-read estimate (21 <= CI upper 30)
    let mut wide_ci_call = Call::new(
        &[repeat("AAGA", 9), repeat("AAGA", 9)],
        make_composition(&["AAGA", "AAGG"], counts),
        make_genotype(4, &[9, 9], &[(9, 30), (9, 30)]),
    );
    wide_ci_call.read_length = 150;
    assert_eq!(estimate(&wide_ci_call)["AAGG"], "21/21 0-21/0-21");
}

#[test]
fn full_genotyper_ci_cap_bypass_requires_this_motif_missing_and_at_least_five_units() {
    // The motif TA is in the consensus (GT 10/10, CI 10-10); an unrelated minor motif TG missing from the consensus
    // makes the consensus incomplete, but must not let TA bypass its tight CI upper end (10), even when raw reads carry
    // long read-end-truncated TA runs (e.g. from a large reference contraction)
    let mut counts = make_counts(&[(1, 400), (2, 20)], 20);
    counts
        .read_run_evidence
        .insert(1, evidence(20, 0, &[40; 20], &[], &[40; 20]));

    let mut consensus_motif_call = Call::new(
        &[repeat("TA", 10), repeat("TA", 10)],
        make_composition(&["TA", "TG"], counts),
        make_genotype(2, &[10, 10], &[(10, 10), (10, 10)]),
    );
    consensus_motif_call.read_length = 148;
    assert_eq!(estimate(&consensus_motif_call)["TA"], "10/10 1-10/1-10");

    // A 29 bp VNTR motif missing from the consensus with only 3-4 read-end-truncated units (fewer than 5) still exceeds
    // half the read length in base pairs, but must not bypass its tight CI upper end (2)
    let reference_vntr = "TATATCATATATATCATATATATCATGTC";
    let alternative_vntr = "TATATCATATATATCATATATATCATGTA";
    let mut vntr_counts = make_counts(&[(1, 36), (2, 7)], 22);
    vntr_counts
        .read_run_evidence
        .insert(1, evidence(22, 0, &[3; 22], &[], &[3; 22]));

    let mut vntr_call = Call::new(
        &[repeat(reference_vntr, 2), repeat(reference_vntr, 2)],
        make_composition(&[alternative_vntr, reference_vntr], vntr_counts),
        make_genotype(29, &[2, 2], &[(1, 2), (2, 2)]),
    );
    vntr_call.read_length = 148;
    assert_eq!(estimate(&vntr_call)[alternative_vntr], "2/2 0-2/0-2");
}

// Not in the C++ tests
#[test]
fn unseen_middle_is_the_motif_when_the_trusted_units_show_the_other_motifs() {
    // A 40-unit allele whose 3rd unit is CAA, and whose bases more than 30 bp from both ends are untrusted. The counts
    // predict 40 * 5 / 200 = 1 CAA in the allele, which the trusted bases show, so the 37 units after it are taken to
    // be CAG.
    let consensus = repeat("CAG", 2) + "CAA" + &repeat("CAG", 37);
    let call_with_counts = |cag, caa| {
        Call::new(
            &[consensus.clone()],
            make_composition(&["CAG", "CAA"], make_counts(&[(1, cag), (2, caa)], 20)),
            make_genotype(3, &[40], &[]),
        )
    };
    assert!(estimate(&call_with_counts(195, 5))["CAG"].starts_with("37 "));
    // With counts that predict 2 CAA units, one of them is in the unseen middle, and only the trusted units count
    assert!(estimate(&call_with_counts(190, 10))["CAG"].starts_with("10 "));
}

// Not in the C++ tests
#[test]
fn alleles_of_the_same_size_with_their_own_counts_use_their_own_reads() {
    let counts_with_runs = |cag, caa, runs: &[i32]| {
        let reads = runs.len() as i32;
        let mut counts = make_counts(&[(1, cag), (2, caa)], reads);
        counts
            .motifs
            .retain(|_, &mut (occurrences, _)| occurrences > 0);
        counts
            .read_run_evidence
            .insert(1, evidence(reads, reads, runs, runs, &[]));
        counts
    };
    let mut call = Call::new(
        &[
            repeat("CAG", 3) + "CAA" + &repeat("CAG", 6),
            repeat("CAG", 10),
        ],
        make_composition_with_allele_groups(
            &["CAG", "CAA"],
            counts_with_runs(95, 5, &[10, 10, 10, 10, 10, 6, 6, 6, 6, 6]),
            counts_with_runs(45, 5, &[6; 5]),
            counts_with_runs(50, 0, &[10; 5]),
        ),
        make_genotype(3, &[10, 10], &[]),
    );
    call.read_length = 150;
    assert_eq!(estimate(&call)["CAG"], "6/10 6-9/10-10");
}

/// Sets the longest run of the first motif in the majority sequence of the locus's spanning reads
fn set_run_in_spanning_consensus(call: &mut Call, run: i32) {
    let evidence = call.composition.locus.read_run_evidence.get_mut(&1);
    evidence.unwrap().run_in_spanning_consensus = Some(run);
}

// Not in the C++ tests
#[test]
fn alleles_one_unit_apart_share_the_reads_when_the_spanning_reads_show_one_allele() {
    // Every read spans CAA + CAG x 6 + CA, which was called 7/8. The shorter allele's last base has no reads.
    let mut locus_counts = make_counts(&[(1, 60), (2, 10)], 10);
    locus_counts
        .read_run_evidence
        .insert(1, evidence(10, 10, &[6; 10], &[6; 10], &[]));
    let mut call = Call::new(
        &[
            "CAA".to_string() + &repeat("CAG", 5) + "CAN",
            "CAA".to_string() + &repeat("CAG", 6) + "CAN",
        ],
        make_composition(&["CAG", "CAA"], locus_counts),
        make_genotype(3, &[7, 8], &[]),
    );
    call.read_support = vec!["9".repeat(20) + "0", "9".repeat(23) + "0"];
    call.read_length = 150;
    assert_eq!(estimate(&call)["CAG"], "5/6 5-6/6-7");
    set_run_in_spanning_consensus(&mut call, 6);
    assert_eq!(estimate(&call)["CAG"], "6/6 5-6/6-7");
}

// Not in the C++ tests
#[test]
fn spanning_reads_that_show_one_allele_outweigh_in_repeat_reads_from_elsewhere() {
    // 4 spanning reads show the consensus's CAG x 5 + CAA + CAG x 4, and 8 in-repeat reads are from a pure expansion of
    // another locus
    let runs = [40, 40, 40, 40, 40, 40, 40, 40, 5, 5, 5, 5];
    let mut locus_counts = make_counts(&[(1, 356), (2, 4)], 12);
    locus_counts
        .read_run_evidence
        .insert(1, evidence(12, 4, &runs, &[5; 4], &[]));
    let mut call = Call::new(
        &[
            repeat("CAG", 5) + "CAA" + &repeat("CAG", 4),
            repeat("CAG", 5) + "CAA" + &repeat("CAG", 4),
        ],
        make_composition(&["CAG", "CAA"], locus_counts),
        make_genotype(3, &[10, 10], &[]),
    );
    call.read_length = 150;
    assert_eq!(estimate(&call)["CAG"], "10/10 5-10/5-10");
    set_run_in_spanning_consensus(&mut call, 5);
    assert_eq!(estimate(&call)["CAG"], "5/5 5-10/5-10");
}
