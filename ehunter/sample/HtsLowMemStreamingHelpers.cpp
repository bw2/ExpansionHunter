#include "sample/HtsLowMemStreamingHelpers.hh"

#include <algorithm>
#include <array>
#include <iostream>
#include <optional>
#include <vector>
#include <string>
#include <sstream>
#include <stdexcept>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <htslib/sam.h>
#include <htslib/hts.h>

#include "alignment/GraphVariantAlignmentStats.hh"
#include "core/GenomicRegion.hh"
#include "core/HtsHelpers.hh"
#include "core/LocusStats.hh"
#include "core/Read.hh"
#include "core/RepeatPurity.hh"
#include "core/WeightedPurityCalculator.hh"
#include "genotyping/RepeatGenotype.hh"
#include "io/LocusSpecDecoding.hh"
#include "io/ParameterLoading.hh"
#include "locus/AlleleQualityMetrics.hh"
#include "locus/MotifComposition.hh"
#include "locus/VariantAnalyzer.hh"
#include "reviewer/ConsensusSequence.hh"
#include "reviewer/Metrics.hh"
#include "reviewer/ReviewerWorkflow.hh"
#include "sample/MateExtractor.hh"
#include "spdlog/spdlog.h"


using std::string;

namespace ehunter
{


bool isRepeatGenotypeHomRef(const RepeatGenotype& genotype, int referenceSizeInUnits)
{
    return genotype.shortAlleleSizeInUnits() == referenceSizeInUnits
        && genotype.longAlleleSizeInUnits() == referenceSizeInUnits;
}


bool shouldFilterLocus(
    const LocusSpecification& locusSpec, const LocusFindings& locusFindings, bool skipHomRef, bool skipMissing)
{
    if (!skipHomRef && !skipMissing)
    {
        return false;
    }
    // A locus with no findings (decode failure, etc.) is a no-call we cannot classify; keep it.
    if (locusFindings.findingsForEachVariant.empty())
    {
        return false;
    }
    for (const auto& variantIdAndFindings : locusFindings.findingsForEachVariant)
    {
        const string& variantId = variantIdAndFindings.first;
        const VariantFindings* findings = variantIdAndFindings.second.get();

        bool hasGenotype;
        bool isHomRef;
        const RepeatFindings* repeatFindings = dynamic_cast<const RepeatFindings*>(findings);
        if (repeatFindings != nullptr)
        {
            hasGenotype = static_cast<bool>(repeatFindings->optionalGenotype());
            if (hasGenotype)
            {
                const auto& variantSpec = locusSpec.getVariantSpecById(variantId);
                const auto repeatNodeId = variantSpec.nodes().front();
                const auto& repeatUnit = locusSpec.regionGraph().nodeSeq(repeatNodeId);
                if (repeatUnit.empty())
                {
                    throw std::runtime_error(
                        "Repeat unit sequence is empty for locus " + locusSpec.locusId() + " variant " + variantId);
                }
                const int referenceSizeInUnits = variantSpec.referenceLocus().length() / repeatUnit.length();
                isHomRef = isRepeatGenotypeHomRef(*repeatFindings->optionalGenotype(), referenceSizeInUnits);
            }
            else
            {
                isHomRef = false;
            }
        }
        else
        {
            const SmallVariantFindings* smallVariantFindings = dynamic_cast<const SmallVariantFindings*>(findings);
            if (smallVariantFindings == nullptr)
            {
                // Unclassifiable findings type: keep the locus.
                return false;
            }
            hasGenotype = static_cast<bool>(smallVariantFindings->optionalGenotype());
            isHomRef = hasGenotype && smallVariantFindings->optionalGenotype()->isHomRef();
        }

        const bool isMissing = !hasGenotype;
        const bool skippable = (skipHomRef && isHomRef) || (skipMissing && isMissing);
        if (!skippable)
        {
            return false;
        }
    }
    return true;
}


bool isAToTheLeftOfB(int32_t contigIdA, int64_t posA, int32_t contigIdB, int64_t posB, bool allowEquals) {
    if (contigIdA < contigIdB) {
        return true;
    } else if (contigIdA == contigIdB) {
         if (posA < posB) {
            return true;
         } else if (allowEquals && posA == posB) {
            return true;
         }
    }
    return false;
}

bool doesAcontainB(int32_t contigIdA, int64_t startA, int64_t endA, int32_t contigIdB, int64_t startB, int64_t endB) {
    if (contigIdA != contigIdB) {
        return false;
    }
    if (startA <= startB && endA >= endB) {
        return true;
    }
    return false;
}

bool intervalsOverlap(int start1, int end1, int start2, int end2) {
    return end1 >= start2 && start1 <= end2;
}

string minimalMotifUnderShift(const string& unit)
{
    string minimal_unit = unit;
    const string double_unit = unit + unit;
    for (size_t index = 0; index != unit.length(); ++index)
    {
        string current_unit = double_unit.substr(index, unit.length());
        if (current_unit < minimal_unit)
            minimal_unit = current_unit;
    }
    return minimal_unit;
}

string computeCanonicalMotif(const string& unit, int includeReverseComplement = false)
{
    const string minimal_unit = minimalMotifUnderShift(unit);

    if (includeReverseComplement) {
        const string unit_rc = graphtools::reverseComplement(unit);
        const string minimal_unit_rc = minimalMotifUnderShift(unit_rc);

        if (minimal_unit_rc < minimal_unit)
            return minimal_unit_rc;
    }

    return minimal_unit;
}

// Function to count the longest stretch of uninterrupted repeats in a sequence starting either from the
// left or from the right.
// The comparison is deliberately case-sensitive. Read::sequence() lowercases bases with BQ <= 20, so a low-quality
// base ends the run, and one in the motif copy next to the flank keeps extendRepeatsIntoFlank's canonical-motif check
// from matching at all. This works as a base-quality filter: making these comparisons case-insensitive lost 1,018
// exact calls on HG002 chr22 (93.88% -> 92.53% exact), with every motif-size and GC-content stratum worse.
int extendRepeatIntoSequence(std::string motif, std::string sequence, bool from_end = false) {
    // If searching from the end, reverse both the sequence and repeat unit
    if (from_end) {
        std::reverse(sequence.begin(), sequence.end());
        std::reverse(motif.begin(), motif.end());
    }

    const int repeat_length = motif.length();
    const int sequence_length = sequence.length();

    int num_pure_repeats = 0;
    for (int i = 0; i <= sequence_length - repeat_length; i += repeat_length) {
        // compare() matches a substring in place; substr() would heap-allocate a string per repeat unit.
        if (sequence.compare(i, repeat_length, motif) != 0) {
            break;
        }
        num_pure_repeats++;
    }

    return num_pure_repeats;
}

std::pair<int, bool> extendRepeatsIntoFlank(
    const std::string& locus_motif,
    const std::string& flanking_sequence,
    const std::string& soft_clip_sequence,
    bool from_end = true,
    bool is_spanning_read = false
) {
    const int locus_motif_size = locus_motif.size();
    const int flanking_sequence_size = flanking_sequence.size();
    const int soft_clip_sequence_size = soft_clip_sequence.size();
    int num_extra_repeats = 0;
    int num_flanking_repeats = 0;

    // The locus motif's canonical form is invariant for the whole call; compute it once instead of
    // recomputing it for both the flank and soft-clip comparisons below.
    const std::string canonical_locus_motif = computeCanonicalMotif(locus_motif, false);

    if (flanking_sequence_size >= locus_motif_size) {
        std::string flanking_motif = from_end
            ? flanking_sequence.substr(flanking_sequence_size - locus_motif_size)
            : flanking_sequence.substr(0, locus_motif_size);

        if (computeCanonicalMotif(flanking_motif, false) == canonical_locus_motif) {
            num_flanking_repeats = extendRepeatIntoSequence(flanking_motif, flanking_sequence, from_end);
        }
    }

    if (flanking_sequence_size < locus_motif_size ||
        flanking_sequence_size - num_flanking_repeats * locus_motif_size < locus_motif_size) {
        is_spanning_read = false;
    }

    if (soft_clip_sequence_size >= locus_motif_size &&
        flanking_sequence_size - num_flanking_repeats * locus_motif_size <= 2 * locus_motif_size + 1) {
        std::string soft_clip_motif = from_end
            ? soft_clip_sequence.substr(soft_clip_sequence_size - locus_motif_size)
            : soft_clip_sequence.substr(0, locus_motif_size);

        if (computeCanonicalMotif(soft_clip_motif, false) == canonical_locus_motif) {
            num_extra_repeats += extendRepeatIntoSequence(soft_clip_motif, soft_clip_sequence, from_end);
        }
    }

    return {num_extra_repeats, is_spanning_read};
}


// processRead consumes 0-based half-open locus coordinates (start inclusive, end exclusive),
// matching the convention used by GenomicRegion and elsewhere in the codebase.
FastReadAnalysisResult processRead(
    const FullRead& read,
    int64_t locus_start_0based,
    int64_t locus_end_0based,
    const std::string& locus_motif
) {
    FastReadAnalysisResult result;

    unsigned int read_start_0based = read.s.pos;

    unsigned int aligned_read_length = 0;
    for (const auto cigar_op : read.s.cigar) {
        int op = cigar_op & BAM_CIGAR_MASK;
        int length = cigar_op >> BAM_CIGAR_SHIFT;
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CDEL || op == BAM_CREF_SKIP) {
            aligned_read_length += length;
        }
    }

    unsigned int read_end_0based = read_start_0based + aligned_read_length;

    if (read_start_0based >= locus_end_0based || read_end_0based <= locus_start_0based) {
        return result;  // Read does not overlap the repeat locus
    }
    result.overlaps_repeats = true;

    int locus_motif_size = locus_motif.size();
    bool spans_repeats_on_left = false;
    bool spans_repeats_on_right = false;

    int length_of_left_soft_clips = 0;  // None
    int length_of_right_soft_clips = 0;  // None

    int ref_offset = 0;
    int read_seq_position_0based = 0;

    int read_seq_position_0based_locus_start = -1; //None
    int read_seq_position_0based_locus_end = -1;  //None

    // Read-sequence offsets of the two locus edges, tracked independently of the anchors above for the
    // consensus tract (repeat_tract_*). Three kinds of CIGAR operation can place an edge, each handled
    // in its own branch of the loop below:
    //   - an aligned match (M/=/X), which puts a real read base at the reference position;
    //   - a whole-motif insertion abutting the edge, whose bases the genotype vote already counts;
    //   - a deletion containing the edge, where the read simply has no base at those positions and the
    //     current read position is already the first base past (or last base before) the deletion.
    // A soft clip never places an edge -- it is not aligned, so it carries no reference position. Both
    // offsets stay -1 when nothing places the corresponding edge, which excludes the read. For a spanning
    // read that can only happen when an edge falls inside a skipped-reference (N) operation, which DNA
    // aligners don't emit: otherwise M/=/X and D ops tile the aligned reference span with no gaps, so
    // each edge always falls in one of them. The residual exclusion is a zero-length tract, i.e. an
    // alignment that deletes the whole locus.
    // The start edge uses half-open containment (locus_start < op_ref_end, not <=), so an operation that
    // merely ENDS at the locus start does not claim it -- the next operation, the one actually covering
    // the first repeat base, does. The end edge keeps the inclusive bound for matches, since the tract is
    // half-open on the right and so ends exactly at an operation's end.
    // Claiming is first-wins via the == -1 guards, with one deliberate exception: the whole-motif
    // insertion branch EXTENDS an end edge the preceding match already placed (it is guarded by
    // tract_end == read_seq_position instead, so it can only ever extend the edge it directly abuts).
    int read_seq_position_0based_tract_start = -1;
    int read_seq_position_0based_tract_end = -1;

    for (const auto& cigar_op : read.s.cigar) {
        int op = cigar_op & BAM_CIGAR_MASK;  // Extract operation type
        int op_length = cigar_op >> BAM_CIGAR_SHIFT;  // Extract length

        int op_ref_start_0based, op_ref_end_0based;  // half-open: [start, end)

        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CDEL) {
            op_ref_start_0based = read_start_0based + ref_offset;
            op_ref_end_0based = op_ref_start_0based + op_length;
        } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
            op_ref_start_0based = op_ref_end_0based = read_start_0based + ref_offset;
        } else {
            if (op == BAM_CREF_SKIP) {
                // Skipped reference bases (N) consume no read bases but move the later operations along the reference
                ref_offset += op_length;
            } else if (op != BAM_CHARD_CLIP) {
                spdlog::warn("Unexpected CIGAR operation '{}' in read {}", op, read.r.readId().toString());
            }
            continue;
        }

        const int min_overhang_for_spanning_read = 2;
        if (locus_start_0based - op_ref_start_0based >= min_overhang_for_spanning_read) {
            spans_repeats_on_left = true;
        }
        if (op_ref_end_0based - locus_end_0based >= min_overhang_for_spanning_read) {
            spans_repeats_on_right = true;
        }

        // A deletion consumes no read bases, so a locus edge inside (or at the end of) one maps to the current read
        // position, the first read base after the deleted stretch, not to a reference offset into the deletion
        if (read_seq_position_0based_locus_start == -1 && op_ref_start_0based <= locus_start_0based && op_ref_end_0based >= locus_start_0based) {
            read_seq_position_0based_locus_start
                = read_seq_position_0based + (op == BAM_CDEL ? 0 : locus_start_0based - op_ref_start_0based);
        }

        if (read_seq_position_0based_locus_end == -1 && op_ref_start_0based <= locus_end_0based && op_ref_end_0based >= locus_end_0based) {
            read_seq_position_0based_locus_end
                = read_seq_position_0based + (op == BAM_CDEL ? 0 : locus_end_0based - op_ref_start_0based);
        }

        // Consensus-tract edges. One branch per operation that can place an edge -- match, whole-motif
        // insertion abutting the edge, deletion containing the edge; see the declarations above for the
        // reasoning behind each and for why the start bound is strict.
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            if (read_seq_position_0based_tract_start == -1 && op_ref_start_0based <= locus_start_0based
                && locus_start_0based < op_ref_end_0based) {
                read_seq_position_0based_tract_start
                    = read_seq_position_0based + locus_start_0based - op_ref_start_0based;
            }

            if (read_seq_position_0based_tract_end == -1 && op_ref_start_0based <= locus_end_0based
                && locus_end_0based <= op_ref_end_0based) {
                read_seq_position_0based_tract_end
                    = read_seq_position_0based + locus_end_0based - op_ref_start_0based;
            }
        } else if (op == BAM_CINS && op_length % locus_motif_size == 0) {
            // A whole-motif insertion sitting exactly on a locus edge is how an aligner represents an
            // expansion whose extra copies it pushed just outside the repeat region. The genotype vote
            // already counts those bases (the BAM_CINS branch below), so the tract has to take them too:
            // otherwise this read reports the REFERENCE-length sequence for an expanded allele, and its
            // tract stops matching the allele it voted for. Insertions further out are separated from
            // the tract by flank bases and cannot be spliced in, so only the abutting ones qualify.
            if (read_seq_position_0based_tract_start == -1 && op_ref_start_0based == locus_start_0based) {
                read_seq_position_0based_tract_start = read_seq_position_0based;
            }

            if (op_ref_start_0based == locus_end_0based
                && read_seq_position_0based_tract_end == read_seq_position_0based) {
                read_seq_position_0based_tract_end += op_length;
            }
        } else if (op == BAM_CDEL) {
            // A locus edge landing inside a deletion still has a well-defined tract boundary: the read
            // carries no base at those reference positions, and a deletion consumes no read bases, so the
            // read position here already IS the first base after (or the last base before) the deleted
            // stretch. The genotype vote treats deletions the same way -- a D adds nothing to
            // repeat_sequence_size_in_base_pairs -- so the tract and the vote stay in agreement.
            // This case is common rather than exotic: aligners left-align an STR deletion onto the locus
            // boundary, so refusing these reads drops the shorter allele of many heterozygous calls.
            if (read_seq_position_0based_tract_start == -1 && op_ref_start_0based <= locus_start_0based
                && locus_start_0based < op_ref_end_0based) {
                read_seq_position_0based_tract_start = read_seq_position_0based;
            }

            if (read_seq_position_0based_tract_end == -1 && op_ref_start_0based <= locus_end_0based
                && locus_end_0based < op_ref_end_0based) {
                read_seq_position_0based_tract_end = read_seq_position_0based;
            }
        }

        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            if (op_ref_end_0based > locus_start_0based && op_ref_start_0based < locus_end_0based) {
                int op_first_base_within_locus_0based;
                if (op_ref_start_0based < locus_start_0based) {
                    op_first_base_within_locus_0based = read_seq_position_0based + (locus_start_0based - op_ref_start_0based);
                } else {
                    op_first_base_within_locus_0based = read_seq_position_0based;
                }

                int op_end_within_locus_0based;  // exclusive end (in read seq coordinates)
                if (op_ref_start_0based < locus_start_0based) {
                    op_end_within_locus_0based = std::min<int64_t>(
                        read_seq_position_0based + op_length,
                        op_first_base_within_locus_0based + (locus_end_0based - locus_start_0based)
                    );
                } else {
                    op_end_within_locus_0based = std::min<int64_t>(
                        read_seq_position_0based + op_length,
                        op_first_base_within_locus_0based + (locus_end_0based - op_ref_start_0based)
                    );
                }
                result.repeat_sequence_size_in_base_pairs += op_end_within_locus_0based - op_first_base_within_locus_0based;
            }
        } else if (op == BAM_CINS) {
            // intervalsOverlap uses closed-interval semantics; convert the half-open locus to closed bounds.
            // Padding is asymmetric: left bound by (motif_size + 1), right bound by motif_size — this matches
            // the half-open-to-closed conversion pinned by the InsertionJustBeyondPaddingIsNotCounted test.
            bool has_overlap = intervalsOverlap(op_ref_start_0based, op_ref_end_0based,
                locus_start_0based - locus_motif_size - 1, locus_end_0based + locus_motif_size);
            if (has_overlap && op_length % locus_motif_size == 0) {
                result.repeat_sequence_size_in_base_pairs += op_length;
                // An insertion at or between the locus edges lies inside the repeat tract (see the tract-edge
                // branches above); one further out has flank bases between it and the locus, so it does not.
                if (op_ref_start_0based < locus_start_0based) {
                    result.whole_motif_inserted_bases_left_of_repeat_tract += op_length;
                } else if (op_ref_start_0based > locus_end_0based) {
                    result.whole_motif_inserted_bases_right_of_repeat_tract += op_length;
                }
            }
            // Inserted bases within the repeat (quality metric): count impurity insertions only —
            // those inside the locus whose length is NOT a whole number of motifs. Whole-motif
            // insertions are clean repeat-count changes (the allele-vs-reference size), already
            // captured by the genotype, so excluding them keeps this an interruption/impurity signal.
            if (op_ref_start_0based >= locus_start_0based && op_ref_start_0based <= locus_end_0based
                && op_length % locus_motif_size != 0) {
                result.inserted_bases_within_repeat += op_length;
            }
        } else if (op == BAM_CSOFT_CLIP) {
            if (ref_offset == 0) {
                length_of_left_soft_clips = op_length;
            } else {
                length_of_right_soft_clips = op_length;
            }
        } else if (op == BAM_CDEL) {
            // Deleted bases within the repeat (quality metric): impurity deletions only — the deletion's
            // overlap with the locus, counted only when the deletion length is NOT a whole number of
            // motifs. Whole-motif deletions are clean repeat-count changes already captured by the call.
            if (op_length % locus_motif_size != 0) {
                const int64_t overlap_start = std::max<int64_t>(op_ref_start_0based, locus_start_0based);
                const int64_t overlap_end = std::min<int64_t>(op_ref_end_0based, locus_end_0based);
                if (overlap_end > overlap_start) {
                    result.deleted_bases_within_repeat += static_cast<int>(overlap_end - overlap_start);
                }
            }
        }

        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CDEL) {
            ref_offset += op_length;
        }

        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CINS || op == BAM_CSOFT_CLIP) {
            read_seq_position_0based += op_length;
        }
    }

    result.is_spanning_read = spans_repeats_on_left && spans_repeats_on_right;
    // Breakpoint support follows the full genotyper's rule (GraphVariantAlignmentStatsCalculator), which needs more
    // aligned bases on each side than the overhang that makes a read spanning above
    result.spans_left_breakpoint = locus_start_0based - read_start_0based >= kMinBreakpointSpan
        && read_end_0based - locus_start_0based >= kMinBreakpointSpan;
    result.spans_right_breakpoint = read_end_0based - locus_end_0based >= kMinBreakpointSpan
        && locus_end_0based - read_start_0based >= kMinBreakpointSpan;

    const std::string& readSequence = read.r.sequence();
    const int read_sequence_length = readSequence.length();

    // ReadRepeatPurity (fast path): compare the read's in-repeat tract (read-sequence coordinates
    // [locus_start, locus_end)) against a perfect consecutive repeat sequence of the motif anchored
    // at the repeat-region start.
    // Only spanning reads feed the metric downstream, but the counts are filled whenever both bounds
    // are known so the function stays self-contained and testable.
    if (read_seq_position_0based_locus_start >= 0
        && read_seq_position_0based_locus_end >= read_seq_position_0based_locus_start
        && read_seq_position_0based_locus_end <= read_sequence_length) {
        const std::string repeat_tract = readSequence.substr(
            read_seq_position_0based_locus_start,
            read_seq_position_0based_locus_end - read_seq_position_0based_locus_start);
        const RepeatSequencePurity purity = computeRepeatSequencePurity(repeat_tract, locus_motif);
        result.matched_bases_within_repeat = static_cast<int>(purity.matchedBases);
        result.repeat_read_bases = static_cast<int>(purity.totalBases);
    }

    // The read's repeat tract, exported for per-allele consensus building: the read bases between the
    // two locus edges. Deliberately computed from its own anchors rather than from the purity tract
    // above, so ReadRepeatPurity is unchanged by this.
    if (read_seq_position_0based_tract_start >= 0
        && read_seq_position_0based_tract_end > read_seq_position_0based_tract_start
        && read_seq_position_0based_tract_end <= read_sequence_length) {
        result.repeat_tract_start = read_seq_position_0based_tract_start;
        result.repeat_tract_length
            = read_seq_position_0based_tract_end - read_seq_position_0based_tract_start;
    }

    std::string left_flank_bases = (read_seq_position_0based_locus_start > 0) ?
        readSequence.substr(length_of_left_soft_clips, read_seq_position_0based_locus_start - length_of_left_soft_clips)
        : "";

    std::string right_flank_bases = (read_seq_position_0based_locus_end >= 0 && read_seq_position_0based_locus_end <= read_sequence_length) ?
        (length_of_right_soft_clips > 0 ?
            readSequence.substr(read_seq_position_0based_locus_end, std::max(0, read_sequence_length - read_seq_position_0based_locus_end - length_of_right_soft_clips))
            : readSequence.substr(read_seq_position_0based_locus_end))
        : "";

    std::string left_soft_clip_sequence = length_of_left_soft_clips > 0 ? readSequence.substr(0, length_of_left_soft_clips) : "";
    std::string right_soft_clip_sequence = length_of_right_soft_clips > 0 ? readSequence.substr(read_sequence_length - length_of_right_soft_clips) : "";

    std::pair<int, bool> resultsFromExtendingToTheLeft = extendRepeatsIntoFlank(locus_motif, left_flank_bases,
        left_soft_clip_sequence, true, result.is_spanning_read);
    auto num_extra_repeats_left = resultsFromExtendingToTheLeft.first;
    auto is_spanning_read_left = resultsFromExtendingToTheLeft.second;

    std::pair<int, bool> resultsFromExtendingToTheRight = extendRepeatsIntoFlank(locus_motif, right_flank_bases,
        right_soft_clip_sequence, false, result.is_spanning_read);
    auto num_extra_repeats_right = resultsFromExtendingToTheRight.first;
    auto is_spanning_read_right = resultsFromExtendingToTheRight.second;

    result.is_spanning_read = is_spanning_read_left && is_spanning_read_right;
    if (num_extra_repeats_left > 0 || num_extra_repeats_right > 0) {
        result.soft_clipped_bases_contain_repetitive_sequence = true;
        result.repeat_sequence_size_in_base_pairs += (num_extra_repeats_left + num_extra_repeats_right) * locus_motif_size;
    }

    return result;
}


// the same weighted-purity test IrrPairFinder uses to recognize in-repeat reads
constexpr double kMinWeightedPurityOfInRepeatRead = 0.90;

bool hasEnoughInRepeatReadsForFullGenotyping(
    const std::vector<std::shared_ptr<FullReadPair>>& readPairs, const std::string& locusMotif)
{
    // Never at homopolymers: on two-color sequencers, reads whose signal fails become runs of G, which pass as
    // in-repeat reads at C and G homopolymers (at about a quarter of them in many 1000 Genomes samples), and the
    // full genotyper then called alleles of 200-300 repeats where the fast path's call was right. A and T
    // homopolymers are left out too, on purpose, so that every homopolymer keeps the routing it had before this check
    // was added; none of the known disease loci is a homopolymer.
    if (locusMotif.size() == 1) {
        return false;
    }

    // two, so that a single read from another copy of the motif elsewhere in the genome isn't enough
    constexpr int kMinInRepeatReads = 2;

    const WeightedPurityCalculator purityCalculator(locusMotif);
    int numInRepeatReads = 0;
    for (const auto& readPair : readPairs) {
        for (const auto* read : { readPair->firstMate ? &*readPair->firstMate : nullptr,
                                  readPair->secondMate ? &*readPair->secondMate : nullptr }) {
            if (read == nullptr) {
                continue;
            }
            const std::string& sequence = read->r.sequence();
            if (purityCalculator.meetsMinPurity(sequence.data(), sequence.size(), kMinWeightedPurityOfInRepeatRead)
                    && ++numInRepeatReads >= kMinInRepeatReads) {
                return true;
            }
        }
    }
    return false;
}


bool hasReadLengthStretchOfInRepeatSequence(
    const std::string& referenceSequence, const std::string& locusMotif, const int readLength)
{
    if (readLength <= 0 || static_cast<int>(referenceSequence.size()) < readLength) {
        return false;
    }
    // Lower than kMinWeightedPurityOfInRepeatRead: reads from an imperfect repeat score higher than the reference does
    // (low-quality bases are lowercase, which never scores as a mismatch), so in a VNTR whose reference windows score
    // 0.80-0.85 reads already pass 0.90. Near the known disease loci, reference windows score at most 0.64 (except FGF14).
    constexpr double kMinWeightedPurityOfReferenceStretch = 0.75;
    const WeightedPurityCalculator purityCalculator(locusMotif);
    // windows a tenth of a read apart, so any in-repeat stretch at least that much longer than a read is found
    const int step = std::max(1, readLength / 10);
    for (size_t start = 0; start + readLength <= referenceSequence.size(); start += step) {
        if (purityCalculator.meetsMinPurity(
                referenceSequence.data() + start, static_cast<std::size_t>(readLength),
                kMinWeightedPurityOfReferenceStretch)) {
            return true;
        }
    }
    return false;
}


CountTable countReadsByRepeatSizeInUnits(const std::map<int, int>& readCountsByRepeatSizeInBasePairs, int motifSize) {
    CountTable readCountsByRepeatSizeInUnits;
    for (const auto& repeatSizeAndReadCount : readCountsByRepeatSizeInBasePairs) {
        readCountsByRepeatSizeInUnits.incrementCountOf(repeatSizeAndReadCount.first / motifSize, repeatSizeAndReadCount.second);
    }
    return readCountsByRepeatSizeInUnits;
}


int countUnitsContinuingTheTractPeriod(
    const std::string& readBases, int tractStart, int tractEnd, int motifSize, int maxUnits, bool towardTheLeft)
{
    // An unknown base (N) never continues the period
    auto sameBase = [](char first, char second)
    {
        const int upperFirst = std::toupper(static_cast<unsigned char>(first));
        return upperFirst != 'N' && upperFirst == std::toupper(static_cast<unsigned char>(second));
    };
    int periodicBases = 0;
    if (towardTheLeft)
    {
        // Each base before the tract must equal the base one motif length after it
        for (int position = tractStart - 1; position >= 0 && periodicBases < maxUnits * motifSize
             && position + motifSize < tractEnd && sameBase(readBases[position], readBases[position + motifSize]);
             --position)
        {
            ++periodicBases;
        }
    }
    else
    {
        // Each base after the tract must equal the base one motif length before it
        for (int position = tractEnd; position < static_cast<int>(readBases.size())
             && periodicBases < maxUnits * motifSize && position - motifSize >= tractStart
             && sameBase(readBases[position], readBases[position - motifSize]);
             ++position)
        {
            ++periodicBases;
        }
    }
    return periodicBases / motifSize;
}


bool trySplitHomozygousFastPathTracts(
    const std::vector<const FastPathSpanningTract*>& tracts, int tractLength,
    std::vector<const FastPathSpanningTract*>& cluster0Tracts, std::vector<const FastPathSpanningTract*>& cluster1Tracts)
{
    cluster0Tracts.clear();
    cluster1Tracts.clear();
    const size_t nTracts = tracts.size();
    if (nTracts < 6 || tractLength <= 0)
    {
        return false;
    }

    // Uppercase A/C/G/T mark high-quality bases (BQ > 20) in Read::sequence(); lowercase bases are low-quality.
    auto highQualityBaseIndex = [](char c) -> int
    {
        switch (c)
        {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return -1;
        }
    };

    // Discover columns with two well-supported high-quality bases (>= 3 reads and >= 25% share for the 2nd base)
    std::vector<int> hetPositions;
    for (int p = 0; p < tractLength; ++p)
    {
        std::array<int, 4> counts { { 0, 0, 0, 0 } };
        int totalHq = 0;
        for (const FastPathSpanningTract* tract : tracts)
        {
            const int idx = highQualityBaseIndex(tract->bases[p]);
            if (idx >= 0)
            {
                ++counts[idx];
                ++totalHq;
            }
        }
        if (totalHq < 6)
        {
            continue;
        }
        int top1 = 0;
        int top2 = 0;
        for (int c : counts)
        {
            if (c > top1)
            {
                top2 = top1;
                top1 = c;
            }
            else if (c > top2)
            {
                top2 = c;
            }
        }
        if (top2 >= 3 && top2 * 4 >= totalHq)
        {
            hetPositions.push_back(p);
        }
    }
    if (hetPositions.empty())
    {
        return false;
    }

    // Cluster tracts by exact high-quality base signature at the discovered het columns (tracts with any low-quality
    // or non-ACGT base at a het column are excluded from both clusters, which also counts against the 80% purity gate)
    std::map<std::string, std::vector<const FastPathSpanningTract*>> clustersBySignature;
    std::string sig(hetPositions.size(), ' ');
    for (const FastPathSpanningTract* tract : tracts)
    {
        bool allHighQuality = true;
        for (size_t k = 0; k < hetPositions.size(); ++k)
        {
            const char b = tract->bases[hetPositions[k]];
            if (highQualityBaseIndex(b) < 0)
            {
                allHighQuality = false;
                break;
            }
            sig[k] = b;
        }
        if (allHighQuality)
        {
            clustersBySignature[sig].push_back(tract);
        }
    }
    if (clustersBySignature.size() < 2)
    {
        return false;
    }

    // Pick top 2 clusters deterministically (count descending, signature ascending on ties)
    const std::vector<const FastPathSpanningTract*>* best0 = nullptr;
    const std::vector<const FastPathSpanningTract*>* best1 = nullptr;
    for (const auto& sigAndTracts : clustersBySignature)
    {
        const auto& clusterTracts = sigAndTracts.second;
        if (best0 == nullptr || clusterTracts.size() > best0->size())
        {
            best1 = best0;
            best0 = &clusterTracts;
        }
        else if (best1 == nullptr || clusterTracts.size() > best1->size())
        {
            best1 = &clusterTracts;
        }
    }
    if (best0 == nullptr || best1 == nullptr)
    {
        return false;
    }

    const size_t c0Size = best0->size();
    const size_t c1Size = best1->size();
    // Strict support and purity gates: >= 3 reads and >= 25% share for minor cluster, >= 80% of all tracts in top-2
    if (c1Size < 3 || c1Size * 4 < (c0Size + c1Size) || (c0Size + c1Size) * 5 < nTracts * 4)
    {
        return false;
    }

    // Strand balance (both strands on BOTH clusters) and mapping quality (mean MAPQ >= 20 on BOTH clusters)
    auto passesStrandAndMapq = [](const std::vector<const FastPathSpanningTract*>& clusterTracts) -> bool
    {
        int fwd = 0;
        int rev = 0;
        int64_t mapqSum = 0;
        for (const FastPathSpanningTract* tract : clusterTracts)
        {
            if (tract->isReversed)
            {
                ++rev;
            }
            else
            {
                ++fwd;
            }
            mapqSum += tract->mapq;
        }
        return fwd >= 1 && rev >= 1 && mapqSum >= static_cast<int64_t>(20) * static_cast<int64_t>(clusterTracts.size());
    };
    if (!passesStrandAndMapq(*best0) || !passesStrandAndMapq(*best1))
    {
        return false;
    }

    cluster0Tracts = *best0;
    cluster1Tracts = *best1;
    return true;
}


bool processLocusFast(
    const ProgramParameters& params, Reference& reference, const LocusDescription& locusDescription,
    const std::vector<std::shared_ptr<FullReadPair>>& readPairs, bool reservoirSampled, int typicalReadLength,
    IterativeJsonWriter& jsonWriter, IterativeVcfWriter& vcfWriter) {

    // Per-locus fast-path timing (thread-CPU clock), mirroring the full-genotyper path in
    // HtsLowMemStreamingSampleAnalysis.cpp; covers graph decode + read processing + heuristic genotyping.
    // Only sampled under --output-genotype-timing. Started before the structural fall-back checks below; the
    // measured value is only read on the paths that emit a fast-path record.
    const bool recordGenotypingTime = params.outputGenotypeTiming();
    timespec genotypingStart{};
    if (recordGenotypingTime) { clock_gettime(CLOCK_THREAD_CPUTIME_ID, &genotypingStart); }

    // Marks findings as a fast-path genotype and stops the genotyping clock
    auto annotateFastPathFindings = [&](RepeatFindings& findings) {
        findings.setQuickGenotype(true);
        findings.setReservoirSampling(reservoirSampled);  // read set capped by --max-depth
        if (recordGenotypingTime) {
            timespec genotypingEnd{};
            clock_gettime(CLOCK_THREAD_CPUTIME_ID, &genotypingEnd);
            findings.setGenotypingTimeMillis(
                (genotypingEnd.tv_sec - genotypingStart.tv_sec) * 1e3
                + (genotypingEnd.tv_nsec - genotypingStart.tv_nsec) / 1e6);
        }
    };

    // --plot-all requests a REViewer image for every locus. The fast path performs no read-to-graph
    // realignment, so it can neither render an image nor compute the graph-based metrics REViewer needs;
    // decline up front so the full genotyper handles (and plots) this locus. (--plot-all and
    // --disable-all-plots are mutually exclusive, so the guard is belt-and-suspenders.)
    // Skip this under --genotyping-approach only-quick: full genotyping is disabled then, so declining would
    // only drop the locus to a skipped record (no genotype, no plot) -- keep the fast genotype instead.
    const bool onlyQuick = params.genotypingApproach() == OptimizedStreamingGenotypingApproach::kOnlyQuick;
    if (params.plotAll() && !params.disableAllPlots() && !onlyQuick) {
        return false;
    }

    // The RFC1 motif analysis (on by default at the RFC1 locus, see decodeUseRFC1MotifAnalysis) reads the motifs from
    // the reads' alignments to the locus graph, which the fast path doesn't compute, so a fast-path genotype would
    // silently lack its call. Decline so the full genotyper runs it, except under only-quick, as for --plot-all above.
    if (locusDescription.useRFC1MotifAnalysis() && !onlyQuick) {
        return false;
    }

    if (locusDescription.numReferenceRegions() != 1) {
        // fast processing is only implemented for loci with a single repeat region
        return false;
    }

    const auto& variantTypes = locusDescription.variantTypesFromUser();
    if (variantTypes.size() != 1
        || (variantTypes.front() != VariantTypeFromUser::kCommonRepeat
            && variantTypes.front() != VariantTypeFromUser::kRareRepeat)) {
        // fast processing only handles repeat variants; SmallVariant/SMN loci must go through full genotyping
        // without calling extendFlanks=false decode on swap/SNV structures
        return false;
    }

    // A locus that can't be decoded (e.g. a malformed LocusStructure, or a contig missing from the reference FASTA) is
    // left to the full genotyper, which logs the error for this locus instead of the exception aborting the run.
    // Under only-quick no full genotyper runs, so the error is logged and recorded here, with the same skip reason the
    // zero-coverage path gives it.
    std::optional<LocusSpecification> decodedLocusSpec;
    try {
        decodedLocusSpec.emplace(decodeLocusSpecification(locusDescription, reference, params.heuristics(), false));
    } catch (const std::exception& e) {
        if (!onlyQuick) {
            return false;
        }
        spdlog::error("Error while processing {}: {}", locusDescription.locusId(), e.what());
        jsonWriter.addSkippedRecord(locusDescription.locusId(), "error");
        return true;
    }
    const LocusSpecification& locusSpec = *decodedLocusSpec;
    if (locusSpec.variantSpecs().size() != 1) {
        return false;
    }
    if (locusSpec.variantSpecs().front().classification().type != VariantType::kRepeat) {
        // fast processing only handles repeat variants; SmallVariant loci must go through full genotyping
        return false;
    }
    const GenomicRegion locusReferenceRegion = locusDescription.referenceRegion(0);
    const auto repeatNodeId = locusSpec.variantSpecs().front().nodes().front();
    const string& locusMotif = locusSpec.regionGraph().nodeSeq(repeatNodeId);
    const int locusMotifSize = locusMotif.size();
    // The soft-clip checks compare read bases to the motif literally, so they never match an IUPAC motif such as
    // PHOX2B's GCN, and expansion reads would go unnoticed. The full genotyper's graph alignment handles IUPAC codes.
    // Under only-quick the fast genotype is kept, as for --plot-all above.
    if (locusMotif.find_first_not_of("ACGT") != string::npos && !onlyQuick) {
        return false;
    }

    // Coverage/ReadLength/FragmentLength are measured over the reference flanks, the same way the full
    // genotyper measures them from graph alignments, so the emitted fields mean the same thing in both
    // modes. The flanks are regionExtensionLength bases on either side of the repeat -- exactly the
    // window this locus's reads were collected over, so every read the estimate needs is already cached.
    LocusStatsCalculatorFromReadAlignments locusStatsCalculator(
        locusDescription.chromType(), locusReferenceRegion, params.heuristics().regionExtensionLength(),
        reference.contigInfo().getContigSize(locusReferenceRegion.contigIndex()));

    int mappedReadCount = 0;
    float averageMapQAtLocus = 0.0;
    for (const auto& readPair : readPairs) {
        if (readPair->firstMate && readPair->firstMate->s.isMapped) {
            averageMapQAtLocus += readPair->firstMate->s.mapq;
            ++mappedReadCount;
        }
        if (readPair->secondMate && readPair->secondMate->s.isMapped) {
            averageMapQAtLocus += readPair->secondMate->s.mapq;
            ++mappedReadCount;
        }
        locusStatsCalculator.inspect(*readPair);
    }
    if (mappedReadCount > 0) {
        averageMapQAtLocus /= mappedReadCount;
    }

    const LocusStats& locusStats = locusStatsCalculator.estimate(params.sample().sex());
    LocusFindings locusFindings(locusStats);

    const std::string& variantId = locusDescription.variantId(0); // Access the first and only variant ID

    auto writeRecords = [&]() {
        addMotifComposition(params, reference, locusSpec, locusFindings, readPairs, typicalReadLength);
        jsonWriter.addRecord(locusSpec, locusFindings);
        vcfWriter.addRecords(locusSpec, locusFindings);
    };

    // The full genotyper's low-depth check (honoring --min-locus-coverage and per-locus catalog
    // MinimalLocusCoverage), which, as there, comes before anything the reads show about the alleles. When
    // full genotyping is enabled, hand low-BAM-coverage loci to the full genotyper so paralog-mapped or unmapped mates
    // (e.g. segmental duplications such as NOTCH2NLC) can be graph-realigned before deciding isLowDepth; genuinely
    // low-depth loci still receive a LowDepth no-call there. Under --genotyping-approach only-quick (no full
    // fallback), emit the LowDepth no-call directly.
    if (isLocusLowDepth(locusStats, locusSpec.genotyperParameters().minLocusCoverage)) {
        if (!onlyQuick) {
            return false;
        }
        if (params.skipMissingGenotypes()) {
            return true;
        }
        auto repeatFindingsPtr = std::make_unique<RepeatFindings>(
            CountTable(), CountTable(), CountTable(), locusStats.alleleCount(), boost::none,
            GenotypeFilter::kLowDepth);
        annotateFastPathFindings(*repeatFindingsPtr);
        locusFindings.findingsForEachVariant.emplace(variantId, std::move(repeatFindingsPtr));
        writeRecords();
        return true;
    }

    // iterate over each read pair
    std::vector<int> soft_clipped_read_repeat_sequence_sizes;
    std::map<int, int> allele_size_spanning_read_votes;
    std::map<int, int> allele_size_soft_clipped_read_votes;
    std::map<int, int> allele_size_flanking_read_votes;
    // Per-spanning-allele-size accumulators for the allele quality metrics (keyed by repeat size in bp).
    struct SpanningReadStats {
        int forwardReads = 0;
        int reverseReads = 0;
        long insertedBases = 0;
        long deletedBases = 0;
        long matchedRepeatReadBases = 0; // ReadRepeatPurity numerator (bases matching the motif)
        long totalRepeatReadBases = 0;   // ReadRepeatPurity denominator (repeat-region read bases)
    };
    std::map<int, SpanningReadStats> allele_size_spanning_read_stats;

    // Per-allele consensus sequences (on unless --dont-output-consensus-sequences). Spanning-read repeat
    // tracts are collected in two nested levels, because the two quantities involved are NOT
    // interchangeable and each level needs a different one:
    //   - the OUTER key is the allele size in whole motif units the read voted for
    //     (repeat_sequence_size_in_base_pairs / motif size, exactly how num_repeats below derives the
    //     called allele). Keying on this guarantees every read ends up under the allele it actually
    //     supported, so a called allele can never come up empty while reads voted for it;
    //   - the INNER key is the TRACT LENGTH -- the number of read bases between the two locus edges.
    //     Grouping by it makes every tract in a group the same length, which is what lets the consensus
    //     be a plain column-wise majority with no realignment.
    // The two diverge when the locus reference length is not a whole multiple of the motif, and per-read
    // when the aligner places an indel at or near a locus boundary (a whole-motif insertion just outside
    // the locus counts toward the vote via the padding in the BAM_CINS branch of processRead, but
    // contributes no tract bases). Keying the outer level on the vote is what keeps those reads with
    // their own allele; only the tract length they contribute differs, which the inner level absorbs.
    const bool buildConsensus = params.enableConsensusSequences();
    // `bases` points into each read's own sequence buffer rather than copying: the locus cache owning the
    // reads outlives this call, so the bases stay valid for the whole function. Kept as one flat vector
    // so the read loop pays a single push_back per read; the grouping by allele and tract length happens
    // once afterwards, off the hot path (and, for --output-genotype-timing, outside the genotyping clock).
    // unitsLeftOfTract and unitsRightOfTract are the units the read's vote counts that its tract leaves out (see
    // FastReadAnalysisResult::whole_motif_inserted_bases_left_of_repeat_tract).
    std::vector<FastPathSpanningTract> spanning_read_tracts;
    int numReadsSpanningLeftBreakpoint = 0;
    int numReadsSpanningRightBreakpoint = 0;

    for (const auto& readPair : readPairs) {

        // secondMate is empty for a single-ended entry (mate unmapped/unavailable); skip it below.
        const FullRead* reads[] = {
            readPair->firstMate ? &*readPair->firstMate : nullptr,
            readPair->secondMate ? &*readPair->secondMate : nullptr };

        // process the read and its alignment stats, followed by the mate and its alignment stats
        for (const auto* read : reads) {
            if (read == nullptr) {
                continue;
            }
            if (!read->s.isMapped || read->s.isSupplementaryAlignment || read->s.isSecondaryAlignment) {
                continue;
            }
            if (read->s.chromId != locusReferenceRegion.contigIndex()) {
                continue;
            }

            if (read->s.mapq <= 3 && averageMapQAtLocus >= 20) {
                // ignore reads with unusually low mapQ
                continue;
            }

            //print the read you're processing
            const FastReadAnalysisResult& readAnalysisResult = processRead(
               *read, locusReferenceRegion.start(), locusReferenceRegion.end(), locusMotif);

            if (!readAnalysisResult.overlaps_repeats) {
                continue;
            }
            if (readAnalysisResult.spans_left_breakpoint) {
                ++numReadsSpanningLeftBreakpoint;
            }
            if (readAnalysisResult.spans_right_breakpoint) {
                ++numReadsSpanningRightBreakpoint;
            }


            if (readAnalysisResult.is_spanning_read && !readAnalysisResult.soft_clipped_bases_contain_repetitive_sequence) {
                const int spanningSizeBp = readAnalysisResult.repeat_sequence_size_in_base_pairs;
                allele_size_spanning_read_votes[spanningSizeBp]++;
                SpanningReadStats& stats = allele_size_spanning_read_stats[spanningSizeBp];
                if (read->r.isReversed()) {
                    stats.reverseReads++;
                } else {
                    stats.forwardReads++;
                }
                stats.insertedBases += readAnalysisResult.inserted_bases_within_repeat;
                stats.deletedBases += readAnalysisResult.deleted_bases_within_repeat;
                stats.matchedRepeatReadBases += readAnalysisResult.matched_bases_within_repeat;
                stats.totalRepeatReadBases += readAnalysisResult.repeat_read_bases;
                if (buildConsensus && readAnalysisResult.repeat_tract_length > 0) {
                    const std::string& readBases = read->r.sequence();
                    const int tractStart = readAnalysisResult.repeat_tract_start;
                    const int tractEnd = tractStart + readAnalysisResult.repeat_tract_length;
                    const int unitsLeftOfTract
                        = readAnalysisResult.whole_motif_inserted_bases_left_of_repeat_tract / locusMotifSize;
                    const int unitsRightOfTract
                        = readAnalysisResult.whole_motif_inserted_bases_right_of_repeat_tract / locusMotifSize;
                    spanning_read_tracts.push_back(
                        FastPathSpanningTract{ readBases.data() + tractStart,
                                               readAnalysisResult.repeat_tract_length,
                                               spanningSizeBp / locusMotifSize,
                                               unitsLeftOfTract,
                                               unitsRightOfTract,
                                               read->r.isReversed(),
                                               static_cast<uint8_t>(std::min(read->s.mapq, 255)),
                                               countUnitsContinuingTheTractPeriod(
                                                   readBases, tractStart, tractEnd, locusMotifSize, unitsLeftOfTract, true),
                                               countUnitsContinuingTheTractPeriod(
                                                   readBases, tractStart, tractEnd, locusMotifSize, unitsRightOfTract, false) });
                }
            }
            if (readAnalysisResult.soft_clipped_bases_contain_repetitive_sequence) {
                soft_clipped_read_repeat_sequence_sizes.push_back(readAnalysisResult.repeat_sequence_size_in_base_pairs);
            }
            // Flanking read: overlaps the repeat but anchored on only one side (not spanning), and its
            // soft-clips carry no repeat sequence (those are handled separately above as larger-allele
            // support). repeat_sequence_size_in_base_pairs is a lower bound on this read's repeat content.
            if (!readAnalysisResult.is_spanning_read && !readAnalysisResult.soft_clipped_bases_contain_repetitive_sequence) {
                allele_size_flanking_read_votes[readAnalysisResult.repeat_sequence_size_in_base_pairs]++;
            }
        }
    }

    int num_soft_clipped_reads_supporting_larger_allele_than_any_spanning_read = 0;

    // Bins with a single spanning read count too. Matching clips only to bins with at least 2 spanning reads, so a stray
    // spanning read can't absorb them, was measured on HG002 chr22 (2026-12-18): 184 calls changed, 54 closer to truth
    // and 125 farther (net -42 exact), mostly by sending loci to the full genotyper.
    for (int soft_clipped_read_repeat_sequence_size : soft_clipped_read_repeat_sequence_sizes) {
        //
        std::vector<int> consistent_with_repeat_sequence_sizes;
        for (auto it = allele_size_spanning_read_votes.begin(); it != allele_size_spanning_read_votes.end(); ++it) {
            int s = it->first;
            if (soft_clipped_read_repeat_sequence_size <= s) {
                consistent_with_repeat_sequence_sizes.push_back(s);
            }
        }

        // if this soft clipped repeat sequence size is consistent with only one of the allele sizes from spanning reads,
        // record it as a vote for that allele size
        if (consistent_with_repeat_sequence_sizes.size() == 1) {
            allele_size_soft_clipped_read_votes[consistent_with_repeat_sequence_sizes.front()]++;
        } else if (consistent_with_repeat_sequence_sizes.empty()) {
            num_soft_clipped_reads_supporting_larger_allele_than_any_spanning_read++;
        }
    }

	if (num_soft_clipped_reads_supporting_larger_allele_than_any_spanning_read >= 2) {
        return false;
    }

    // The votes above come only from reads anchored in a flank, so they can't show an allele longer than a read.
    // The evidence for such an allele is in-repeat reads, which the full genotyper uses and this fast path doesn't:
    // without this check, expansions such as a 67-repeat ATXN3 allele were called homozygous for the normal allele.
    // In-repeat reads mean nothing, though, where the reference near the locus is itself a stretch of the motif
    // longer than a read (e.g. a short locus inside a long VNTR), since every read from that stretch is one. This
    // exemption also covers FGF14, whose reference is ~150 bp of GAA, so there only soft-clipped reads hand an
    // expansion to the full genotyper. Dropping the exemption was measured on HG002 chr22 (2026-12-18): 378 calls
    // changed, 16 closer to truth and 361 farther (net -307 exact), with no change on known pathogenic cases.
    if (hasEnoughInRepeatReadsForFullGenotyping(readPairs, locusMotif)) {
        const int64_t regionExtensionLength = params.heuristics().regionExtensionLength();
        const int64_t contigSize = reference.contigInfo().getContigSize(locusReferenceRegion.contigIndex());
        const GenomicRegion locusWithFlanks(
            locusReferenceRegion.contigIndex(),
            std::max<int64_t>(0, locusReferenceRegion.start() - regionExtensionLength),
            std::min<int64_t>(contigSize, locusReferenceRegion.end() + regionExtensionLength));
        if (!hasReadLengthStretchOfInRepeatSequence(reference.getSequence(locusWithFlanks), locusMotif, typicalReadLength)) {
            return false;
        }
    }

    // Combine spanning and soft-clipped read votes by repeat unit (bp / motif size, rounded down, matching
    // countReadsByRepeatSizeInUnits), so the bp sizes from k motifs up to, but not including, k + 1 motifs all count
    // toward k units. A partial-motif deletion that takes a read's size below a whole number of motifs moves it down a
    // unit: a 44 bp read of a 45 bp (15 CAG) allele counts toward 14 units. Require at least one exact bp-length bin within a unit to have >= 2 votes
    // so two unrelated 1-read partial-unit indels do not merge into a spurious 2-read allele.
    std::map<int, int> allele_unit_votes;
    std::map<int, int> max_bp_votes_per_unit;
    for (const auto& bpAndCount : allele_size_spanning_read_votes) {
        const int bp = bpAndCount.first;
        const int units = bp / locusMotifSize;
        int votes = bpAndCount.second;
        const auto scIt = allele_size_soft_clipped_read_votes.find(bp);
        if (scIt != allele_size_soft_clipped_read_votes.end()) {
            votes += scIt->second;
        }
        allele_unit_votes[units] += votes;
        max_bp_votes_per_unit[units] = std::max(max_bp_votes_per_unit[units], votes);
    }

    // keep alleles with at least 2 votes in a single bp-length bin
    std::vector<std::pair<int, int>> allele_unit_votes_list;
    for (const auto& unitAndCount : allele_unit_votes) {
        if (max_bp_votes_per_unit[unitAndCount.first] >= 2) {
            allele_unit_votes_list.emplace_back(unitAndCount.first, unitAndCount.second);
        }
    }

    if (allele_unit_votes_list.empty()) {
        return false;
    }

    // Sort alleles first by vote count (descending), then by allele size in units (ascending)
    std::sort(allele_unit_votes_list.begin(), allele_unit_votes_list.end(),
        [](const std::pair<int, int>& a, const std::pair<int, int>& b) {
            return (a.second > b.second) || (a.second == b.second && a.first < b.first);
        });


    const AlleleCount alleleCount = determineExpectedAlleleCount(locusDescription.chromType(), params.sample().sex());
    const int maxAlleles = alleleCount == AlleleCount::kOne ? 1 : 2;
    // The top 2 are taken before the stutter collapse below, so a 3rd allele is dropped when a stutter peak ranks 2nd.
    // Removing stutter shadows from the whole list first, which promotes that allele, was measured on HG002 chr22
    // (2026-12-18): 20 calls changed, 4 closer to truth and 16 farther (net -11 exact).
    std::vector<std::pair<int, int>> top_genotypes;
    size_t top_genotypes_count = std::min<size_t>(maxAlleles, allele_unit_votes_list.size());
    if (top_genotypes_count > 0) {
        top_genotypes.assign(allele_unit_votes_list.begin(), allele_unit_votes_list.begin() + top_genotypes_count);
    }

    // STR stutter correction: PCR/sequencing slippage produces reads 1-2 repeat units off a homozygous
    // allele, which the naive top-2-by-votes can mis-call as a spurious heterozygous second allele. When
    // the second (minor-vote) allele is +/-1 or +/-2 units from the major and carries few votes, collapse
    // to a homozygous-major genotype. The vote-ratio thresholds below are motif- and gap-specific: they
    // were tuned against the HG002 truth set so that each motif size's collapses stay at least ~2.5:1
    // correct. Thresholds tighten with motif size because longer motifs host more genuine close
    // heterozygotes. Motifs >6bp are left untouched (stutter is negligible and real close hets dominate).
    // Runs after the fast path commits its allele selection, so the fast/full split and speed are unchanged.
    if (maxAlleles == 2 && top_genotypes.size() == 2 && locusMotifSize >= 1 && locusMotifSize <= 6) {
        const int cMajor = top_genotypes[0].second;
        const int cMinor = top_genotypes[1].second;
        const int gapUnits = std::abs(top_genotypes[0].first - top_genotypes[1].first);
        double stutterVoteRatioThreshold = 0.0;
        if (gapUnits == 1) {
            switch (locusMotifSize) {
                case 1: case 2: stutterVoteRatioThreshold = 0.30; break;
                case 3:         stutterVoteRatioThreshold = 0.28; break;
                case 4: case 5: stutterVoteRatioThreshold = 0.25; break;
                case 6:         stutterVoteRatioThreshold = 0.21; break;
            }
        } else if (gapUnits == 2) {
            switch (locusMotifSize) {
                case 1: case 2: stutterVoteRatioThreshold = 0.25; break;
                case 3:         stutterVoteRatioThreshold = 0.21; break;
                case 4:         stutterVoteRatioThreshold = 0.19; break;
                case 5:         stutterVoteRatioThreshold = 0.18; break;
                case 6:         stutterVoteRatioThreshold = 0.12; break;
            }
        }
        if (stutterVoteRatioThreshold > 0.0 && cMinor < stutterVoteRatioThreshold * cMajor) {
            top_genotypes.resize(1); // collapse stutter -> homozygous major allele
        }
    }

    std::vector<int> num_repeats;
    for (const auto& g : top_genotypes) {
        num_repeats.push_back(g.first);
    }
    if (num_repeats.size() > 1) {
   		//sort alleles by size (ascending)
		std::sort(num_repeats.begin(), num_repeats.end());
   	} else if (num_repeats.size() == 1 && alleleCount == AlleleCount::kTwo) {
		num_repeats.push_back(num_repeats.front()); // make it a diploid homozygous genotype
	}

    GenotypeFilter genotypeFilter = GenotypeFilter();
    if (hasInsufficientBreakpointCoverage(
            locusStats.alleleCount(), locusSpec.genotyperParameters().minBreakpointSpanningReads,
            numReadsSpanningLeftBreakpoint, numReadsSpanningRightBreakpoint)) {
        genotypeFilter = genotypeFilter | GenotypeFilter::kLowDepth;
    }

	const CountTable countsOfSpanningReads = countReadsByRepeatSizeInUnits(allele_size_spanning_read_votes, locusMotifSize);
	// one-flank-anchored reads; see read loop above
	const CountTable countsOfFlankingReads = countReadsByRepeatSizeInUnits(allele_size_flanking_read_votes, locusMotifSize);
	CountTable countsOfInrepeatReads;

	boost::optional<RepeatGenotype> repeatGenotype;
	if (!num_repeats.empty()) {
		repeatGenotype = RepeatGenotype(locusMotifSize, num_repeats);
	}

	// Derive a per-allele genotype confidence interval from the spread of high-quality reads. Both
	// allele_size_spanning_read_votes and soft_clipped_read_repeat_sequence_sizes are populated only
	// from reads that passed the fast-path quality filter in the read loop above (mapped, primary,
	// mapQ-screened), so the CI is built exclusively from high-quality reads. Each supported spanning
	// size (>=1 read) is assigned to its nearest called allele and widens that allele's CI to span
	// [min, max] of its cluster; a soft-clipped read longer than the long allele (a lower bound on a
	// possible expansion) extends the long allele's upper bound.
	if (repeatGenotype) {
		const int shortAlleleUnits = repeatGenotype->shortAlleleSizeInUnits();
		const int longAlleleUnits = repeatGenotype->longAlleleSizeInUnits();
		int shortLo = shortAlleleUnits, shortHi = shortAlleleUnits;
		int longLo = longAlleleUnits, longHi = longAlleleUnits;
		for (const auto& alleleVote : allele_size_spanning_read_votes) {
			if (alleleVote.second <= 0) {
				continue;
			}
			const int units = alleleVote.first / locusMotifSize;
			if (std::abs(units - shortAlleleUnits) <= std::abs(units - longAlleleUnits)) {
				shortLo = std::min(shortLo, units);
				shortHi = std::max(shortHi, units);
			} else {
				longLo = std::min(longLo, units);
				longHi = std::max(longHi, units);
			}
		}
		// Homozygous call: both alleles share the single supported cluster.
		if (shortAlleleUnits == longAlleleUnits) {
			longLo = shortLo;
			longHi = shortHi;
		}
		// Soft-clipped reads longer than the long allele extend its upper bound (possible under-call).
		for (const int softClipSizeBp : soft_clipped_read_repeat_sequence_sizes) {
			longHi = std::max(longHi, softClipSizeBp / locusMotifSize);
		}
		repeatGenotype->setShortAlleleSizeInUnitsCi(shortLo, shortHi);
		repeatGenotype->setLongAlleleSizeInUnitsCi(longLo, longHi);
	}

    // Apply --skip-hom-ref before building findings, so skipped loci don't pay the allocation. Past the
    // low-depth branch above, fast genotyping always produces a called genotype, so --skip-missing-genotypes
    // does not apply here.
    if (params.skipHomRef() && repeatGenotype) {
        const int referenceSizeInUnits = locusReferenceRegion.length() / locusMotifSize;
        if (isRepeatGenotypeHomRef(*repeatGenotype, referenceSizeInUnits)) {
            return true;  // genotyped hom-ref: emit no record
        }
    }

	// Per-allele quality metrics from the high-quality spanning reads (the same mapQ-filtered reads as
	// the CI above). Computed in fast mode: depth (DP), high-quality-unambiguous read count, strand-bias
	// phred, mean inserted/deleted bases within the repeat, and CI-width / allele-size. NOT computed here
	// (left at 0): qd (needs per-base qualities or a graph-alignment score) and the flank-normalized
	// depths (need a flank-window depth tally). These approximate the full genotyper, which derives them
	// from graph realignment, so they will not match it exactly.
	RepeatAlleleQualityMetrics qualityMetrics;
	CountTable countsOfHighQualityUnambiguousReads;
	if (repeatGenotype && params.enableAlleleQualityMetrics()) {
		const int shortAlleleUnits = repeatGenotype->shortAlleleSizeInUnits();
		const int longAlleleUnits = repeatGenotype->longAlleleSizeInUnits();
		const bool isHet = repeatGenotype->numAlleles() == 2 && shortAlleleUnits != longAlleleUnits;
		// clusterTarget: -1 = all reads (hom/hemi single allele), 0 = reads nearer the short allele,
		// 1 = reads nearer the long allele. Each spanning read is assigned to its nearest called allele,
		// matching the CI clustering above.
		auto buildAlleleMetrics = [&](int alleleNumber, int alleleUnits, const NumericInterval& ci,
			int clusterTarget) {
			AlleleMetrics allele;
			allele.alleleNumber = alleleNumber;
			allele.alleleSize = alleleUnits;
			int depth = 0;
			long matchedRepeatBases = 0;
			long purityMatchedBases = 0;  // ReadRepeatPurity numerator (repeat-region read bases matching the motif)
			long purityTotalBases = 0;    // ReadRepeatPurity denominator (repeat-region read bases)
			int forwardReads = 0;
			int reverseReads = 0;
			long insertedBases = 0;
			long deletedBases = 0;
			for (const auto& sizeAndVotes : allele_size_spanning_read_votes) {
				if (clusterTarget != -1) {
					const int units = sizeAndVotes.first / locusMotifSize;
					const bool nearerShort =
						std::abs(units - shortAlleleUnits) <= std::abs(units - longAlleleUnits);
					if ((nearerShort ? 0 : 1) != clusterTarget) {
						continue;
					}
				}
				depth += sizeAndVotes.second;
				// Each spanning read traversed a repeat tract of sizeAndVotes.first bp, so that is its matched-
				// base count within the repeat (the fast-path analogue of the full genotyper's STR-node matches).
				matchedRepeatBases += static_cast<long>(sizeAndVotes.first) * sizeAndVotes.second;
				const auto statsIt = allele_size_spanning_read_stats.find(sizeAndVotes.first);
				if (statsIt != allele_size_spanning_read_stats.end()) {
					forwardReads += statsIt->second.forwardReads;
					reverseReads += statsIt->second.reverseReads;
					insertedBases += statsIt->second.insertedBases;
					deletedBases += statsIt->second.deletedBases;
					purityMatchedBases += statsIt->second.matchedRepeatReadBases;
					purityTotalBases += statsIt->second.totalRepeatReadBases;
				}
			}
			// DP is a base-level coverage estimate (matched repeat bases / allele length in bp), matching
			// the full genotyper's allele depth so the field carries the same units in both modes. For reads
			// that exactly span the called allele this equals the spanning-read count; it diverges when reads
			// observe a different size than the called allele.
			const long alleleLengthBp = static_cast<long>(alleleUnits) * locusMotifSize;
			allele.depth = alleleLengthBp > 0 ? static_cast<double>(matchedRepeatBases) / alleleLengthBp : 0.0;
			// Spanning reads are mapQ-filtered (high quality) and each pins exactly one size (unambiguous),
			// so the COUNT of them is this allele's high-quality-unambiguous read count.
			allele.highQualityUnambiguousReads = depth;
			allele.strandBiasBinomialPhred = reviewer::computeStrandBiasBinomialPhred(forwardReads, reverseReads);
			if (depth > 0) {
				allele.meanInsertedBasesWithinRepeats = static_cast<double>(insertedBases) / depth;
				allele.meanDeletedBasesWithinRepeats = static_cast<double>(deletedBases) / depth;
				countsOfHighQualityUnambiguousReads.setCountOf(alleleUnits, depth);
			}
			// Denominator is AlleleSize+1 (Laplace pseudo-count): always defined even at
			// alleleUnits==0, and matches the calibrator's ci_over_eh = ci_width/(eh+1).
			allele.confidenceIntervalDividedByAlleleSize =
				static_cast<double>(ci.end() - ci.start()) / (alleleUnits + 1);
			// ReadRepeatPurity from this allele's spanning reads; -1 when no repeat-region read bases.
			allele.readRepeatPurity = (purityTotalBases > 0)
				? static_cast<double>(purityMatchedBases) / purityTotalBases
				: -1.0;
				qualityMetrics.alleles.push_back(allele);
		};
		if (isHet) {
			buildAlleleMetrics(1, shortAlleleUnits, repeatGenotype->shortAlleleSizeInUnitsCi(), 0);
			buildAlleleMetrics(2, longAlleleUnits, repeatGenotype->longAlleleSizeInUnitsCi(), 1);
		} else {
			buildAlleleMetrics(1, shortAlleleUnits, repeatGenotype->shortAlleleSizeInUnitsCi(), -1);
		}
		qualityMetrics.variantId = variantId;
		qualityMetrics.hasMetrics = !qualityMetrics.alleles.empty();
	}

	auto repeatFindingsPtr = std::make_unique<RepeatFindings>(
		countsOfSpanningReads, countsOfFlankingReads, countsOfInrepeatReads,
		locusStats.alleleCount(), repeatGenotype, genotypeFilter);

	// Stop the genotyping clock at the same point it stopped before consensus output existed, and keep
	// the consensus build below outside it: that build is output annotation, not genotyping, and is on
	// by default, so timing it would silently redefine the field.
	// Two caveats on GenotypingTimeMillis, both small but worth stating rather than implying otherwise:
	//   - processRead's tract-edge branches and its tract export are NOT gated on consensus output, so
	//     they run for every read in every configuration and sit inside this interval. The field is
	//     therefore slightly higher than in releases predating this feature, with or without
	//     --dont-output-consensus-sequences. Gating them would mean threading the flag through
	//     processRead to save a handful of integer comparisons per CIGAR operation.
	//   - the one flag-gated part inside the interval is the per-read push_back into
	//     spanning_read_tracts, so the number does also shift a little with the flag.
	annotateFastPathFindings(*repeatFindingsPtr);
	if (qualityMetrics.hasMetrics) {
		repeatFindingsPtr->setAlleleQualityMetrics(qualityMetrics);
		repeatFindingsPtr->setCountsOfHighQualityUnambiguousReads(countsOfHighQualityUnambiguousReads);
	}

	// Per-allele consensus sequences: a column-wise majority vote over the spanning reads that voted for
	// this allele. Reuses the full genotyper's PositionVotes / AlleleConsensus so both paths emit
	// identically formatted strings ('N' for uncovered positions, the same read-support digit string).
	// The CONTENT will not match the full path, which votes with graph-aligned anchor fragments (flanking
	// reads included) rather than exactly-spanning reads only -- the same approximation already noted for
	// the allele quality metrics above.
	std::vector<std::string> consensusSequences;
	std::vector<std::string> consensusReadSupport;
	std::vector<PartsOfAlleleMissingFromConsensus> partsMissingFromConsensus;
	if (buildConsensus && repeatGenotype && repeatGenotype->longAlleleSizeInUnits() > 0) {
		// The full genotyper hardcodes this same weight for every base, so with a constant weight both
		// paths reduce to an unweighted majority vote.
		constexpr double kConsensusQualityWeight = 0.99;
		auto buildConsensusFromTractList = [&](int alleleUnits, int tractLength,
			const std::vector<const FastPathSpanningTract*>& tracts) {
			reviewer::AlleleConsensus consensus;
			// The number of bases these reads actually carry between the locus edges. Equals
			// alleleUnits * locusMotifSize on a clean locus, but differs when the locus length is not a
			// whole number of motifs or the aligner put an indel at an edge. With no supporting tract,
			// fall back to the called allele length so the all-'N' string still has a meaningful size.
			consensus.repeatLength = (!tracts.empty()) ? tractLength : alleleUnits * locusMotifSize;
			consensus.positions.resize(consensus.repeatLength);
			consensus.anchorReadCount = static_cast<int>(tracts.size());
			// The units these reads count but leave out of their tracts, at the left and right edges, as most
			// of them show (ties go to the smaller numbers, for a deterministic choice)
			std::map<std::pair<int, int>, int> readsPerUnitsLeftAndRightOfTract;
			for (const FastPathSpanningTract* tract : tracts) {
				for (int position = 0; position < tract->length; ++position) {
					if (!consensus.positions[position]) {
						consensus.positions[position] = reviewer::PositionVotes();
					}
					consensus.positions[position]->addVote(tract->bases[position], kConsensusQualityWeight);
				}
				readsPerUnitsLeftAndRightOfTract[{ tract->unitsLeftOfTract, tract->unitsRightOfTract }]++;
			}
			PartsOfAlleleMissingFromConsensus partsMissing;
			int mostReads = 0;
			for (const auto& unitsAndReads : readsPerUnitsLeftAndRightOfTract) {
				if (unitsAndReads.second > mostReads) {
					mostReads = unitsAndReads.second;
					partsMissing.unitsMissingAtTheLeftEdge = unitsAndReads.first.first;
					partsMissing.unitsMissingAtTheRightEdge = unitsAndReads.first.second;
				}
			}
			// Of those units, the ones that continue the repeat's period, as most of the reads that have them show
			// (ties again go to the smaller numbers)
			std::map<std::pair<int, int>, int> readsPerUnitsThatContinueThePeriod;
			for (const FastPathSpanningTract* tract : tracts) {
				if (tract->unitsLeftOfTract == partsMissing.unitsMissingAtTheLeftEdge
					&& tract->unitsRightOfTract == partsMissing.unitsMissingAtTheRightEdge) {
					readsPerUnitsThatContinueThePeriod[{ tract->unitsLeftOfTractThatContinueThePeriod,
														 tract->unitsRightOfTractThatContinueThePeriod }]++;
				}
			}
			mostReads = 0;
			for (const auto& unitsAndReads : readsPerUnitsThatContinueThePeriod) {
				if (unitsAndReads.second > mostReads) {
					mostReads = unitsAndReads.second;
					partsMissing.unitsMissingAtTheLeftEdgeThatContinueThePeriod = unitsAndReads.first.first;
					partsMissing.unitsMissingAtTheRightEdgeThatContinueThePeriod = unitsAndReads.first.second;
				}
			}
			consensusSequences.push_back(consensus.toString());
			consensusReadSupport.push_back(consensus.toReadSupportString());
			partsMissingFromConsensus.push_back(std::move(partsMissing));
		};
		auto collectBestTractsForAllele = [&](int alleleUnits, int& bestTractLength) {
			// This allele's reads are exactly those that voted for its unit count. Among them only
			// equal-length tracts can be stacked column-wise, so take the best-supported tract length;
			// std::map iterates in ascending key order and the comparison is strict, so ties resolve to
			// the shortest tract and the choice is deterministic.
			std::map<int, int> readsPerTractLength;
			for (const auto& tract : spanning_read_tracts) {
				if (tract.alleleUnits == alleleUnits) {
					readsPerTractLength[tract.length]++;
				}
			}
			bestTractLength = 0;
			int bestTractReads = 0;
			for (const auto& lengthAndCount : readsPerTractLength) {
				if (lengthAndCount.second > bestTractReads) {
					bestTractReads = lengthAndCount.second;
					bestTractLength = lengthAndCount.first;
				}
			}
			std::vector<const FastPathSpanningTract*> bestTracts;
			if (bestTractReads > 0) {
				bestTracts.reserve(bestTractReads);
				for (const auto& tract : spanning_read_tracts) {
					if (tract.alleleUnits == alleleUnits && tract.length == bestTractLength) {
						bestTracts.push_back(&tract);
					}
				}
			}
			return bestTracts;
		};
		auto buildAlleleConsensus = [&](int alleleUnits) {
			int bestTractLength = 0;
			const auto bestTracts = collectBestTractsForAllele(alleleUnits, bestTractLength);
			buildConsensusFromTractList(alleleUnits, bestTractLength, bestTracts);
		};
		const int shortAlleleUnits = repeatGenotype->shortAlleleSizeInUnits();
		const int longAlleleUnits = repeatGenotype->longAlleleSizeInUnits();
		if (repeatGenotype->numAlleles() == 2 && shortAlleleUnits == longAlleleUnits) {
			// Diploid homozygous size call: split into two allele consensuses when high-quality, both-strand,
			// high-MAPQ spanning reads cleanly resolve two sequence-heterozygous haplotypes of the same length.
			int bestTractLength = 0;
			const auto bestTracts = collectBestTractsForAllele(shortAlleleUnits, bestTractLength);
			std::vector<const FastPathSpanningTract*> c0Tracts;
			std::vector<const FastPathSpanningTract*> c1Tracts;
			if (trySplitHomozygousFastPathTracts(bestTracts, bestTractLength, c0Tracts, c1Tracts)) {
				// The two clusters differ at every het column, so their consensuses always differ
				buildConsensusFromTractList(shortAlleleUnits, bestTractLength, c0Tracts);
				buildConsensusFromTractList(longAlleleUnits, bestTractLength, c1Tracts);
				// Order deterministically by consensus sequence so output does not depend on cluster read-count jitter
				if (consensusSequences[1] < consensusSequences[0]) {
					std::swap(consensusSequences[0], consensusSequences[1]);
					std::swap(consensusReadSupport[0], consensusReadSupport[1]);
					std::swap(partsMissingFromConsensus[0], partsMissingFromConsensus[1]);
				}
			} else {
				buildConsensusFromTractList(shortAlleleUnits, bestTractLength, bestTracts);
				consensusSequences.push_back(consensusSequences.front());
				consensusReadSupport.push_back(consensusReadSupport.front());
				partsMissingFromConsensus.push_back(partsMissingFromConsensus.front());
			}
		} else {
			buildAlleleConsensus(shortAlleleUnits);
			if (repeatGenotype->numAlleles() == 2) {
				buildAlleleConsensus(longAlleleUnits);
			}
		}
	}

	if (!consensusSequences.empty()) {
		repeatFindingsPtr->setConsensusSequences(consensusSequences);
		repeatFindingsPtr->setConsensusReadSupport(consensusReadSupport);
		repeatFindingsPtr->setPartsOfAllelesMissingFromConsensus(std::move(partsMissingFromConsensus));
	}
	locusFindings.findingsForEachVariant.emplace(variantId, std::move(repeatFindingsPtr));

	// Conditional plotting: the fast path has now produced the genotype + metrics, so evaluate the
	// catalog plot conditions against these findings. If any fires, this locus needs a REViewer image,
	// which the fast path can't render (no graph realignment) -- decline so the full genotyper re-runs
	// and plots it. (Respects --disable-all-plots; the --plot-all case was handled at function entry.)
	// As above, skip under --genotyping-approach only-quick: declining would only drop the locus
	// to a skipped record instead of running full genotyping, so keep the fast genotype.
	if (!params.disableAllPlots() && !onlyQuick
		&& reviewer::shouldPlotReadVisualization(locusSpec, locusFindings)) {
		return false;
	}

    // Called only after the last `return false` above. A locus this fast path declines is re-genotyped by the
    // full genotyper, which adds its own motif composition (HtsLowMemStreamingSampleAnalysis.cpp), so computing
    // it any earlier would be wasted work for that locus.
    writeRecords();

    return true;
}

void addMotifComposition(
    const ProgramParameters& params, Reference& reference, const LocusSpecification& locusSpec,
    LocusFindings& locusFindings, const std::vector<std::shared_ptr<FullReadPair>>& readPairs, int typicalReadLength,
    const std::vector<std::shared_ptr<FullReadPair>>& offtargetReadPairs)
{
    if (params.motifCompositionMode() == MotifCompositionMode::kOff)
    {
        return;
    }
    // loci-with-known-motifs: gated on the catalog's KnownMotifs list as written, so a list whose every entry
    // validateKnownMotifs later skips still qualifies the locus.
    if (params.motifCompositionMode() == MotifCompositionMode::kLociWithKnownMotifs && locusSpec.knownMotifs().empty())
    {
        return;
    }
    // Loci with a single repeat only; small variants elsewhere in the locus do not matter.
    const VariantSpecification* repeatVariantSpec = nullptr;
    for (const VariantSpecification& spec : locusSpec.variantSpecs())
    {
        if (spec.classification().type == VariantType::kRepeat)
        {
            if (repeatVariantSpec != nullptr)
            {
                return;
            }
            repeatVariantSpec = &spec;
        }
    }
    if (repeatVariantSpec == nullptr)
    {
        return;
    }
    const VariantSpecification& variantSpec = *repeatVariantSpec;
    const string& motif = locusSpec.regionGraph().nodeSeq(variantSpec.nodes().front());
    if (!isEligibleForMotifComposition(static_cast<int>(motif.size()), typicalReadLength))
    {
        return;
    }
    const auto findingsIt = locusFindings.findingsForEachVariant.find(variantSpec.id());
    RepeatFindings* repeatFindings = findingsIt == locusFindings.findingsForEachVariant.end()
        ? nullptr
        : dynamic_cast<RepeatFindings*>(findingsIt->second.get());
    if (repeatFindings == nullptr)
    {
        return;
    }

    const bool onlyLociWithNonRefMotifs
        = params.motifCompositionMode() == MotifCompositionMode::kLociWithNonRefMotifs;
    if (readPairs.empty() && offtargetReadPairs.empty())
    {
        if (!onlyLociWithNonRefMotifs)
        {
            repeatFindings->setMotifComposition(MotifComposition());
        }
        return;
    }

    MotifCompositionLocus locus;
    locus.contigIndex = variantSpec.referenceLocus().contigIndex();
    locus.locusStart = variantSpec.referenceLocus().start();
    locus.locusEnd = variantSpec.referenceLocus().end();
    locus.catalogMotif = motif;
    locus.referenceRepeatSequence = reference.getSequence(variantSpec.referenceLocus());
    locus.knownMotifs
        = validateKnownMotifs(locusSpec.knownMotifs(), static_cast<int>(motif.size()), locusSpec.locusId());
    const int kFlankLength = 30;
    const int64_t contigSize = reference.contigInfo().getContigSize(locus.contigIndex);
    locus.leftFlankSequence = reference.getSequence(GenomicRegion(
        locus.contigIndex, std::max<int64_t>(0, locus.locusStart - kFlankLength),
        locus.locusStart));
    locus.rightFlankSequence = reference.getSequence(GenomicRegion(
        locus.contigIndex, locus.locusEnd,
        std::min<int64_t>(contigSize, locus.locusEnd + kFlankLength)));
    locus.meanFragmentLength = locusFindings.stats.meanFragLength();

    auto toPointers = [](const std::vector<std::shared_ptr<FullReadPair>>& pairs)
    {
        std::vector<const FullReadPair*> pointers;
        pointers.reserve(pairs.size());
        for (const auto& pair : pairs)
        {
            pointers.push_back(pair.get());
        }
        return pointers;
    };

    // The consensus sequences are set by now (unless --dont-output-consensus-sequences), on every genotyping path
    const bool estimatesLongestPureSegments
        = repeatFindings->optionalGenotype() && !repeatFindings->consensusSequences().empty();
    // The reads' pure runs are used only by the full-genotyper LPS estimate
    const bool collectReadRunEvidence = estimatesLongestPureSegments && !repeatFindings->quickGenotype();
    boost::optional<MotifComposition> motifComposition = computeMotifComposition(
        locus, params.heuristics().regionExtensionLength(), toPointers(readPairs), repeatFindings->optionalGenotype(),
        onlyLociWithNonRefMotifs, toPointers(offtargetReadPairs), collectReadRunEvidence);
    if (motifComposition)
    {
        if (estimatesLongestPureSegments)
        {
            repeatFindings->setLongestPureSegments(estimateLongestPureSegments(
                repeatFindings->consensusSequences(), repeatFindings->consensusReadSupport(),
                repeatFindings->partsOfAllelesMissingFromConsensus(), *motifComposition,
                *repeatFindings->optionalGenotype(), locusFindings.stats.meanReadLength(),
                repeatFindings->quickGenotype()));
        }
        // Free the reads' pure runs before the composition is kept with the locus's findings
        for (MotifCompositionCounts* counts :
             { &motifComposition->locus, &motifComposition->allele1, &motifComposition->allele2 })
        {
            counts->readRunEvidence.clear();
        }
        repeatFindings->setMotifComposition(std::move(*motifComposition));
    }
}

bool writeZeroCoverageRecord(
    const ProgramParameters& params, Reference& reference, const LocusDescription& locusDescription,
    int typicalReadLength, IterativeJsonWriter& jsonWriter, IterativeVcfWriter& vcfWriter)
{
    // A zero-coverage locus has all-missing genotypes, so --skip-missing-genotypes excludes it entirely
    // (no record, and no graph build).
    if (params.skipMissingGenotypes())
    {
        return false;
    }
    try
    {
        // extendFlanks=false builds the graph from the locus structure alone, skipping the
        // (~regionExtensionLength) reference flank reads. The repeat unit comes from the structure regex,
        // so RepeatUnit and all other catalog-derived fields still match seeking's output exactly. It is used
        // only for single-region (single-repeat) loci, as in processLocusFast. Multi-region loci
        // (interruptions or multiple repeats) use the flank-extending decode (a small reference read), the
        // same decode seeking uses.
        const bool extendFlanks = locusDescription.numReferenceRegions() != 1;
        LocusSpecification locusSpec
            = decodeLocusSpecification(locusDescription, reference, params.heuristics(), extendFlanks);

        const AlleleCount alleleCount
            = determineExpectedAlleleCount(locusDescription.chromType(), params.sample().sex());
        LocusFindings locusFindings(LocusStats(alleleCount, 0, 0, 0));

        // Empty per-variant findings, byte-for-byte equal to what the analyzers return on low depth:
        // empty read counts, no genotype (-> ./.), and the LowDepth genotype filter.
        for (const VariantSpecification& variantSpec : locusSpec.variantSpecs())
        {
            std::unique_ptr<VariantFindings> variantFindingsPtr;
            if (variantSpec.classification().type == VariantType::kRepeat)
            {
                variantFindingsPtr = std::make_unique<RepeatFindings>(
                    CountTable(), CountTable(), CountTable(), alleleCount, boost::none, GenotypeFilter::kLowDepth);
            }
            else
            {
                variantFindingsPtr = std::make_unique<SmallVariantFindings>(
                    0, 0, AlleleCheckSummary(AlleleStatus::kUncertain, 0),
                    AlleleCheckSummary(AlleleStatus::kUncertain, 0), alleleCount, boost::none,
                    GenotypeFilter::kLowDepth);
            }
            locusFindings.findingsForEachVariant.emplace(variantSpec.id(), std::move(variantFindingsPtr));
        }
        addMotifComposition(params, reference, locusSpec, locusFindings, {}, typicalReadLength);

        jsonWriter.addRecord(locusSpec, locusFindings);
        vcfWriter.addRecords(locusSpec, locusFindings);
    }
    catch (const MissingContigError& e)
    {
        // Locus sits on a contig absent from the reference FASTA (e.g. a _fix patch contig present in the
        // read file header but not in the FASTA). This is benign and expected, so warn rather than error.
        spdlog::warn("Skipping zero-coverage locus {}: {}", locusDescription.locusId(), e.what());
        jsonWriter.addSkippedRecord(locusDescription.locusId(), "error");
    }
    catch (const std::exception& e)
    {
        // A malformed locus would previously have been emitted as a bare skipped record (it has no
        // coverage, so it never reached graph construction). Preserve that fallback instead of aborting
        // the whole run.
        spdlog::error("Error emitting zero-coverage record for {}: {}", locusDescription.locusId(), e.what());
        jsonWriter.addSkippedRecord(locusDescription.locusId(), "error");
    }
    return true;
}

}
