//
// Estimates the longest pure segment (LPS) of each motif in each allele of a repeat, from the allele's consensus
// sequence and the repeat's motif composition.
//
// A pure segment of a motif is a run of consecutive repeat units that all equal the motif exactly, so a single-base
// difference (such as a CAA unit inside a CAG stretch) ends the segment. The two inputs complement each other:
//
//   - The consensus sequence shows where interruptions are, but its positions are only reliable within a read length
//     of the flanks, where reads that reach into a flank fix where they sit. Further in, positions come from in-repeat
//     reads, whose placement along the allele is arbitrary, so an interruption there would not line up across reads
//     and would be outvoted.
//   - The motif composition counts carry no positions, but they cover the whole allele, including its middle.
//
// The algorithm is described in docs/05_OutputJsonFiles.md ("Longest pure segments").
//

#pragma once

#include <string>
#include <vector>

#include <boost/optional.hpp>

#include "genotyping/RepeatGenotype.hh"
#include "locus/MotifComposition.hh"

namespace ehunter
{

// A consensus base is trusted only if at least this many reads agree with it. An insertion in the reads ends a pure
// segment only if at least this many reads carry it.
constexpr int kLongestPureSegmentMinReadsSupportingEachConsensusBase = 2;

// A motif that is no allele's main motif is written only if, in an allele whose counts or trusted consensus units
// contain it, its LPS is at least this many repeat units.
constexpr int kLongestPureSegmentMinLpsToOutputOtherMotifs = 3;

// An insertion or deletion within a repeat whose length is not a whole number of repeat units, represented by its
// equivalence interval [leftmostPos, rightmostPos] in consensus coordinates (0 < leftmostPos <= rightmostPos <
// repeatLength), obtained by sliding the indel as far left and right as the repeat sequence allows.
// - For an insertion: deletedLength == 0; valid insertion points are all x in [leftmostPos, rightmostPos].
// - For a deletion: deletedLength > 0; valid deleted spans are [x, x + deletedLength) for
//   x in [leftmostPos, rightmostPos - deletedLength].
// Across all equivalent placements, an indel forces a break in a consensus span [spanStart, spanEnd) iff
// spanStart < leftmostEnd() && rightmostStart() < spanEnd.
struct InterruptingIndel
{
    int leftmostPos = 0;
    int rightmostPos = 0;
    int deletedLength = 0;

    int leftmostEnd() const { return leftmostPos + deletedLength; }
    int rightmostStart() const { return rightmostPos - deletedLength; }

    bool operator==(const InterruptingIndel& other) const
    {
        return leftmostPos == other.leftmostPos && rightmostPos == other.rightmostPos
            && deletedLength == other.deletedLength;
    }

    bool operator<(const InterruptingIndel& other) const
    {
        if (leftmostPos != other.leftmostPos)
        {
            return leftmostPos < other.leftmostPos;
        }
        if (rightmostPos != other.rightmostPos)
        {
            return rightmostPos < other.rightmostPos;
        }
        return deletedLength < other.deletedLength;
    }
};

// The parts of an allele that its consensus sequence leaves out, as known to the genotyper that built the consensus.
struct PartsOfAlleleMissingFromConsensus
{
    // Full genotyper: REViewer caps an allele's path at the locus's mean fragment length, used as a number of repeat
    // units, so the consensus of a longer allele leaves out this many units. They are taken to sit in the middle of the
    // allele, between the parts that the reads anchored in the two flanks show.
    int unitsLeftOutOfTheMiddle = 0;
    // Optimized-streaming fast path: whole-motif insertions that the aligner placed just outside the locus are counted in
    // a read's allele size but are not part of its repeat tract, so the consensus is short of this many units at its
    // left or right edge.
    int unitsMissingAtTheLeftEdge = 0;
    int unitsMissingAtTheRightEdge = 0;
    // Of those, the units next to the consensus that the reads show continuing the repeat's period exactly, so that a
    // pure run at that edge of the consensus continues into them. Only these extend the LPS; all the missing units
    // can extend the highest LPS.
    int unitsMissingAtTheLeftEdgeThatContinueThePeriod = 0;
    int unitsMissingAtTheRightEdgeThatContinueThePeriod = 0;
    // Full genotyper: interior insertions and deletions whose length is not a whole number of repeat units and that are
    // supported by most anchor reads covering them. The consensus has no place for inserted bases and fills deleted
    // bases from non-deleted reads, so these indels are tracked apart as equivalence intervals.
    std::vector<InterruptingIndel> interruptingIndels;

    bool operator==(const PartsOfAlleleMissingFromConsensus& other) const
    {
        return unitsLeftOutOfTheMiddle == other.unitsLeftOutOfTheMiddle
            && unitsMissingAtTheLeftEdge == other.unitsMissingAtTheLeftEdge
            && unitsMissingAtTheRightEdge == other.unitsMissingAtTheRightEdge
            && unitsMissingAtTheLeftEdgeThatContinueThePeriod == other.unitsMissingAtTheLeftEdgeThatContinueThePeriod
            && unitsMissingAtTheRightEdgeThatContinueThePeriod == other.unitsMissingAtTheRightEdgeThatContinueThePeriod
            && interruptingIndels == other.interruptingIndels;
    }
};

// One motif's longest pure segment in one allele, in repeat units.
struct AlleleLongestPureSegment
{
    // Unknown when the allele has units but no trusted base, unless its counts hold a single motif or, at a
    // full-genotyper call, the reads' pure runs give an estimate.
    boost::optional<int> lps;
    // The range of lengths the consensus and the counts allow (not a statistical confidence interval).
    int lowestLps = 0;
    int highestLps = 0;
};

struct MotifLongestPureSegments
{
    std::string motif;
    std::vector<AlleleLongestPureSegment> alleles; // one per allele, in the order of the genotype
};

// Estimates the LPS of the repeat's motifs (those in the locus's motif composition counts, in motif ID order) in each
// allele. Only the motifs worth writing are returned: each allele's main motif (the most common one in its counts, or,
// when it has no counts, the one with the most trusted consensus units), and any other motif an allele's counts or
// trusted units contain whose LPS there is at least kLongestPureSegmentMinLpsToOutputOtherMotifs.
//
// consensusSequences, consensusReadSupport and partsMissingFromConsensus hold one entry per allele of the genotype, in
// its order (read support as digits capped at 9, as written to the JSON). readLength is the locus's mean read length.
// isFastPathCall says the genotype and consensus come from the optimized-streaming fast path, whose consensus is the
// spanning reads' repeat tract and can be longer than the allele. Returns nothing if the per-allele inputs do not have
// one entry per allele or the counts hold no motif.
std::vector<MotifLongestPureSegments> estimateLongestPureSegments(
    const std::vector<std::string>& consensusSequences, const std::vector<std::string>& consensusReadSupport,
    const std::vector<PartsOfAlleleMissingFromConsensus>& partsMissingFromConsensus,
    const MotifComposition& motifComposition, const RepeatGenotype& genotype, int readLength, bool isFastPathCall);

}
