#include "locus/LongestPureSegments.hh"

#include <algorithm>
#include <cstdint>
#include <cstring>

namespace ehunter
{

namespace
{

// Stands in for an untrusted base in a copy of the consensus
constexpr char kUntrustedBase = '.';

// A read needs this many bases of flank to fix where it sits on the allele (as for the spanning reads in
// MotifComposition.cpp), so a consensus base is trusted only within the read length minus this many bases of one end of
// the allele or the other
constexpr int kMinFlankBasesToPositionARead = 10;

// The counts show that a consensus misses part of its allele when they hold a motif, seen at least this many times in at
// least this many reads, that the consensus does not contain in any frame
constexpr int kMinOccurrencesOfAMotifMissingFromConsensus = 10;
constexpr int kMinReadsWithAMotifMissingFromConsensus = 3;

// One whole repeat unit of the consensus in one frame
struct ConsensusUnit
{
    int start = 0; // position of its first base in the consensus
    bool isFullyTrusted = false;
    bool isWhollyUntrusted = false;
    // An interrupting indel forces a break strictly inside this unit across all equivalent placements, so it is not
    // an intact unit of any motif
    bool containsAnInterruptingIndel = false;
};

// Whether a consensus unit is a given motif. kCouldBeTheMotif is for a unit with untrusted bases whose trusted bases
// all agree with the motif.
enum UnitMatch : uint8_t
{
    kNotTheMotif = 0,
    kCouldBeTheMotif = 1,
    kIsTheMotif = 2
};

// Where unseen units, which stand for the parts of an allele its consensus does not show and could each be the motif,
// are added to the consensus's units: some at each edge, and some in the middle, just before the unit at
// middlePosition (the number of units when they go after the last one)
struct LayoutOfUnseenUnits
{
    int atTheLeftEdge = 0;
    int inTheMiddle = 0;
    size_t middlePosition = 0;
    int atTheRightEdge = 0;
};

// The consensus's whole units in one frame, and the layouts of its unseen units: one for the LPS, and those for the upper
// end of its range, which also allow for an allele longer than the called one
struct ConsensusFrame
{
    std::vector<ConsensusUnit> units;
    LayoutOfUnseenUnits layoutForTheLps;
    std::vector<LayoutOfUnseenUnits> layoutsForTheHighestLps;
    // The marked bases of each unit that the units missing at the left (right) edge and continuing the period add in this
    // frame: they repeat the motif-length window at that edge of the consensus, so in this frame each is that window
    // rotated to the frame's phase (empty for a consensus shorter than a unit)
    std::string unitContinuingTheLeftEdge;
    std::string unitContinuingTheRightEdge;
};

struct AlleleResult
{
    std::vector<AlleleLongestPureSegment> segmentByLocusMotif; // in the order of the locus motifs
    std::vector<bool> isSeenByLocusMotif; // in the allele's counts or in one of its trusted consensus units
    int mainLocusMotifIndex = -1; // -1 when the allele shows none of the locus motifs
};

// The inputs that describe one allele
struct AlleleInputs
{
    const std::string& consensus;
    const std::string& readSupport;
    const PartsOfAlleleMissingFromConsensus& partsMissingFromConsensus;
    const MotifCompositionCounts& counts; // the allele's own counts, or the whole locus's
    int alleleSize;
    int confidenceIntervalUpperEnd;
};

int64_t divideRoundingUp(int64_t numerator, int64_t denominator) { return (numerator + denominator - 1) / denominator; }

// Returns the consensus with kUntrustedBase in place of each untrusted base: an N, a base that fewer than
// kLongestPureSegmentMinReadsSupportingEachConsensusBase reads agree with, or a base farther than
// trustedBasesFromEachEnd from both ends
std::string markUntrustedBases(const std::string& consensus, const std::string& readSupport, int trustedBasesFromEachEnd)
{
    std::string bases = consensus;
    const int length = static_cast<int>(consensus.size());
    for (int position = 0; position != length; ++position)
    {
        const bool isFarFromBothEnds
            = trustedBasesFromEachEnd <= position && position < length - trustedBasesFromEachEnd;
        if (consensus[position] == 'N' || readSupport[position] - '0' < kLongestPureSegmentMinReadsSupportingEachConsensusBase
            || isFarFromBothEnds)
        {
            bases[position] = kUntrustedBase;
        }
    }
    return bases;
}

// Cuts the marked consensus into whole units starting at offset (a partial unit at either end is dropped).
// trustedIndels holds interrupting indels whose equivalence intervals sit strictly inside the consensus between trusted
// bases.
std::vector<ConsensusUnit> splitIntoUnits(
    const std::string& markedBases, int offset, int motifSize, const std::vector<InterruptingIndel>& trustedIndels)
{
    std::vector<ConsensusUnit> units;
    const int length = static_cast<int>(markedBases.size());
    if (length >= offset + motifSize)
    {
        units.reserve((length - offset) / motifSize);
    }
    for (int start = offset; start + motifSize <= length; start += motifSize)
    {
        ConsensusUnit unit;
        unit.start = start;
        const int untrustedBases = static_cast<int>(
            std::count(markedBases.begin() + start, markedBases.begin() + start + motifSize, kUntrustedBase));
        unit.isFullyTrusted = untrustedBases == 0;
        unit.isWhollyUntrusted = untrustedBases == motifSize;
        const int end = start + motifSize;
        for (const InterruptingIndel& indel : trustedIndels)
        {
            if (start < indel.leftmostEnd() && indel.rightmostStart() < end)
            {
                unit.containsAnInterruptingIndel = true;
                break;
            }
        }
        units.push_back(unit);
    }
    return units;
}

UnitMatch matchUnit(const std::string& markedBases, const ConsensusUnit& unit, const std::string& motif)
{
    if (unit.containsAnInterruptingIndel)
    {
        return kNotTheMotif;
    }
    const char* bases = markedBases.data() + unit.start;
    if (unit.isFullyTrusted)
    {
        return std::memcmp(bases, motif.data(), motif.size()) == 0 ? kIsTheMotif : kNotTheMotif;
    }
    for (size_t index = 0; index != motif.size(); ++index)
    {
        if (bases[index] != kUntrustedBase && bases[index] != motif[index])
        {
            return kNotTheMotif;
        }
    }
    return kCouldBeTheMotif;
}

// Whether the marked bases of a unit not in the consensus (see ConsensusFrame) are the motif
UnitMatch matchUnitOutsideTheConsensus(const std::string& markedUnitBases, const std::string& motif)
{
    if (markedUnitBases.size() != motif.size())
    {
        return kNotTheMotif;
    }
    ConsensusUnit unit;
    unit.isFullyTrusted = markedUnitBases.find(kUntrustedBase) == std::string::npos;
    return matchUnit(markedUnitBases, unit, motif);
}

// Returns the length of the longest run of units that match the motif at least as well as minMatch without spanning
// any trusted interrupting indel, with the unseen units of the layout at the edges counted as the motif, and those in
// the middle counted as the motif too (or, when middleUnseenUnitsCouldBeTheMotif is false, ending runs)
int computeLongestRun(
    const std::vector<UnitMatch>& matches, const std::vector<ConsensusUnit>& units,
    const std::vector<InterruptingIndel>& trustedIndels, int motifSize, UnitMatch minMatch,
    const LayoutOfUnseenUnits& layout, bool middleUnseenUnitsCouldBeTheMotif = true)
{
    int run = 0;
    int longestRun = 0;
    int leftUnseenInRun = 0;
    int middleUnseenInRun = 0;
    bool hasConsensusUnitInRun = false;
    size_t runFirstUnitIdx = 0;

    auto resetRun = [&]()
    {
        run = 0;
        leftUnseenInRun = 0;
        middleUnseenInRun = 0;
        hasConsensusUnitInRun = false;
        runFirstUnitIdx = 0;
    };

    auto addUnseenUnits = [&](int count, bool isLeftEdge, bool isMiddle)
    {
        if (isMiddle && !middleUnseenUnitsCouldBeTheMotif)
        {
            if (count > 0)
            {
                resetRun();
            }
            return;
        }
        if (count > 0)
        {
            run += count;
            if (isLeftEdge)
            {
                leftUnseenInRun += count;
            }
            else if (isMiddle)
            {
                middleUnseenInRun += count;
            }
            longestRun = std::max(longestRun, run);
        }
    };

    addUnseenUnits(layout.atTheLeftEdge, /*isLeftEdge=*/true, /*isMiddle=*/false);
    for (size_t index = 0; index != matches.size(); ++index)
    {
        if (index == layout.middlePosition)
        {
            addUnseenUnits(layout.inTheMiddle, /*isLeftEdge=*/false, /*isMiddle=*/true);
        }
        if (matches[index] >= minMatch)
        {
            if (!trustedIndels.empty())
            {
                const int unitEnd = units[index].start + motifSize;
                int minAllowedStart = 0;
                for (const InterruptingIndel& indel : trustedIndels)
                {
                    if (indel.rightmostStart() < unitEnd)
                    {
                        minAllowedStart = std::max(minAllowedStart, indel.leftmostEnd());
                    }
                }
                if (minAllowedStart > 0)
                {
                    if (leftUnseenInRun > 0)
                    {
                        run -= leftUnseenInRun;
                        leftUnseenInRun = 0;
                    }
                    if (hasConsensusUnitInRun && units[runFirstUnitIdx].start < minAllowedStart)
                    {
                        while (runFirstUnitIdx < index && units[runFirstUnitIdx].start < minAllowedStart)
                        {
                            ++runFirstUnitIdx;
                        }
                        const bool keepMiddle = middleUnseenInRun > 0 && runFirstUnitIdx <= layout.middlePosition
                            && layout.middlePosition <= index;
                        if (!keepMiddle)
                        {
                            middleUnseenInRun = 0;
                        }
                        hasConsensusUnitInRun = runFirstUnitIdx < index;
                        run = static_cast<int>(index - runFirstUnitIdx) + middleUnseenInRun;
                    }
                }
            }
            if (!hasConsensusUnitInRun)
            {
                hasConsensusUnitInRun = true;
                runFirstUnitIdx = index;
            }
            ++run;
            longestRun = std::max(longestRun, run);
        }
        else
        {
            resetRun();
        }
    }
    if (layout.middlePosition == matches.size())
    {
        addUnseenUnits(layout.inTheMiddle, /*isLeftEdge=*/false, /*isMiddle=*/true);
    }
    addUnseenUnits(layout.atTheRightEdge, /*isLeftEdge=*/false, /*isMiddle=*/false);
    return longestRun;
}

// Returns the positions (indexes between units) where unseen units added to the middle can sit and give different runs:
// the center, and, within the run of units with untrusted bases around it, that run's two ends and each side of a unit
// with some trusted bases (anywhere inside a stretch of wholly untrusted units gives the same runs)
std::vector<size_t> findPositionsForUnseenUnitsInTheMiddle(const std::vector<ConsensusUnit>& units)
{
    const size_t middle = units.size() / 2;
    size_t start = middle;
    size_t end = middle;
    while (start > 0 && !units[start - 1].isFullyTrusted)
    {
        --start;
    }
    while (end < units.size() && !units[end].isFullyTrusted)
    {
        ++end;
    }
    std::vector<size_t> positions = { middle, start, end };
    for (size_t index = start; index != end; ++index)
    {
        if (!units[index].isWhollyUntrusted)
        {
            positions.push_back(index);
            positions.push_back(index + 1);
        }
    }
    std::sort(positions.begin(), positions.end());
    positions.erase(std::unique(positions.begin(), positions.end()), positions.end());
    return positions;
}

// Scores every locus motif in one allele's consensus.
//
// Each motif is scored in every frame (unit start offset), so that a motif whose units sit in a different frame from the
// allele's other motifs is still found: its LPS, and each end of its range, is the largest over the frames. A trusted
// unit counts as the motif only if it equals it. Untrusted units, and the unseen units that stand for the parts of the
// allele the consensus leaves out (see PartsOfAlleleMissingFromConsensus), either end runs (for the lowest LPS) or,
// where their trusted bases agree with the motif, count as the motif (for the highest). When part of the allele is
// unseen (units are missing, or a base in the motif-length window at the center of the consensus is untrusted, decided
// once for all frames), the highest LPS also allows for the allele being as long as the upper end of its confidence
// interval, by adding that many more unseen units to the unseen part. Unseen units in the middle are then tried at each
// position in the untrusted run around the center, since a partly trusted unit there can rule out the motif on one side
// of the midpoint but not the other.
//
// When the motif is the only one in the allele's counts, the untrusted and unseen units are taken to be the motif, so the
// LPS is the longest run with them counted as the motif at the called allele size. When the counts hold a single other
// motif, they are taken to be that motif, so the highest LPS is the lowest. Otherwise the LPS is the lowest LPS.
//
// For a fast-path call, whose consensus can be longer than the allele, each LPS and lowest LPS is capped at the allele's
// size and each highest LPS at the upper end of its confidence interval.
AlleleResult computeAlleleResult(
    const AlleleInputs& inputs, const std::vector<std::string>& motifs, const std::vector<int>& locusMotifIds,
    int motifSize, int readLength, bool isFastPathCall)
{
    const std::string& consensus = inputs.consensus;
    const PartsOfAlleleMissingFromConsensus& partsMissing = inputs.partsMissingFromConsensus;
    const int length = static_cast<int>(consensus.size());
    const std::string markedBases
        = markUntrustedBases(consensus, inputs.readSupport, readLength - kMinFlankBasesToPositionARead);

    // An interrupting indel ends runs only when its equivalence interval sits strictly inside the consensus between
    // trusted bases, as base interruptions in the consensus do
    std::vector<InterruptingIndel> trustedIndels;
    for (const InterruptingIndel& indel : partsMissing.interruptingIndels)
    {
        if (0 < indel.leftmostPos && indel.leftmostPos <= indel.rightmostPos && indel.rightmostPos < length
            && indel.deletedLength >= 0 && indel.leftmostPos + indel.deletedLength <= indel.rightmostPos
            && markedBases[indel.leftmostPos - 1] != kUntrustedBase
            && markedBases[indel.rightmostPos] != kUntrustedBase)
        {
            trustedIndels.push_back(indel);
        }
    }

    // An empty consensus with no unseen units is a 0-unit allele, whose LPS of 0 is known
    const bool hasUnseenUnits = partsMissing.unitsLeftOutOfTheMiddle > 0 || partsMissing.unitsMissingAtTheLeftEdge > 0
        || partsMissing.unitsMissingAtTheRightEdge > 0;
    const bool hasNoTrustedBase = markedBases.find_first_not_of(kUntrustedBase) == std::string::npos
        && (length > 0 || hasUnseenUnits);

    // Whether the allele's middle is unseen is a property of its bases, so it is decided once, from the motif-length
    // window at the center of the consensus, and not from each frame's own center unit
    const int centerStart = std::max(0, (length - motifSize) / 2);
    const bool hasAnUnseenMiddle = partsMissing.unitsLeftOutOfTheMiddle > 0
        || markedBases.find(kUntrustedBase, centerStart) < static_cast<size_t>(centerStart + motifSize);
    // The units by which the allele may be longer than called go to its unseen middle, or else to the edge with missing
    // units (either edge, when both have them). An allele that the consensus shows whole gets none.
    const int unitsTheAlleleMayBeLonger = std::max(0, inputs.confidenceIntervalUpperEnd - inputs.alleleSize);
    const int unseenUnitsInTheMiddleForTheHighestLps
        = partsMissing.unitsLeftOutOfTheMiddle + (hasAnUnseenMiddle ? unitsTheAlleleMayBeLonger : 0);
    std::vector<std::pair<int, int>> extraUnseenUnitsAtTheLeftAndRightEdges;
    if (hasAnUnseenMiddle)
    {
        extraUnseenUnitsAtTheLeftAndRightEdges = { { 0, 0 } };
    }
    else
    {
        if (partsMissing.unitsMissingAtTheLeftEdge > 0)
        {
            extraUnseenUnitsAtTheLeftAndRightEdges.emplace_back(unitsTheAlleleMayBeLonger, 0);
        }
        if (partsMissing.unitsMissingAtTheRightEdge > 0)
        {
            extraUnseenUnitsAtTheLeftAndRightEdges.emplace_back(0, unitsTheAlleleMayBeLonger);
        }
        if (extraUnseenUnitsAtTheLeftAndRightEdges.empty())
        {
            extraUnseenUnitsAtTheLeftAndRightEdges = { { 0, 0 } };
        }
    }

    std::vector<ConsensusFrame> frames(motifSize);
    for (int offset = 0; offset != motifSize; ++offset)
    {
        ConsensusFrame& frame = frames[offset];
        frame.units = splitIntoUnits(markedBases, offset, motifSize, trustedIndels);
        const size_t middle = frame.units.size() / 2;
        // Units missing at an edge extend the LPS only as far as the reads show them continuing the repeat's period
        frame.layoutForTheLps
            = { partsMissing.unitsMissingAtTheLeftEdgeThatContinueThePeriod, partsMissing.unitsLeftOutOfTheMiddle,
                middle, partsMissing.unitsMissingAtTheRightEdgeThatContinueThePeriod };
        if (length >= motifSize)
        {
            // Left of the consensus, the frame's units start offset bases into the window; right of it, they start
            // where the frame's last whole unit ends, (length - offset) % motifSize bases before the consensus end
            frame.unitContinuingTheLeftEdge = markedBases.substr(0, motifSize);
            std::rotate(
                frame.unitContinuingTheLeftEdge.begin(), frame.unitContinuingTheLeftEdge.begin() + offset,
                frame.unitContinuingTheLeftEdge.end());
            frame.unitContinuingTheRightEdge = markedBases.substr(length - motifSize, motifSize);
            std::rotate(
                frame.unitContinuingTheRightEdge.begin(),
                frame.unitContinuingTheRightEdge.begin() + (motifSize - (length - offset) % motifSize) % motifSize,
                frame.unitContinuingTheRightEdge.end());
        }
        const std::vector<size_t> middlePositions = unseenUnitsInTheMiddleForTheHighestLps > 0
            ? findPositionsForUnseenUnitsInTheMiddle(frame.units)
            : std::vector<size_t> { middle };
        for (size_t middlePosition : middlePositions)
        {
            for (const auto& extraUnitsAtTheLeftAndRightEdges : extraUnseenUnitsAtTheLeftAndRightEdges)
            {
                frame.layoutsForTheHighestLps.push_back(
                    { partsMissing.unitsMissingAtTheLeftEdge + extraUnitsAtTheLeftAndRightEdges.first,
                      unseenUnitsInTheMiddleForTheHighestLps, middlePosition,
                      partsMissing.unitsMissingAtTheRightEdge + extraUnitsAtTheLeftAndRightEdges.second });
            }
        }
    }

    const auto& motifsInCounts = inputs.counts.motifs;
    const bool countsHoldOneMotif = motifsInCounts.size() == 1;

    AlleleResult result;
    result.segmentByLocusMotif.reserve(locusMotifIds.size());
    result.isSeenByLocusMotif.reserve(locusMotifIds.size());
    // The main motif is the most common one in the counts, or, without counts, the one with the most trusted units in a
    // frame. A strictly higher score is needed to replace the current one, so ties go to the motif with the lowest ID.
    int mainMotifScore = 0;
    std::vector<UnitMatch> matches;
    for (int motifId : locusMotifIds)
    {
        const std::string& motif = motifs[motifId - 1];
        // Motif composition counts only motifs of the repeat unit's length, so no unit is a motif of another length
        const bool hasTheLengthOfAUnit = motif.size() == static_cast<size_t>(motifSize);
        const bool countsHoldOnlyThisMotif = countsHoldOneMotif && motifsInCounts.begin()->first == motifId;
        // The LPS, lowest LPS and highest LPS, each the largest over the frames
        int lps = 0;
        int lowestLps = 0;
        int highestLps = 0;
        int mostUnitsOfTheMotifInAFrame = 0;
        for (const ConsensusFrame& frame : frames)
        {
            matches.resize(frame.units.size());
            int unitsOfTheMotif = 0;
            for (size_t index = 0; index != frame.units.size(); ++index)
            {
                matches[index] = hasTheLengthOfAUnit ? matchUnit(markedBases, frame.units[index], motif) : kNotTheMotif;
                unitsOfTheMotif += matches[index] == kIsTheMotif;
            }
            mostUnitsOfTheMotifInAFrame = std::max(mostUnitsOfTheMotifInAFrame, unitsOfTheMotif);
            // The units continuing the period at an edge are read bases repeating the consensus's edge unit, so they
            // extend the LPS only where, in this frame, that unit matches the motif at least as well as minMatch
            auto layoutWithTheEdgeUnitsThatMatch = [&](UnitMatch minMatch)
            {
                LayoutOfUnseenUnits layout = frame.layoutForTheLps;
                if (matchUnitOutsideTheConsensus(frame.unitContinuingTheLeftEdge, motif) < minMatch)
                {
                    layout.atTheLeftEdge = 0;
                }
                if (matchUnitOutsideTheConsensus(frame.unitContinuingTheRightEdge, motif) < minMatch)
                {
                    layout.atTheRightEdge = 0;
                }
                return layout;
            };
            LayoutOfUnseenUnits layoutWithoutEdgeUnits = frame.layoutForTheLps;
            layoutWithoutEdgeUnits.atTheLeftEdge = 0;
            layoutWithoutEdgeUnits.atTheRightEdge = 0;
            // Units left out of the middle of a capped consensus end the runs on either side of them
            const int frameLowestLps = computeLongestRun(
                matches, frame.units, trustedIndels, motifSize, kIsTheMotif, layoutWithoutEdgeUnits,
                /*middleUnseenUnitsCouldBeTheMotif=*/false);
            int frameHighestLps = 0;
            for (const LayoutOfUnseenUnits& layout : frame.layoutsForTheHighestLps)
            {
                frameHighestLps = std::max(
                    frameHighestLps,
                    computeLongestRun(matches, frame.units, trustedIndels, motifSize, kCouldBeTheMotif, layout));
            }
            lowestLps = std::max(lowestLps, frameLowestLps);
            if (countsHoldOnlyThisMotif)
            {
                lps = std::max(
                    lps,
                    computeLongestRun(
                        matches, frame.units, trustedIndels, motifSize, kCouldBeTheMotif,
                        layoutWithTheEdgeUnitsThatMatch(kCouldBeTheMotif)));
                highestLps = std::max(highestLps, frameHighestLps);
            }
            else
            {
                // Untrusted and unseen units are not taken to be the motif, but units continuing the period at an
                // edge are, when the edge unit they repeat is trusted and is the motif
                const int frameLps = computeLongestRun(
                    matches, frame.units, trustedIndels, motifSize, kIsTheMotif,
                    layoutWithTheEdgeUnitsThatMatch(kIsTheMotif), /*middleUnseenUnitsCouldBeTheMotif=*/false);
                lps = std::max(lps, frameLps);
                // With a single other motif in the counts, the untrusted units are taken to be that motif
                highestLps = std::max(highestLps, countsHoldOneMotif ? frameLps : frameHighestLps);
            }
        }
        if (isFastPathCall)
        {
            lps = std::min(lps, inputs.alleleSize);
            lowestLps = std::min(lowestLps, inputs.alleleSize);
            highestLps = std::min(highestLps, inputs.confidenceIntervalUpperEnd);
        }

        AlleleLongestPureSegment segment;
        // With no trusted base, the LPS would be the lowest LPS, 0, which would read as "no pure segment"; it is only
        // known when the counts hold a single motif, which fills in every unit (as this motif or another)
        if (!hasNoTrustedBase || countsHoldOneMotif)
        {
            segment.lps = lps;
        }
        segment.lowestLps = lowestLps;
        segment.highestLps = highestLps;
        const auto motifCountsIt = motifsInCounts.find(motifId);
        const bool isInTheCounts = motifCountsIt != motifsInCounts.end();
        const int score = motifsInCounts.empty() ? mostUnitsOfTheMotifInAFrame
                                                 : (isInTheCounts ? motifCountsIt->second.first : 0);
        if (score > mainMotifScore)
        {
            mainMotifScore = score;
            result.mainLocusMotifIndex = static_cast<int>(result.segmentByLocusMotif.size());
        }
        result.segmentByLocusMotif.push_back(segment);
        result.isSeenByLocusMotif.push_back(isInTheCounts || mostUnitsOfTheMotifInAFrame > 0);
    }
    return result;
}

// True if `motifId` appears at least kMinOccurrencesOfAMotifMissingFromConsensus times in at least
// kMinReadsWithAMotifMissingFromConsensus reads in `counts`, yet none of the consensuses the counts cover contains
// `motif` (in any frame).
bool isCountedMotifMissingFromConsensus(
    const MotifCompositionCounts& counts, int motifId, const std::string& motif,
    const std::vector<const std::string*>& consensusesTheCountsCover)
{
    const auto it = counts.motifs.find(motifId);
    if (it == counts.motifs.end())
    {
        return false;
    }
    const int occurrences = it->second.first;
    const int reads = it->second.second;
    if (occurrences < kMinOccurrencesOfAMotifMissingFromConsensus || reads < kMinReadsWithAMotifMissingFromConsensus)
    {
        return false;
    }
    return std::none_of(
        consensusesTheCountsCover.begin(), consensusesTheCountsCover.end(),
        [&motif](const std::string* consensus) { return consensus->find(motif) != std::string::npos; });
}

// True if the counts hold any motif seen at least kMinOccurrencesOfAMotifMissingFromConsensus times in at least
// kMinReadsWithAMotifMissingFromConsensus reads that none of the consensuses the counts cover contains (in any frame):
// a consensus then misses part of its allele. Counts pooled over both alleles of a call are checked against both
// consensuses, since a motif of one allele is not expected in the other's.
bool hasCountedMotifMissingFromConsensus(
    const MotifCompositionCounts& counts, const std::vector<std::string>& motifs,
    const std::vector<const std::string*>& consensusesTheCountsCover)
{
    for (const auto& motifIdAndCounts : counts.motifs)
    {
        const int motifId = motifIdAndCounts.first;
        if (isCountedMotifMissingFromConsensus(counts, motifId, motifs[motifId - 1], consensusesTheCountsCover))
        {
            return true;
        }
    }
    return false;
}

// A motif's occurrences in one group of counts, and the counts of the motif pairs that start with it
struct MotifOccurrences
{
    int64_t occurrencesOfTheMotif = 0;
    int64_t occurrencesOfAllMotifs = 0;
    int64_t pairsOfSameMotif = 0;
    int64_t pairsIntoOtherMotifs = 0;
    int64_t pairsIntoGap = 0;
};

MotifOccurrences countMotifOccurrences(const MotifCompositionCounts& counts, int motifId)
{
    MotifOccurrences occurrences;
    for (const auto& motifIdAndCounts : counts.motifs)
    {
        occurrences.occurrencesOfAllMotifs += motifIdAndCounts.second.first;
        if (motifIdAndCounts.first == motifId)
        {
            occurrences.occurrencesOfTheMotif = motifIdAndCounts.second.first;
        }
    }
    // The pairs are ordered by their first motif's ID, and motif IDs start at 1
    for (auto pairIt = counts.motifPairs.lower_bound({ motifId, 0 });
         pairIt != counts.motifPairs.end() && pairIt->first.first == motifId; ++pairIt)
    {
        const auto& pairAndCounts = *pairIt;
        if (pairAndCounts.first.second == motifId)
        {
            occurrences.pairsOfSameMotif += pairAndCounts.second.first;
        }
        else
        {
            occurrences.pairsIntoOtherMotifs += pairAndCounts.second.first;
        }
    }
    const auto gapIt = counts.pairsIntoGap.find(motifId);
    if (gapIt != counts.pairsIntoGap.end())
    {
        occurrences.pairsIntoGap = gapIt->second;
    }
    return occurrences;
}

void updateRange(AlleleLongestPureSegment& segment, int lowestLps, int highestLps)
{
    segment.lowestLps = lowestLps;
    segment.highestLps = highestLps;
}

// Adjusts the range for an allele whose consensus misses part of it: the consensus then tends to show the motif purer
// than it is, and the allele can be longer than called. The lowest LPS drops to at most 1, and the highest LPS is
// replaced (so it can also go down) by the motif's share f of the counted units times the upper end U of the allele's
// confidence interval, plus 2 (no run is longer than the motif's units), but no less than the LPS (when it is known) and
// no more than U.
void adjustRangeForAnIncompleteConsensus(
    AlleleLongestPureSegment& segment, const MotifOccurrences& occurrences, int confidenceIntervalUpperEnd)
{
    int highestLps = static_cast<int>(std::min<int64_t>(
        divideRoundingUp(occurrences.occurrencesOfTheMotif * confidenceIntervalUpperEnd, occurrences.occurrencesOfAllMotifs)
            + 2,
        confidenceIntervalUpperEnd));
    if (segment.lps)
    {
        highestLps = std::max(*segment.lps, highestLps);
    }
    updateRange(segment, std::min(segment.lowestLps, 1), highestLps);
}

// Widens a full-genotyper range by what the counts allow, since a full-genotyper consensus can miss interruptions and be
// built for a wrongly sized allele even when the counts show no motif it lacks. With T = f x the called size (f being
// the motif's share of the counted units) and r = max(1, T x (1 - c)) runs of the motif, where c is the fraction of the
// counted pairs starting with the motif that continue into another unit of it (1 when there are none), the lowest LPS
// drops to at most T / r (the average run length, rounded down) and the highest LPS rises to at least f x U (rounded up),
// U being the upper end of the allele's confidence interval.
void widenRangeByWhatTheCountsAllow(
    AlleleLongestPureSegment& segment, const MotifOccurrences& occurrences, int alleleSize,
    int confidenceIntervalUpperEnd)
{
    const int64_t occurrencesOfTheMotif = occurrences.occurrencesOfTheMotif;
    const int64_t occurrencesOfAllMotifs = occurrences.occurrencesOfAllMotifs;
    const int64_t pairsOfDifferentMotifs = occurrences.pairsIntoOtherMotifs + occurrences.pairsIntoGap;
    const int64_t pairs = occurrences.pairsOfSameMotif + pairsOfDifferentMotifs;
    // T / r is computed exactly: it is T when r is 1 (T x (1 - c) <= 1), and otherwise 1 / (1 - c)
    int64_t averageRunLength = 0;
    if (occurrencesOfTheMotif > 0 && alleleSize > 0)
    {
        const bool isASingleRun = pairs == 0
            || occurrencesOfTheMotif * alleleSize * pairsOfDifferentMotifs <= occurrencesOfAllMotifs * pairs;
        averageRunLength = isASingleRun ? occurrencesOfTheMotif * alleleSize / occurrencesOfAllMotifs
                                        : pairs / pairsOfDifferentMotifs;
    }
    const int64_t highestLpsTheCountsAllow = occurrencesOfAllMotifs > 0
        ? divideRoundingUp(occurrencesOfTheMotif * confidenceIntervalUpperEnd, occurrencesOfAllMotifs)
        : 0;
    updateRange(
        segment, static_cast<int>(std::min<int64_t>(segment.lowestLps, averageRunLength)),
        static_cast<int>(std::max<int64_t>(segment.highestLps, highestLpsTheCountsAllow)));
}

boost::optional<int> kthLargestRun(const std::vector<int>& sortedDescRuns, int totalReads, int k)
{
    if (totalReads < k || k <= 0)
    {
        return boost::none;
    }
    return static_cast<int>(sortedDescRuns.size()) >= k ? sortedDescRuns[k - 1] : 0;
}

// Stutter-resistant read-support rank for mixed (spanning + partial) pools: >= 2 reads and >= 5% of reads.
int stutterResistantRank(int totalReads) { return std::max(2, (totalReads + 19) / 20); }

// Upper-tertile rank (~67th percentile, min 2) for clean flank-to-flank spanning read pools.
int spanningReadRank(int totalSpanningReads) { return std::max(2, (totalSpanningReads + 2) / 3); }

// Refines a full-genotyper allele's LPS and LPSRange using direct pure-run observations from MotifComposition's raw
// read tracts (spanning, flanking, inside, and off-target), separating complete flank-to-flank spanning tracts from
// partial tracts and guarding against read-length truncation.
void refineFullGenotyperSegmentFromRawReads(
    AlleleLongestPureSegment& segment, const MotifReadRunEvidence* locusEv, const MotifReadRunEvidence* alleleEv,
    bool hasAlleleBlocks, bool hasUnincorporatedBoundaryInsertions, bool countsHoldOnlyThisMotif, int64_t pairsIntoGap,
    int motifSize, int readLength, int alleleSize, int confidenceIntervalUpperEnd, bool hasIncompleteConsensus,
    bool thisMotifMissingFromConsensus, bool isHomozygous, bool isShortAllele)
{
    if (locusEv == nullptr || locusEv->totalReadsInGroup == 0 || hasUnincorporatedBoundaryInsertions)
    {
        return;
    }
    // If the consensus is already consistent, single-motif, gap-free, and zero-width (every base trusted with no
    // uncertainty or break in the counts), raw BWA tracts have nothing to refine and could only trim edge units.
    if (!hasIncompleteConsensus && countsHoldOnlyThisMotif && pairsIntoGap == 0 && segment.lps
        && *segment.lps == segment.lowestLps && segment.lowestLps == segment.highestLps)
    {
        return;
    }
    const int nLocus = locusEv->totalReadsInGroup;
    const boost::optional<int> locusK = kthLargestRun(locusEv->maxRunPerRead, nLocus, stutterResistantRank(nLocus));
    const int locusMax = locusEv->maxRunPerRead.empty() ? 0 : locusEv->maxRunPerRead.front();

    // Select an allele-specific raw-read estimate from the homozygous locus pool or heterozygous allele block.
    // Use spanningReadRank (~67th pct) only when complete spanning reads are a majority of the group
    // (nSpan >= 3 && 2 * nSpan >= nAll); otherwise spanning reads on expanded alleles are contraction-biased,
    // so fall back to stutterResistantRank over all tracts (never below a clean spanning read).
    const MotifReadRunEvidence* pool = isHomozygous ? locusEv : alleleEv;
    const bool hasReadsOfThisAllele = pool != nullptr && pool->totalReadsInGroup > 0;
    // When MotifComposition splits reads by allele, a long allele with an unknown consensus (!segment.lps) and no reads
    // of its own must not have its LPSRangeHigh capped by the short allele's reads in locusEv. Unphased calls (no
    // allele blocks) pool both alleles into locusEv, and any allele with a concrete consensus LPS is still capped by
    // the locus's observed pure runs when those reads are not read-end-truncated. That cap reins in long alleles the
    // genotyper overcalls: exempting read-less long alleles from it on HG002 (20k loci) moved 7 of the 50 changed
    // LPS values farther from the truth and none closer (e.g. an AT allele called 39 units, truth 5: LPS 5 -> 32).
    const bool locusEvMayExcludeUnknownLongAllele
        = hasAlleleBlocks && !isHomozygous && !hasReadsOfThisAllele && !isShortAllele && !segment.lps;
    const MotifReadRunEvidence* censorEv = hasReadsOfThisAllele ? pool : locusEv;
    boost::optional<int> alleleEstimate;
    const int nAllUsed = censorEv->totalReadsInGroup;
    const int nSpanUsed = censorEv->totalSpanningReadsInGroup;
    int alleleTruncK2 = censorEv->maxTruncatedRunPerRead.size() >= 2 ? censorEv->maxTruncatedRunPerRead[1] : 0;
    const int bestSingleSpan
        = censorEv->spanningMaxRunPerRead.empty() ? 0 : censorEv->spanningMaxRunPerRead.front();
    // The stutter-resistant run of the reads the estimate comes from: the allele's own reads when it has enough of them
    // for the rank, so that the other allele's reads cannot pull this allele's lower end down
    boost::optional<int> groupK = locusK;
    // The longest run of an allele that has reads of its own, but too few for the stutter-resistant rank
    boost::optional<int> loneReadRun;
    if (hasReadsOfThisAllele)
    {
        const int nAll = pool->totalReadsInGroup;
        const int nSpan = pool->totalSpanningReadsInGroup;
        const boost::optional<int> spanK = kthLargestRun(pool->spanningMaxRunPerRead, nSpan, spanningReadRank(nSpan));
        const boost::optional<int> allK = kthLargestRun(pool->maxRunPerRead, nAll, stutterResistantRank(nAll));
        // A single read is too few for that rank, so the locus's value is kept (one read is used to tell whether the
        // allele is cut off by read ends, below, and, if it spans the allele, its run is in bestSingleSpan)
        if (allK)
        {
            groupK = allK;
        }
        else
        {
            loneReadRun = pool->maxRunPerRead.empty() ? 0 : pool->maxRunPerRead.front();
        }
        if (spanK && nSpan >= 3 && nSpan * 2 >= nAll)
        {
            alleleEstimate = spanK;
        }
        else if (allK && nAll >= 4)
        {
            alleleEstimate = std::max(*allK, bestSingleSpan);
        }
        else if (spanK && nSpan >= 2)
        {
            alleleEstimate = spanK;
        }
    }

    // Raw reads cannot upper-bound a pure segment when the runs supporting the estimate are right/left-censored by
    // read ends:
    //   1. Without a spanning majority, at least half of the reads reaching `refRun` touch an unanchored read end.
    //   2. >= 2 reads are read-end-truncated near the read length.
    //   3. An unspanned single-motif expansion longer than a read has >= 2 truncated runs spanning >= half a read.
    auto countAtLeast = [](const std::vector<int>& descRuns, int threshold) -> int
    {
        return static_cast<int>(
            std::upper_bound(descRuns.begin(), descRuns.end(), threshold, std::greater<int>()) - descRuns.begin());
    };
    const int refRun = alleleEstimate ? *alleleEstimate : (loneReadRun ? *loneReadRun : (groupK ? *groupK : 0));
    const int nRunsAtRef = refRun > 0 ? countAtLeast(censorEv->maxRunPerRead, refRun) : 0;
    const int nTruncAtRef = refRun > 0 ? countAtLeast(censorEv->maxTruncatedRunPerRead, refRun) : 0;
    const bool majorityTopRunsTruncated
        = (nSpanUsed * 2 < nAllUsed) && nRunsAtRef > 0 && nTruncAtRef * 2 >= nRunsAtRef;
    const bool isUnspannedSingleMotifExpansion = countsHoldOnlyThisMotif && nSpanUsed < 2
        && alleleSize * motifSize > readLength && alleleTruncK2 >= 3
        && (alleleTruncK2 + 1) * motifSize >= readLength / 2;
    const bool isTruncatedNearReadLength
        = alleleTruncK2 >= 2 && (alleleTruncK2 + 1) * motifSize >= readLength - 2 * kMinFlankBasesToPositionARead;
    const bool isReadEndTruncated
        = majorityTopRunsTruncated || isUnspannedSingleMotifExpansion || isTruncatedNearReadLength;

    // Cap LPS at the CI upper end (which equals the called allele size on tight CIs, and always at the called allele
    // size on the short allele of a heterozygous call so the long allele's reads cannot inflate it). Allow a motif
    // missing from the consensus (e.g., an unspanned non-reference motif expansion under-called by graph genotyping)
    // to bypass the CI upper bound only on homozygous or het-long alleles when at least 2 reads carry read-end-truncated
    // pure runs of at least kMinTruncatedRunsToBypassCiCap units spanning at least half a read. Requiring this motif
    // itself to be missing prevents an unrelated minor motif from unlocking the CI cap for a consensus motif, and
    // requiring >= 5 units prevents 2-4 copy large-motif (25-30 bp) VNTRs from bypassing tight CIs.
    constexpr int kMinTruncatedRunsToBypassCiCap = 5;
    const bool isHetShortAllele = !isHomozygous && isShortAllele;
    const int lpsCap = isHetShortAllele ? std::min(alleleSize, confidenceIntervalUpperEnd) : confidenceIntervalUpperEnd;
    const bool canBypassCiCap = !isHetShortAllele && thisMotifMissingFromConsensus && nTruncAtRef >= 2
        && alleleTruncK2 >= kMinTruncatedRunsToBypassCiCap
        && (alleleTruncK2 + 1) * motifSize >= readLength / 2;

    if (isReadEndTruncated)
    {
        boost::optional<int> lowerBound = alleleEstimate ? alleleEstimate : (isHomozygous ? locusK : boost::none);
        if (lowerBound && !canBypassCiCap)
        {
            lowerBound = std::min(*lowerBound, lpsCap);
        }
        if (lowerBound && (segment.lps ? *lowerBound > *segment.lps : *lowerBound > 0))
        {
            segment.lps = *lowerBound;
            updateRange(segment, segment.lowestLps, std::max(segment.highestLps, *lowerBound));
        }
        return;
    }

    int newLps = segment.lps ? *segment.lps : 0;
    bool hasLps = segment.lps.has_value();
    if (alleleEstimate)
    {
        newLps = *alleleEstimate;
        hasLps = true;
    }
    else if (groupK && hasLps)
    {
        newLps = std::min(newLps, std::max(*groupK, bestSingleSpan));
    }

    if (hasLps)
    {
        newLps = std::min(newLps, lpsCap);
    }

    int newLo = segment.lowestLps;
    int newHi = segment.highestLps;
    if (hasLps)
    {
        newLo = std::min(newLo, newLps);
        newHi = std::max(newHi, newLps);
    }
    if (groupK)
    {
        newLo = std::min(newLo, *groupK);
    }
    if (locusK && nLocus >= 6 && !locusEvMayExcludeUnknownLongAllele)
    {
        newHi = std::min(newHi, std::max({ *locusK + 2, locusMax, bestSingleSpan }));
    }
    if (hasLps)
    {
        newHi = std::max(newHi, newLps);
        segment.lps = newLps;
    }
    newHi = std::min(newHi, confidenceIntervalUpperEnd);
    newLo = std::min(newLo, newHi);
    updateRange(segment, newLo, newHi);
}

}

std::vector<MotifLongestPureSegments> estimateLongestPureSegments(
    const std::vector<std::string>& consensusSequences, const std::vector<std::string>& consensusReadSupport,
    const std::vector<PartsOfAlleleMissingFromConsensus>& partsMissingFromConsensus,
    const MotifComposition& motifComposition, const RepeatGenotype& genotype, int readLength, bool isFastPathCall)
{
    const size_t numAlleles = static_cast<size_t>(genotype.numAlleles());
    if (consensusSequences.size() != numAlleles || consensusReadSupport.size() != numAlleles
        || partsMissingFromConsensus.size() != numAlleles || motifComposition.locus.motifs.empty())
    {
        return {};
    }
    for (size_t allele = 0; allele != numAlleles; ++allele)
    {
        if (consensusReadSupport[allele].size() != consensusSequences[allele].size())
        {
            return {};
        }
    }

    std::vector<int> locusMotifIds;
    locusMotifIds.reserve(motifComposition.locus.motifs.size());
    for (const auto& motifIdAndCounts : motifComposition.locus.motifs)
    {
        locusMotifIds.push_back(motifIdAndCounts.first);
    }
    // An allele's own counts cover only its consensus, and the whole locus's counts cover the consensus of every allele
    std::vector<const std::string*> allConsensuses;
    for (const std::string& consensus : consensusSequences)
    {
        allConsensuses.push_back(&consensus);
    }

    std::vector<AlleleResult> alleleResults;
    alleleResults.reserve(numAlleles);
    for (size_t allele = 0; allele != numAlleles; ++allele)
    {
        const bool isShortAllele = allele == 0;
        const AlleleInputs inputs { consensusSequences[allele],
                                    consensusReadSupport[allele],
                                    partsMissingFromConsensus[allele],
                                    motifComposition.hasAlleleBlocks
                                        ? (isShortAllele ? motifComposition.allele1 : motifComposition.allele2)
                                        : motifComposition.locus,
                                    isShortAllele ? genotype.shortAlleleSizeInUnits() : genotype.longAlleleSizeInUnits(),
                                    static_cast<int>(
                                        isShortAllele ? genotype.shortAlleleSizeInUnitsCi().end()
                                                      : genotype.longAlleleSizeInUnitsCi().end()) };

        // The second allele of a homozygous call repeats the first one's consensus and counts, so it gets the same
        // values unless its confidence interval ends elsewhere
        if (!isShortAllele && !motifComposition.hasAlleleBlocks && inputs.consensus == consensusSequences[0]
            && inputs.readSupport == consensusReadSupport[0]
            && inputs.partsMissingFromConsensus == partsMissingFromConsensus[0]
            && inputs.alleleSize == genotype.shortAlleleSizeInUnits()
            && inputs.confidenceIntervalUpperEnd == genotype.shortAlleleSizeInUnitsCi().end())
        {
            alleleResults.push_back(alleleResults.front());
            continue;
        }

        AlleleResult result = computeAlleleResult(
            inputs, motifComposition.motifs, locusMotifIds, genotype.repeatUnitLen(), readLength, isFastPathCall);
        const std::vector<const std::string*> consensusesTheCountsCover
            = motifComposition.hasAlleleBlocks ? std::vector<const std::string*> { &inputs.consensus } : allConsensuses;
        const bool hasIncompleteConsensus
            = hasCountedMotifMissingFromConsensus(inputs.counts, motifComposition.motifs, consensusesTheCountsCover);
        if (hasIncompleteConsensus)
        {
            for (size_t index = 0; index != locusMotifIds.size(); ++index)
            {
                adjustRangeForAnIncompleteConsensus(
                    result.segmentByLocusMotif[index], countMotifOccurrences(inputs.counts, locusMotifIds[index]),
                    inputs.confidenceIntervalUpperEnd);
            }
        }
        else if (!isFastPathCall)
        {
            // An allele whose own counts are empty (no read was assigned to it) uses the locus's counts
            const MotifCompositionCounts& countsForWidening
                = inputs.counts.motifs.empty() ? motifComposition.locus : inputs.counts;
            for (size_t index = 0; index != locusMotifIds.size(); ++index)
            {
                widenRangeByWhatTheCountsAllow(
                    result.segmentByLocusMotif[index], countMotifOccurrences(countsForWidening, locusMotifIds[index]),
                    inputs.alleleSize, inputs.confidenceIntervalUpperEnd);
            }
        }

        if (!isFastPathCall && !motifComposition.locus.readRunEvidence.empty())
        {
            const bool isHomozygous
                = numAlleles == 1 || genotype.shortAlleleSizeInUnits() == genotype.longAlleleSizeInUnits();
            const MotifCompositionCounts& effectiveCounts
                = inputs.counts.motifs.empty() ? motifComposition.locus : inputs.counts;
            const bool hasBoundaryIns = isHomozygous ? motifComposition.locus.hasUnincorporatedBoundaryInsertions
                                                     : effectiveCounts.hasUnincorporatedBoundaryInsertions;
            for (size_t index = 0; index != locusMotifIds.size(); ++index)
            {
                const int motifId = locusMotifIds[index];
                const auto locusEvIt = motifComposition.locus.readRunEvidence.find(motifId);
                const MotifReadRunEvidence* locusEv
                    = locusEvIt != motifComposition.locus.readRunEvidence.end() ? &locusEvIt->second : nullptr;
                const MotifReadRunEvidence* alleleEv = nullptr;
                if (motifComposition.hasAlleleBlocks && !inputs.counts.readRunEvidence.empty())
                {
                    const auto alEvIt = inputs.counts.readRunEvidence.find(motifId);
                    if (alEvIt != inputs.counts.readRunEvidence.end())
                    {
                        alleleEv = &alEvIt->second;
                    }
                }
                const bool countsHoldOnlyThisMotif = effectiveCounts.motifs.size() == 1
                    && effectiveCounts.motifs.begin()->first == motifId;
                const auto gapIt = effectiveCounts.pairsIntoGap.find(motifId);
                const int64_t motifPairsIntoGap = gapIt != effectiveCounts.pairsIntoGap.end() ? gapIt->second : 0;
                const bool thisMotifMissingFromConsensus = isCountedMotifMissingFromConsensus(
                    inputs.counts, motifId, motifComposition.motifs[motifId - 1], consensusesTheCountsCover);
                refineFullGenotyperSegmentFromRawReads(
                    result.segmentByLocusMotif[index], locusEv, alleleEv, motifComposition.hasAlleleBlocks,
                    hasBoundaryIns, countsHoldOnlyThisMotif, motifPairsIntoGap, genotype.repeatUnitLen(), readLength,
                    inputs.alleleSize, inputs.confidenceIntervalUpperEnd, hasIncompleteConsensus,
                    thisMotifMissingFromConsensus, isHomozygous, isShortAllele);
            }
        }
        alleleResults.push_back(std::move(result));
    }

    // Which motifs are written is decided from the final LPS: the fast-path cap can lower it, and at full-genotyper calls
    // the raw-read refinement can replace it.
    std::vector<MotifLongestPureSegments> longestPureSegments;
    for (size_t index = 0; index != locusMotifIds.size(); ++index)
    {
        const bool isWritten = std::any_of(
            alleleResults.begin(), alleleResults.end(),
            [index](const AlleleResult& result)
            {
                const boost::optional<int>& lps = result.segmentByLocusMotif[index].lps;
                return result.mainLocusMotifIndex == static_cast<int>(index)
                    || (result.isSeenByLocusMotif[index] && lps
                        && *lps >= kLongestPureSegmentMinLpsToOutputOtherMotifs);
            });
        if (!isWritten)
        {
            continue;
        }
        MotifLongestPureSegments motifSegments;
        motifSegments.motif = motifComposition.motifs[locusMotifIds[index] - 1];
        for (const AlleleResult& result : alleleResults)
        {
            motifSegments.alleles.push_back(result.segmentByLocusMotif[index]);
        }
        longestPureSegments.push_back(std::move(motifSegments));
    }
    return longestPureSegments;
}

}
