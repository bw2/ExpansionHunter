#include "locus/LongestPureSegments.hh"

#include <map>
#include <string>
#include <vector>

#include "gtest/gtest.h"

using namespace ehunter;
using std::string;
using std::vector;

namespace
{

string repeat(const string& unit, int times)
{
    string sequence;
    for (int index = 0; index != times; ++index)
    {
        sequence += unit;
    }
    return sequence;
}

// Motif counts of one group, keyed by motif ID, each seen in the given number of reads
MotifCompositionCounts makeCounts(const std::map<int, int>& occurrencesByMotifId, int reads = 1)
{
    MotifCompositionCounts counts;
    for (const auto& motifIdAndOccurrences : occurrencesByMotifId)
    {
        counts.motifs[motifIdAndOccurrences.first] = { motifIdAndOccurrences.second, reads };
    }
    return counts;
}

MotifComposition makeComposition(const vector<string>& motifs, const MotifCompositionCounts& locusCounts)
{
    MotifComposition composition;
    composition.motifs = motifs;
    composition.locus = locusCounts;
    return composition;
}

MotifComposition makeCompositionWithAlleleGroups(
    const vector<string>& motifs, const MotifCompositionCounts& locusCounts, const MotifCompositionCounts& allele1,
    const MotifCompositionCounts& allele2)
{
    MotifComposition composition = makeComposition(motifs, locusCounts);
    composition.hasAlleleBlocks = true;
    composition.allele1 = allele1;
    composition.allele2 = allele2;
    return composition;
}

// A genotype with the given allele sizes (short allele first) and confidence intervals; an empty interval list means
// each interval is the allele's size alone
RepeatGenotype makeGenotype(int motifSize, const vector<int>& sizes, const vector<std::pair<int, int>>& intervals = {})
{
    RepeatGenotype genotype(motifSize, sizes);
    if (!intervals.empty())
    {
        genotype.setShortAlleleSizeInUnitsCi(intervals.front().first, intervals.front().second);
        genotype.setLongAlleleSizeInUnitsCi(intervals.back().first, intervals.back().second);
    }
    return genotype;
}

// Every base of each consensus supported by 9 reads
vector<string> makeReadSupport(const vector<string>& consensuses)
{
    vector<string> support;
    for (const string& consensus : consensuses)
    {
        support.push_back(string(consensus.size(), '9'));
    }
    return support;
}

struct Call
{
    vector<string> consensuses;
    MotifComposition composition;
    RepeatGenotype genotype;
    vector<PartsOfAlleleMissingFromConsensus> partsMissing = {};
    vector<string> readSupport = {};
    int readLength = 40; // a base is trusted within 30 bp of either end
    bool isFastPathCall = false;
};

// Each written motif's values, formatted as in the JSON output ("LPS LPSRange")
std::map<string, string> estimate(Call call)
{
    if (call.partsMissing.empty())
    {
        call.partsMissing.resize(call.consensuses.size());
    }
    if (call.readSupport.empty())
    {
        call.readSupport = makeReadSupport(call.consensuses);
    }
    std::map<string, string> valuesByMotif;
    for (const MotifLongestPureSegments& motifSegments : estimateLongestPureSegments(
             call.consensuses, call.readSupport, call.partsMissing, call.composition, call.genotype, call.readLength,
             call.isFastPathCall))
    {
        string lps;
        string lpsRange;
        for (const AlleleLongestPureSegment& segment : motifSegments.alleles)
        {
            const string separator = lps.empty() ? "" : "/";
            lps += separator + (segment.lps ? std::to_string(*segment.lps) : ".");
            lpsRange += separator + std::to_string(segment.lowestLps) + "-" + std::to_string(segment.highestLps);
        }
        valuesByMotif[motifSegments.motif] = lps + " " + lpsRange;
    }
    return valuesByMotif;
}

PartsOfAlleleMissingFromConsensus unitsLeftOutOfTheMiddle(int units)
{
    PartsOfAlleleMissingFromConsensus parts;
    parts.unitsLeftOutOfTheMiddle = units;
    return parts;
}

// Units missing at the edges, all of which continue the repeat's period
PartsOfAlleleMissingFromConsensus unitsMissingAtTheEdges(int left, int right)
{
    PartsOfAlleleMissingFromConsensus parts;
    parts.unitsMissingAtTheLeftEdge = left;
    parts.unitsMissingAtTheRightEdge = right;
    parts.unitsMissingAtTheLeftEdgeThatContinueThePeriod = left;
    parts.unitsMissingAtTheRightEdgeThatContinueThePeriod = right;
    return parts;
}

}

TEST(LongestPureSegments, HeterozygousCallUsesEachAllelesCounts)
{
    const string shortAllele = repeat("CAG", 4) + "CAA" + repeat("CAG", 3);
    // A full-genotyper call: allele 1's range also reaches what its counts allow (CAG is 5/6 of its units, so up to 7 of
    // its 8 units). CAA, whose LPS of 1 is below the minimum of 3, is no allele's main motif, so it is not written.
    Call call { { shortAllele, repeat("CAG", 40) },
                makeCompositionWithAlleleGroups(
                    { "CAG", "CAA" }, makeCounts({ { 1, 500 }, { 2, 10 } }), makeCounts({ { 1, 50 }, { 2, 10 } }),
                    makeCounts({ { 1, 450 } })),
                makeGenotype(3, { 8, 40 }) };
    EXPECT_EQ(estimate(call), (std::map<string, string> { { "CAG", "4/40 4-7/10-40" } }));
}

TEST(LongestPureSegments, HomozygousCallGivesBothAllelesItsConsensusValues)
{
    const string consensus = repeat("CAG", 4) + "CAA" + repeat("CAG", 3);
    // The counts allow a CAG run of up to 7 of the 8 units (7/8 of the counted units are CAG)
    Call call { { consensus, consensus }, makeComposition({ "CAG", "CAA" }, makeCounts({ { 1, 70 }, { 2, 10 } })),
                makeGenotype(3, { 8, 8 }) };
    EXPECT_EQ(estimate(call), (std::map<string, string> { { "CAG", "4/4 4-7/4-7" } }));
}

TEST(LongestPureSegments, HomozygousAllelesGetTheirOwnIntervalUpperEnds)
{
    Call call { { repeat("CAG", 40), repeat("CAG", 40) }, makeComposition({ "CAG" }, makeCounts({ { 1, 500 } })),
                makeGenotype(3, { 40, 40 }, { { 38, 42 }, { 40, 45 } }) };
    EXPECT_EQ(estimate(call).at("CAG"), "40/40 10-42/10-45");
}

TEST(LongestPureSegments, HemizygousCallHasOneValue)
{
    Call call { { repeat("CAG", 6) }, makeComposition({ "CAG" }, makeCounts({ { 1, 60 } })), makeGenotype(3, { 6 }) };
    EXPECT_EQ(estimate(call), (std::map<string, string> { { "CAG", "6 6-6" } }));
}

TEST(LongestPureSegments, AlleleWithoutAssignedReadsGetsConsensusOnlyValues)
{
    Call call { { repeat("CAG", 30), repeat("CAG", 40) },
                makeCompositionWithAlleleGroups(
                    { "CAG" }, makeCounts({ { 1, 500 } }), MotifCompositionCounts(), makeCounts({ { 1, 450 } })),
                makeGenotype(3, { 30, 40 }) };
    EXPECT_EQ(estimate(call).at("CAG"), "10/40 10-30/10-40");
}

TEST(LongestPureSegments, HeterozygousCallWithoutAlleleGroupsUsesTheLocusCounts)
{
    // Both alleles have an untrusted middle, which the locus counts (only CAG) fill in
    Call call { { repeat("CAG", 30), repeat("CAG", 31) }, makeComposition({ "CAG" }, makeCounts({ { 1, 610 } })),
                makeGenotype(3, { 30, 31 }) };
    EXPECT_EQ(estimate(call).at("CAG"), "30/31 10-30/10-31");
}

TEST(LongestPureSegments, PerAlleleInputsOfTheWrongSizeGiveNothing)
{
    Call call { { repeat("CAG", 8) }, makeComposition({ "CAG" }, makeCounts({ { 1, 80 } })), makeGenotype(3, { 8, 8 }) };
    EXPECT_TRUE(estimate(call).empty());
    Call callWithoutCounts { { repeat("CAG", 8) }, makeComposition({ "CAG" }, MotifCompositionCounts()),
                             makeGenotype(3, { 8 }) };
    EXPECT_TRUE(estimate(callWithoutCounts).empty());
}

TEST(LongestPureSegments, MotifOnlyInTheConsensusIsWritten)
{
    // CAA is a motif at the locus (it is in the locus counts) but not in allele 1's counts. A full-genotyper call, so the
    // ranges also span what the counts allow: allele 1's counts have no CAA at all.
    Call call { { repeat("CAA", 3) + repeat("CAG", 5), repeat("CAG", 12) },
                makeCompositionWithAlleleGroups(
                    { "CAG", "CAA" }, makeCounts({ { 1, 500 }, { 2, 5 } }), makeCounts({ { 1, 50 } }),
                    makeCounts({ { 1, 450 }, { 2, 5 } })),
                makeGenotype(3, { 8, 12 }) };
    EXPECT_EQ(estimate(call).at("CAA"), "3/0 0-3/0-1");
}

TEST(LongestPureSegments, EachMotifIsScoredInItsOwnFrame)
{
    // The CAG units start at offset 0 and the GGA units after one extra base, at offset 1
    const string consensus = repeat("CAG", 6) + "T" + repeat("GGA", 4) + "GG";
    Call call { { consensus, consensus }, makeComposition({ "CAG", "GGA" }, makeCounts({ { 1, 60 }, { 2, 40 } })),
                makeGenotype(3, { 11, 11 }) };
    call.readLength = 100;
    const auto values = estimate(call);
    EXPECT_EQ(values.at("CAG").substr(0, 4), "6/6 ");
    EXPECT_EQ(values.at("GGA").substr(0, 4), "4/4 ");
}

TEST(LongestPureSegments, UnitsLeftOutOfACappedConsensusAreAddedToItsUntrustedMiddle)
{
    // The 100-unit allele's consensus is capped at 30 units, so 70 units are added to its untrusted middle
    Call call { { repeat("CAG", 5), repeat("CAG", 30) },
                makeCompositionWithAlleleGroups(
                    { "CAG" }, makeCounts({ { 1, 500 } }), makeCounts({ { 1, 50 } }), makeCounts({ { 1, 450 } })),
                makeGenotype(3, { 5, 100 }),
                { PartsOfAlleleMissingFromConsensus(), unitsLeftOutOfTheMiddle(70) } };
    EXPECT_EQ(estimate(call).at("CAG"), "5/100 5-5/10-100");
}

TEST(LongestPureSegments, UnitsLeftOutOfTheMiddleEndTheLowestLpsRun)
{
    // The 20-unit allele's consensus is capped at 10 units, all trusted, so its 10 left-out units sit between its 5th
    // and 6th units: with CAA in the counts too, the left-out units are not taken to be CAG, so the LPS is 5, not 10
    Call call { { repeat("CAG", 10) }, makeComposition({ "CAG", "CAA" }, makeCounts({ { 1, 100 }, { 2, 10 } })),
                makeGenotype(3, { 20 }), { unitsLeftOutOfTheMiddle(10) } };
    call.readLength = 100;
    EXPECT_EQ(estimate(call).at("CAG"), "5 5-20");
}

TEST(LongestPureSegments, HighestLpsAllowsForTheIntervalWhenTheMiddleIsUntrusted)
{
    // Allele 1 is trusted end to end, so it gets no extra units, but its counts (only CAG) allow a run as long as its
    // interval's upper end (6); allele 2 could be up to 130 units long
    Call call { { repeat("CAG", 5), repeat("CAG", 30) },
                makeCompositionWithAlleleGroups(
                    { "CAG" }, makeCounts({ { 1, 500 } }), makeCounts({ { 1, 50 } }), makeCounts({ { 1, 450 } })),
                makeGenotype(3, { 5, 100 }, { { 4, 6 }, { 80, 130 } }),
                { PartsOfAlleleMissingFromConsensus(), unitsLeftOutOfTheMiddle(70) } };
    EXPECT_EQ(estimate(call).at("CAG"), "5/100 5-6/10-130");
}

TEST(LongestPureSegments, HighestLpsIsWidenedWhenOneUnitIsLeftOutOfAnOddLengthConsensus)
{
    Call call { { repeat("CAG", 5), repeat("CAG", 29) },
                makeCompositionWithAlleleGroups(
                    { "CAG" }, makeCounts({ { 1, 500 } }), makeCounts({ { 1, 50 } }), makeCounts({ { 1, 450 } })),
                makeGenotype(3, { 5, 30 }, { { 5, 5 }, { 28, 35 } }),
                { PartsOfAlleleMissingFromConsensus(), unitsLeftOutOfTheMiddle(1) } };
    EXPECT_EQ(estimate(call).at("CAG"), "5/30 5-5/10-35");
}

TEST(LongestPureSegments, RangeIsWidenedWhenTheCountsHoldAMotifTheConsensusLacks)
{
    MotifCompositionCounts counts;
    counts.motifs = { { 1, { 70, 10 } }, { 2, { 20, 5 } } };
    Call call { { repeat("CAG", 8), repeat("CAG", 8) }, makeComposition({ "CAG", "CTG" }, counts),
                makeGenotype(3, { 8, 8 }, { { 7, 9 }, { 7, 10 } }) };
    EXPECT_EQ(estimate(call).at("CAG"), "8/8 1-9/1-10");
    // A missing motif seen in fewer than 3 reads does not make the consensus incomplete; the range then only spans what
    // the counts allow (CAG is 7/9 of the units: average run 6 of the 8, at most 7 of the 9 possible units)
    call.composition.locus.motifs[2].second = 2;
    EXPECT_EQ(estimate(call).at("CAG"), "8/8 6-8/6-8");
}

TEST(LongestPureSegments, PooledCountsAreCheckedAgainstBothConsensuses)
{
    // The locus counts of a heterozygous call without allele groups pool both alleles, so CAA, seen only in allele 2,
    // does not make allele 1's pure consensus look incomplete: its range is only widened by the counts (CAG is 255/315
    // of the units, so 8 of its 10)
    MotifCompositionCounts counts;
    counts.motifs = { { 1, { 255, 30 } }, { 2, { 60, 15 } } };
    Call call { { repeat("CAG", 10), repeat("CAG", 7) + repeat("CAA", 4) }, makeComposition({ "CAG", "CAA" }, counts),
                makeGenotype(3, { 10, 11 }) };
    call.readLength = 100;
    EXPECT_EQ(estimate(call).at("CAG"), "10/7 8-10/7-9");
}

TEST(LongestPureSegments, AverageRunLengthThatIsAWholeNumberIsNotRoundedDown)
{
    // 576 of the 648 CAG units followed by a counted unit are followed by CAG, so CAG runs average 1 / (1 - 8/9) = 9
    // units, which floating-point arithmetic would round down to 8
    MotifCompositionCounts counts;
    counts.motifs = { { 1, { 719, 30 } }, { 2, { 73, 20 } } };
    counts.motifPairs = { { { 1, 1 }, { 576, 30 } }, { { 1, 2 }, { 72, 20 } } };
    Call call { { repeat("CAG", 17) + "CAA" }, makeComposition({ "CAG", "CAA" }, counts), makeGenotype(3, { 18 }) };
    call.readLength = 100;
    EXPECT_EQ(estimate(call).at("CAG"), "17 9-17");
}

TEST(LongestPureSegments, OtherMotifsBelowTheMinimumLpsAreLeftOut)
{
    const string consensus = repeat("CAG", 4) + "CAA" + repeat("CAG", 3);
    // CAA's LPS of 1 is below the minimum of 3, and CAA is no allele's main motif
    Call call { { consensus, consensus }, makeComposition({ "CAG", "CAA" }, makeCounts({ { 1, 70 }, { 2, 10 } })),
                makeGenotype(3, { 8, 8 }) };
    EXPECT_EQ(estimate(call).count("CAA"), 0u);
    EXPECT_EQ(estimate(call).count("CAG"), 1u);
}

TEST(LongestPureSegments, OtherMotifsAreWrittenByTheirLpsNotTheirHighestLps)
{
    // CAA's LPS is 1, but its highest LPS counts the 20 untrusted units of the 40-unit allele as CAA
    const string consensus = "CAA" + repeat("CAG", 39);
    Call call { { consensus, consensus }, makeComposition({ "CAG", "CAA" }, makeCounts({ { 1, 400 }, { 2, 5 } })),
                makeGenotype(3, { 40, 40 }) };
    EXPECT_EQ(estimate(call).count("CAA"), 0u);
    EXPECT_EQ(estimate(call).count("CAG"), 1u);
}

TEST(LongestPureSegments, EachAllelesMainMotifIsWritten)
{
    // The expanded allele makes AAGGG the most common motif at the locus, but the short allele is AAAAG. Each allele's
    // counts hold only its own motif, so its untrusted middle is ruled out for the other motif.
    Call call { { repeat("AAAAG", 2), repeat("AAGGG", 60) },
                makeCompositionWithAlleleGroups(
                    { "AAGGG", "AAAAG" }, makeCounts({ { 1, 900 }, { 2, 20 } }), makeCounts({ { 2, 20 } }),
                    makeCounts({ { 1, 880 } })),
                makeGenotype(5, { 2, 60 }) };
    call.readLength = 100;
    EXPECT_EQ(
        estimate(call),
        (std::map<string, string> { { "AAGGG", "0/60 0-0/18-60" }, { "AAAAG", "2/0 2-2/0-0" } }));
}

TEST(LongestPureSegments, MainMotifWithoutCountsIsTheOneWithTheMostTrustedUnits)
{
    // Allele 1 has no counts. Its 3 CAA units outnumber its 2 CAG units, so CAA, whose LPS of 1 is below the minimum of
    // 3, is written as its main motif.
    Call call { { "CAACAGCAACAGCAA", repeat("CAG", 40) },
                makeCompositionWithAlleleGroups(
                    { "CAG", "CAA" }, makeCounts({ { 1, 500 }, { 2, 50 } }), MotifCompositionCounts(),
                    makeCounts({ { 1, 450 } })),
                makeGenotype(3, { 5, 40 }) };
    const auto values = estimate(call);
    EXPECT_EQ(values.at("CAA").substr(0, 4), "1/0 ");
    EXPECT_EQ(values.at("CAG").substr(0, 5), "1/40 ");
}

TEST(LongestPureSegments, AlleleWithoutATrustedBaseHasAnUnknownLpsUnlessTheCountsFillItIn)
{
    // Every base is supported by only 1 read, below the minimum of 2. A fast-path call, so the counts do not widen the
    // range.
    Call call { { repeat("CTG", 17) }, makeComposition({ "CTG", "TTG" }, makeCounts({ { 1, 136 }, { 2, 10 } })),
                makeGenotype(3, { 17 }) };
    call.readSupport = { string(51, '1') };
    call.readLength = 100;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("CTG"), ". 0-17");
    call.composition.locus = makeCounts({ { 1, 136 } });
    EXPECT_EQ(estimate(call).at("CTG"), "17 0-17");
    // Counts holding only another motif fill every unit in as that motif, so this motif's LPS is known to be 0
    Call callWithAnotherMotif { { repeat("CTG", 17), repeat("CTG", 30) },
                                makeCompositionWithAlleleGroups(
                                    { "CTG", "TTG" }, makeCounts({ { 1, 300 }, { 2, 136 } }), makeCounts({ { 2, 136 } }),
                                    makeCounts({ { 1, 300 } })),
                                makeGenotype(3, { 17, 30 }) };
    callWithAnotherMotif.readSupport = { string(51, '1'), string(90, '9') };
    callWithAnotherMotif.readLength = 100;
    callWithAnotherMotif.isFastPathCall = true;
    EXPECT_EQ(estimate(callWithAnotherMotif).at("CTG").substr(0, 8), "0/30 0-0");
}

TEST(LongestPureSegments, ZeroUnitAlleleHasLps0ButAnEmptyTractShortOfTheAlleleDoesNot)
{
    Call call { { "", "" }, makeComposition({ "CTG", "TTG" }, makeCounts({ { 1, 136 }, { 2, 10 } })),
                makeGenotype(3, { 0, 4 }), { PartsOfAlleleMissingFromConsensus(), unitsMissingAtTheEdges(4, 0) } };
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("CTG"), "0/. 0-0/0-4");
}

TEST(LongestPureSegments, UnitsContinuingThePeriodAtAnEdgeExtendTheLpsOnlyWhenTheyAreTheMotif)
{
    // Both consensuses are 12 T's, and the long allele has a missing unit at its left edge that continues the period:
    // it is TTTT, not the motif TTGT, so it adds no TTGT unit, although TTGT is the only motif in the counts
    Call call { { string(12, 'T'), string(12, 'T') }, makeComposition({ "TTGT" }, makeCounts({ { 1, 6 } })),
                makeGenotype(4, { 3, 4 }), { PartsOfAlleleMissingFromConsensus(), unitsMissingAtTheEdges(1, 0) } };
    call.readSupport = { string(12, '3'), string(12, '3') };
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("TTGT"), "0/0 0-0/0-1");
}

TEST(LongestPureSegments, EachEndOfTheRangeIsTheLargestOverTheFrames)
{
    // Frame 0 shows 3 trusted AAG units, then a C that ends the run before 3 untrusted units. Frame 1 sees no AAG unit but
    // 4 untrusted units, so the highest LPS is 4 while the LPS and lowest LPS stay at frame 0's 3.
    Call call { { "AAGAAGAAGC" + string(12, 'N') }, makeComposition({ "AAG", "CAG" }, makeCounts({ { 1, 10 }, { 2, 5 } })),
                makeGenotype(3, { 7 }) };
    call.readSupport = { string(10, '9') + string(12, '0') };
    call.readLength = 110;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("AAG"), "3 3-4");
}

TEST(LongestPureSegments, UntrustedUnitLeftOfTheCenterUnitDoesNotWidenTheRange)
{
    // Of 9 GAA units, only the 4th has an untrusted base; the 5th, the center, is trusted, so the range does not allow
    // for 6 more units up to the upper end of the confidence interval. Whether the middle is unseen does not depend on
    // the frame, so GAG, which only the partly trusted GA. unit allows, gets no extra units either (and is not written).
    Call call { { repeat("GAA", 9) }, makeComposition({ "GAA", "GAG" }, makeCounts({ { 1, 10 }, { 2, 5 } })),
                makeGenotype(3, { 9 }, { { 9, 15 } }) };
    call.readSupport = { string(11, '2') + "1" + string(15, '2') };
    call.readLength = 110;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call), (std::map<string, string> { { "GAA", "5 5-9" } }));
}

TEST(LongestPureSegments, ExtraUnitsForTheHighestLpsGoWhereTheyGiveTheLongestRun)
{
    // Units: CAG CAG CAA CAA CAA ... CT. ... ... ... CAG CAG (... = untrusted). At the midpoint (before CT.), 5 extra units
    // join only 1 untrusted unit; after CT., which rules out CAG, they join 3 untrusted units and 2 CAG units.
    const vector<string> units = { "CAG", "CAG", "CAA", "CAA", "CAA", "CAG", "CTG", "CAG", "CAG", "CAG", "CAG", "CAG" };
    const vector<string> support = { "999", "999", "999", "999", "999", "000", "991", "000", "000", "000", "999", "999" };
    string consensus;
    string readSupport;
    for (size_t index = 0; index != units.size(); ++index)
    {
        consensus += units[index];
        readSupport += support[index];
    }
    Call call { { consensus }, makeComposition({ "CAG", "CAA" }, makeCounts({ { 1, 10 }, { 2, 5 } })),
                makeGenotype(3, { 12 }, { { 12, 17 } }) };
    call.readSupport = { readSupport };
    call.readLength = 110;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("CAG"), "2 2-10");
}

TEST(LongestPureSegments, FastPathConsensusWithAPartialUnitIsUsed)
{
    Call call { { "CC" + repeat("GCC", 12), repeat("GCC", 13) }, makeComposition({ "GCC" }, makeCounts({ { 1, 250 } })),
                makeGenotype(3, { 12, 13 }) };
    call.readLength = 100;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("GCC").substr(0, 6), "12/13 ");
}

TEST(LongestPureSegments, FastPathConsensusLongerThanTheAlleleIsCappedByTheGenotypeAndItsInterval)
{
    Call call { { repeat("GCC", 14), repeat("GCC", 14) }, makeComposition({ "GCC" }, makeCounts({ { 1, 250 } })),
                makeGenotype(3, { 12, 12 }, { { 12, 13 }, { 11, 12 } }) };
    call.readLength = 100;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("GCC"), "12/12 12-13/12-12");
    // Without a wider interval, the allele's size is the cap for the highest LPS too
    call.genotype = makeGenotype(3, { 12, 12 });
    EXPECT_EQ(estimate(call).at("GCC"), "12/12 12-12/12-12");
}

TEST(LongestPureSegments, OtherMotifsAreWrittenByTheirCappedLps)
{
    // The fast-path tract holds 3 CAA units, but the call is 2 units, so CAA's capped LPS is 2
    const string consensus = repeat("CAG", 2) + repeat("CAA", 3);
    Call call { { consensus, consensus }, makeComposition({ "CAG", "CAA" }, makeCounts({ { 1, 100 }, { 2, 10 } })),
                makeGenotype(3, { 2, 2 }) };
    call.readLength = 100;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).count("CAA"), 0u);
}

TEST(LongestPureSegments, FastPathUnitsMissingAtAnEdgeExtendTheRunAtThatEdge)
{
    // The 20-unit allele's tract has 16 units; its reads place the other 4 at its right edge
    Call call { { repeat("GCC", 12), repeat("GCC", 16) }, makeComposition({ "GCC" }, makeCounts({ { 1, 250 } })),
                makeGenotype(3, { 12, 20 }), { PartsOfAlleleMissingFromConsensus(), unitsMissingAtTheEdges(0, 4) } };
    call.readLength = 100;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("GCC"), "12/20 12-12/16-20");
    // Another motif in the counts does not change what the reads show: the 4 units repeat the tract's trusted GCC edge
    // unit, so they still extend the LPS, and the tract's intact run of 16 is still the lowest LPS
    call.composition = makeComposition({ "GCC", "GCA" }, makeCounts({ { 1, 250 }, { 2, 10 } }));
    EXPECT_EQ(estimate(call).at("GCC"), "12/20 12-12/16-20");
}

TEST(LongestPureSegments, FastPathUnitsMissingAtAnEdgeDoNotExtendARunOfAnotherMotif)
{
    // The tract ends in a GCA unit, which the 4 units the reads place at its right edge repeat, so they are not GCC
    Call call { { repeat("GCC", 12), repeat("GCC", 15) + "GCA" },
                makeComposition({ "GCC", "GCA" }, makeCounts({ { 1, 250 }, { 2, 10 } })),
                makeGenotype(3, { 12, 20 }), { PartsOfAlleleMissingFromConsensus(), unitsMissingAtTheEdges(0, 4) } };
    call.readLength = 100;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("GCC").substr(0, 6), "12/15 ");
}

TEST(LongestPureSegments, FastPathMissingEdgeUnitsExtendTheLpsOnlyAsFarAsTheyContinueThePeriod)
{
    // As above, but the reads show only 3 of the 4 missing units continuing the GCC period (the 4th is interrupted):
    // the LPS reaches 19, while the highest LPS still allows all 4
    PartsOfAlleleMissingFromConsensus partsMissing = unitsMissingAtTheEdges(0, 4);
    partsMissing.unitsMissingAtTheRightEdgeThatContinueThePeriod = 3;
    Call call { { repeat("GCC", 12), repeat("GCC", 16) }, makeComposition({ "GCC" }, makeCounts({ { 1, 250 } })),
                makeGenotype(3, { 12, 20 }), { PartsOfAlleleMissingFromConsensus(), partsMissing } };
    call.readLength = 100;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("GCC"), "12/19 12-12/16-20");
}

TEST(LongestPureSegments, FastPathUnitsMissingAtTheEdgeOfAnInterruptionDoNotExtendTheRun)
{
    // The 6/6 call's tract holds 4 units, AGCCTG then 3 GGCCTG. Its 2 missing units extend the GGCCTG run when they sit
    // at the right edge, but not at the left edge, beyond the AGCCTG.
    const string consensus = "AGCCTG" + repeat("GGCCTG", 3);
    Call call { { consensus, consensus }, makeComposition({ "GGCCTG" }, makeCounts({ { 1, 100 } })),
                makeGenotype(6, { 6, 6 }), { unitsMissingAtTheEdges(0, 2), unitsMissingAtTheEdges(0, 2) } };
    call.readLength = 100;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("GGCCTG"), "5/5 3-5/3-5");
    call.partsMissing = { unitsMissingAtTheEdges(2, 0), unitsMissingAtTheEdges(2, 0) };
    EXPECT_EQ(estimate(call).at("GGCCTG"), "3/3 3-3/3-3");
}

TEST(LongestPureSegments, InterruptingIndelEndsTheRun)
{
    // The consensus shows 10 CAG units, but most reads carry an insertion before position 9, between the 3rd and 4th
    // units, so the longest run is the 7 units after it
    PartsOfAlleleMissingFromConsensus insertionBetweenUnits;
    insertionBetweenUnits.interruptingIndels = { InterruptingIndel { 9, 9, 0 } };
    Call call { { repeat("CAG", 10) }, makeComposition({ "CAG" }, makeCounts({ { 1, 100 } })),
                makeGenotype(3, { 10 }), { insertionBetweenUnits } };
    call.readLength = 100;
    call.isFastPathCall = true;
    EXPECT_EQ(estimate(call).at("CAG"), "7 7-7");
    // An insertion fixed strictly inside the 4th unit (at position 10) destroys the 4th unit -> longest run is 6
    call.partsMissing.front().interruptingIndels = { InterruptingIndel { 10, 10, 0 } };
    EXPECT_EQ(estimate(call).at("CAG"), "6 6-6");
    // A sliding insertion with equivalence interval [9, 10] can sit at the boundary 9 (before the 4th unit), so the
    // 4th unit remains intact and the longest run is 7 rather than 6
    call.partsMissing.front().interruptingIndels = { InterruptingIndel { 9, 10, 0 } };
    EXPECT_EQ(estimate(call).at("CAG"), "7 7-7");
    // A 1bp deletion strictly inside the 4th unit [9, 12) has equivalence interval [10, 11], deletedLength = 1 ->
    // destroys the 4th unit, leaving 3 units before and 6 after
    call.partsMissing.front().interruptingIndels = { InterruptingIndel { 10, 11, 1 } };
    EXPECT_EQ(estimate(call).at("CAG"), "6 6-6");
    // A 1bp deletion at the first base of the 4th unit [9, 10) has deletedLength = 1 -> leftmostEnd = 10 > 9 and
    // rightmostStart = 9 < 12 -> destroys the 4th unit (leaving 3 before, 6 after)
    call.partsMissing.front().interruptingIndels = { InterruptingIndel { 9, 10, 1 } };
    EXPECT_EQ(estimate(call).at("CAG"), "6 6-6");
    // A sliding 1bp deletion spanning [7, 11] across unit 2 [6, 9) and unit 3 [9, 12) can sit inside unit 2 (leaving
    // unit 3..9 intact: 7 units) or inside unit 3 (leaving unit 0..2 intact: 3 units) -> LPS = 7
    call.partsMissing.front().interruptingIndels = { InterruptingIndel { 7, 11, 1 } };
    EXPECT_EQ(estimate(call).at("CAG"), "7 7-7");
    // An insertion next to an untrusted base is ignored, as an interruption there would be
    call.readSupport = { string(8, '9') + "1" + string(21, '9') };
    call.partsMissing.front().interruptingIndels = { InterruptingIndel { 9, 9, 0 } };
    EXPECT_EQ(estimate(call).at("CAG"), "10 7-10");
}

TEST(LongestPureSegments, GapTransitionsWidenFullGenotyperLowerBound)
{
    // Single-motif repeat where MotifComposition saw only CAG (no other motif), yet 50 transitions into interior gaps
    // alongside 150 same-motif pairs -> averageRunLength = (150 + 50) / 50 = 4.
    MotifCompositionCounts counts = makeCounts({ { 1, 200 } }, 10);
    counts.motifPairs[{ 1, 1 }] = { 150, 10 };
    counts.pairsIntoGap[1] = 50;
    Call call { { repeat("CAG", 20), repeat("CAG", 20) }, makeComposition({ "CAG" }, counts),
                makeGenotype(3, { 20, 20 }, { { 20, 20 }, { 20, 20 } }) };
    call.readLength = 150;
    call.isFastPathCall = false;
    EXPECT_EQ(estimate(call).at("CAG"), "20/20 4-20/4-20");
}

TEST(LongestPureSegments, RawReadRunEvidenceRefinesAndCapsNonTruncatedFullGenotyperCall)
{
    // Inflated 25-unit consensus with wide CI [25-200], while 12 clean spanning raw reads show max pure run = 6
    // (with one +1 stutter read at 7) and none are read-end truncated.
    MotifCompositionCounts counts = makeCounts({ { 1, 120 }, { 2, 20 } }, 12);
    counts.motifPairs[{ 1, 1 }] = { 100, 12 };
    counts.motifPairs[{ 1, 2 }] = { 12, 12 };
    MotifReadRunEvidence ev;
    ev.totalReadsInGroup = 12;
    ev.totalSpanningReadsInGroup = 12;
    ev.maxRunPerRead = { 7, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6 };
    ev.spanningMaxRunPerRead = ev.maxRunPerRead;
    counts.readRunEvidence[1] = ev;

    Call call { { repeat("CAG", 25), repeat("CAG", 25) }, makeComposition({ "CAG", "CAA" }, counts),
                makeGenotype(3, { 25, 25 }, { { 25, 200 }, { 25, 200 } }) };
    call.readLength = 150;
    call.isFastPathCall = false;
    // Contradicted consensus drops lowestLps to 1; upper-tertile spanning rank (4th of 12) = 6;
    // capHi = max(locusK + 2, locusMax) = max(8, 7) = 8.
    EXPECT_EQ(estimate(call).at("CAG"), "6/6 1-8/1-8");

    // Non-contradicted consensus (single motif with gaps, no missing motif): lowestLps stays at 6.
    counts.motifs.erase(2);
    counts.motifPairs.erase({ 1, 2 });
    call.composition = makeComposition({ "CAG" }, counts);
    EXPECT_EQ(estimate(call).at("CAG"), "6/6 6-8/6-8");
}

TEST(LongestPureSegments, RawReadRunEvidenceDoesNotCapUnspannedSingleMotifExpansion)
{
    // Pure 70-unit CAG expansion (210 bp > 150 bp read length) with single motif and no spanning reads:
    // even if sequencing errors break IRRs at 30 units, raw reads must not cap the consensus LPS or upper bound.
    MotifCompositionCounts counts = makeCounts({ { 1, 300 } }, 10);
    counts.motifPairs[{ 1, 1 }] = { 290, 10 };
    MotifReadRunEvidence ev;
    ev.totalReadsInGroup = 10;
    ev.totalSpanningReadsInGroup = 0;
    ev.maxRunPerRead = { 32, 30, 30, 29, 28, 28, 27, 26, 25, 25 };
    ev.maxTruncatedRunPerRead = { 30, 28 };
    counts.readRunEvidence[1] = ev;

    Call call { { repeat("CAG", 70), repeat("CAG", 70) }, makeComposition({ "CAG" }, counts),
                makeGenotype(3, { 70, 70 }, { { 65, 95 }, { 65, 95 } }) };
    call.readLength = 150;
    call.isFastPathCall = false;
    EXPECT_EQ(estimate(call).at("CAG"), "70/70 70-95/70-95");
}

TEST(LongestPureSegments, RawReadRunEvidenceDoesNotCapWhenTopRunsAreReadEndCensored)
{
    // Pure 3-unit 38bp VNTR (114 bp): flanking reads only fit 2 complete units before reaching a read end
    // (majority of reads achieving run >= 2 are truncated, and spanning reads are not a majority), so raw reads
    // are censored and must not lower the consensus LPS of 3 down to 2.
    const string motif = "CAAACCCACATACACCACACACACCAAACACACAACCG";
    MotifCompositionCounts counts = makeCounts({ { 1, 24 } }, 10);
    counts.motifPairs[{ 1, 1 }] = { 12, 8 };
    counts.pairsIntoGap[1] = 2;
    MotifReadRunEvidence ev;
    ev.totalReadsInGroup = 10;
    ev.totalSpanningReadsInGroup = 1;
    ev.maxRunPerRead = { 2, 2, 2, 2, 2, 2, 1, 1, 1, 1 };
    ev.spanningMaxRunPerRead = { 2 };
    ev.maxTruncatedRunPerRead = { 2, 2, 2, 2, 1, 1 };
    counts.readRunEvidence[1] = ev;

    Call call { { repeat(motif, 3), repeat(motif, 3) }, makeComposition({ motif }, counts),
                makeGenotype(static_cast<int>(motif.size()), { 3, 3 }, { { 3, 4 }, { 3, 4 } }) };
    call.readLength = 150;
    call.isFastPathCall = false;
    EXPECT_EQ(estimate(call).at(motif), "3/3 3-4/3-4");
}

TEST(LongestPureSegments, FullGenotyperConsistentCallCapsAtCiUpperAndTightCiCapsAtGenotype)
{
    // Consistent single-motif call with wide CI (GT=8/8, CI=8-11) where raw spanning reads show 10 units:
    // LPS is allowed up to CI upper (10 <= 11), while a tight CI (8-8) caps LPS at Genotype (8).
    MotifCompositionCounts counts = makeCounts({ { 1, 100 } }, 10);
    counts.motifPairs[{ 1, 1 }] = { 90, 10 };
    MotifReadRunEvidence ev;
    ev.totalReadsInGroup = 10;
    ev.totalSpanningReadsInGroup = 10;
    ev.maxRunPerRead = { 10, 10, 10, 10, 10, 10, 10, 10, 10, 10 };
    ev.spanningMaxRunPerRead = ev.maxRunPerRead;
    counts.readRunEvidence[1] = ev;

    Call wideCiCall { { repeat("CAG", 8), repeat("CAG", 8) }, makeComposition({ "CAG" }, counts),
                      makeGenotype(3, { 8, 8 }, { { 8, 11 }, { 8, 11 } }) };
    wideCiCall.readLength = 150;
    wideCiCall.isFastPathCall = false;
    EXPECT_EQ(estimate(wideCiCall).at("CAG"), "10/10 8-11/8-11");

    Call tightCiCall { { repeat("CAG", 8), repeat("CAG", 8) }, makeComposition({ "CAG" }, counts),
                       makeGenotype(3, { 8, 8 }, { { 8, 8 }, { 8, 8 } }) };
    tightCiCall.readLength = 150;
    tightCiCall.isFastPathCall = false;
    EXPECT_EQ(estimate(tightCiCall).at("CAG"), "8/8 8-8/8-8");

    // Read-end-truncated consistent call: wide CI (20-30) allows raw-read lower bound (25) up to CI upper (capped at
    // 29 by counts/CI); tight CI (20-20) caps LPS at called allele size (20).
    MotifCompositionCounts truncCounts = makeCounts({ { 1, 200 }, { 2, 10 } }, 10);
    truncCounts.motifPairs[{ 1, 1 }] = { 180, 10 };
    truncCounts.motifPairs[{ 1, 2 }] = { 10, 10 };
    MotifReadRunEvidence truncEv;
    truncEv.totalReadsInGroup = 10;
    truncEv.totalSpanningReadsInGroup = 0;
    truncEv.maxRunPerRead = { 25, 25, 25, 25, 25, 25, 25, 25, 25, 25 };
    truncEv.maxTruncatedRunPerRead = truncEv.maxRunPerRead;
    truncCounts.readRunEvidence[1] = truncEv;

    const string interruptedConsensus = repeat("CAG", 10) + "CAA" + repeat("CAG", 9);
    Call truncWideCi { { interruptedConsensus, interruptedConsensus }, makeComposition({ "CAG", "CAA" }, truncCounts),
                       makeGenotype(3, { 20, 20 }, { { 20, 30 }, { 20, 30 } }) };
    truncWideCi.readLength = 150;
    truncWideCi.isFastPathCall = false;
    EXPECT_EQ(estimate(truncWideCi).at("CAG"), "25/25 10-29/10-29");

    Call truncTightCi { { interruptedConsensus, interruptedConsensus }, makeComposition({ "CAG", "CAA" }, truncCounts),
                        makeGenotype(3, { 20, 20 }, { { 20, 20 }, { 20, 20 } }) };
    truncTightCi.readLength = 150;
    truncTightCi.isFastPathCall = false;
    EXPECT_EQ(estimate(truncTightCi).at("CAG"), "20/20 10-20/10-20");

    // Read-end-truncated consistent call whose raw runs (40) exceed wide CI upper (30) is still capped at CI upper.
    truncCounts.readRunEvidence[1].maxRunPerRead = { 40, 40, 40, 40, 40, 40, 40, 40, 40, 40 };
    truncCounts.readRunEvidence[1].maxTruncatedRunPerRead = truncCounts.readRunEvidence[1].maxRunPerRead;
    Call truncExceedsCi { { interruptedConsensus, interruptedConsensus }, makeComposition({ "CAG", "CAA" }, truncCounts),
                          makeGenotype(3, { 20, 20 }, { { 20, 30 }, { 20, 30 } }) };
    truncExceedsCi.readLength = 150;
    truncExceedsCi.isFastPathCall = false;
    EXPECT_EQ(estimate(truncExceedsCi).at("CAG"), "30/30 10-30/10-30");
}

TEST(LongestPureSegments, FullGenotyperZeroCallWithZeroCiStillCapsLpsAtZero)
{
    // GT=0/0 with CI=0-0 (confidenceIntervalUpperEnd == 0): raw reads must not bypass the cap and raise LPS above 0.
    MotifCompositionCounts counts = makeCounts({ { 1, 8 }, { 2, 4 } }, 8);
    counts.motifPairs[{ 1, 1 }] = { 4, 4 };
    MotifReadRunEvidence ev;
    ev.totalReadsInGroup = 8;
    ev.totalSpanningReadsInGroup = 8;
    ev.maxRunPerRead = { 3, 3, 3, 3, 2, 2, 2, 2 };
    ev.spanningMaxRunPerRead = ev.maxRunPerRead;
    counts.readRunEvidence[1] = ev;

    Call call { { "", "" }, makeComposition({ "CAG", "CAA" }, counts),
                makeGenotype(3, { 0, 0 }, { { 0, 0 }, { 0, 0 } }) };
    call.readLength = 150;
    call.isFastPathCall = false;
    EXPECT_EQ(estimate(call).at("CAG"), "0/0 0-0/0-0");
}

TEST(LongestPureSegments, FullGenotyperIncompleteConsensusLeavesLongAlleleUncappedButCapsHetShortAllele)
{
    // Non-reference motif AAGGG is missing from both consensuses (hasIncompleteConsensus = true):
    // - On het call 10/15 (CI 10-12 / 15-18), Allele 1 (short allele) stays capped at Genotype (10),
    //   while Allele 2 (long allele) stays uncapped and reports the raw-read pure run (25).
    MotifCompositionCounts locusCounts = makeCounts({ { 1, 300 }, { 2, 100 } }, 12);
    MotifCompositionCounts al1Counts = makeCounts({ { 2, 100 }, { 1, 20 } }, 6);
    MotifCompositionCounts al2Counts = makeCounts({ { 1, 280 } }, 6);

    MotifReadRunEvidence aagggLocusEv;
    aagggLocusEv.totalReadsInGroup = 12;
    aagggLocusEv.totalSpanningReadsInGroup = 6;
    aagggLocusEv.maxRunPerRead = { 25, 25, 25, 25, 25, 25, 14, 14, 14, 14, 14, 14 };
    aagggLocusEv.spanningMaxRunPerRead = { 14, 14, 14, 14, 14, 14 };
    aagggLocusEv.maxTruncatedRunPerRead = { 25, 25, 25, 25, 25, 25 };
    locusCounts.readRunEvidence[1] = aagggLocusEv;

    MotifReadRunEvidence aagggAl1Ev;
    aagggAl1Ev.totalReadsInGroup = 6;
    aagggAl1Ev.totalSpanningReadsInGroup = 6;
    aagggAl1Ev.maxRunPerRead = { 14, 14, 14, 14, 14, 14 };
    aagggAl1Ev.spanningMaxRunPerRead = aagggAl1Ev.maxRunPerRead;
    al1Counts.readRunEvidence[1] = aagggAl1Ev;

    MotifReadRunEvidence aagggAl2Ev;
    aagggAl2Ev.totalReadsInGroup = 6;
    aagggAl2Ev.totalSpanningReadsInGroup = 0;
    aagggAl2Ev.maxRunPerRead = { 25, 25, 25, 25, 25, 25 };
    aagggAl2Ev.maxTruncatedRunPerRead = aagggAl2Ev.maxRunPerRead;
    al2Counts.readRunEvidence[1] = aagggAl2Ev;

    Call call { { repeat("AAAAG", 10), repeat("AAAAG", 15) },
                makeCompositionWithAlleleGroups({ "AAGGG", "AAAAG" }, locusCounts, al1Counts, al2Counts),
                makeGenotype(5, { 10, 15 }, { { 10, 12 }, { 15, 18 } }) };
    call.readLength = 150;
    call.isFastPathCall = false;
    EXPECT_EQ(estimate(call).at("AAGGG"), "10/25 0-10/0-25");

    // Also when Allele 1's runs are read-end-truncated, het short allele is still capped at Genotype (10).
    al1Counts.readRunEvidence[1].totalSpanningReadsInGroup = 0;
    al1Counts.readRunEvidence[1].spanningMaxRunPerRead.clear();
    al1Counts.readRunEvidence[1].maxTruncatedRunPerRead = { 14, 14, 14, 14, 14, 14 };
    Call truncHetCall { { repeat("AAAAG", 10), repeat("AAAAG", 15) },
                        makeCompositionWithAlleleGroups({ "AAGGG", "AAAAG" }, locusCounts, al1Counts, al2Counts),
                        makeGenotype(5, { 10, 15 }, { { 10, 12 }, { 15, 18 } }) };
    truncHetCall.readLength = 150;
    truncHetCall.isFastPathCall = false;
    EXPECT_EQ(estimate(truncHetCall).at("AAGGG"), "10/25 0-10/0-25");
}

TEST(LongestPureSegments, FullGenotyperReadsOfTheOtherAlleleDoNotCapAnAlleleWithoutReads)
{
    // Het 10/60 call: the short allele's 5 spanning reads and 1 other read are all the locus's reads, and the long
    // allele, whose consensus is unknown, has no reads of its own. Those reads must not cap its LPSRange at 10 + 2.
    MotifCompositionCounts locusCounts = makeCounts({ { 1, 56 } }, 6);
    MotifCompositionCounts al1Counts = makeCounts({ { 1, 50 } }, 5);
    MotifCompositionCounts al2Counts;

    MotifReadRunEvidence locusEv;
    locusEv.totalReadsInGroup = 6;
    locusEv.totalSpanningReadsInGroup = 5;
    locusEv.maxRunPerRead = { 10, 10, 10, 10, 10, 6 };
    locusEv.spanningMaxRunPerRead = { 10, 10, 10, 10, 10 };
    locusCounts.readRunEvidence[1] = locusEv;

    MotifReadRunEvidence al1Ev;
    al1Ev.totalReadsInGroup = 5;
    al1Ev.totalSpanningReadsInGroup = 5;
    al1Ev.maxRunPerRead = { 10, 10, 10, 10, 10 };
    al1Ev.spanningMaxRunPerRead = al1Ev.maxRunPerRead;
    al1Counts.readRunEvidence[1] = al1Ev;

    Call call { { repeat("CAG", 10), string(180, 'N') },
                makeCompositionWithAlleleGroups({ "CAG" }, locusCounts, al1Counts, al2Counts),
                makeGenotype(3, { 10, 60 }, { { 10, 10 }, { 50, 70 } }) };
    call.readLength = 150;
    call.isFastPathCall = false;
    EXPECT_EQ(estimate(call).at("CAG"), "10/. 10-10/0-70");
}

TEST(LongestPureSegments, FullGenotyperUnphasedHetAndEmptyShortAlleleAreStillCappedByLocusReads)
{
    // Unphased het 55/57 call (no allele blocks): locus reads all show short interrupted runs (max 7), so both
    // alleles' consensus LPS and LPSRangeHigh must still be capped by locusEv rather than inflating to the consensus.
    MotifCompositionCounts locusCounts = makeCounts({ { 1, 700 }, { 2, 100 } }, 20);
    locusCounts.motifPairs[{ 1, 1 }] = { 600, 20 };
    locusCounts.motifPairs[{ 1, 2 }] = { 100, 20 };
    MotifReadRunEvidence locusEv;
    locusEv.totalReadsInGroup = 20;
    locusEv.totalSpanningReadsInGroup = 6;
    locusEv.maxRunPerRead = std::vector<int>(20, 7);
    locusEv.spanningMaxRunPerRead = std::vector<int>(6, 7);
    locusCounts.readRunEvidence[1] = locusEv;

    Call unphasedCall { { repeat("AT", 34) + "GT" + repeat("AT", 20), repeat("AT", 36) + "GT" + repeat("AT", 20) },
                        makeComposition({ "AT", "GT" }, locusCounts),
                        makeGenotype(2, { 55, 57 }, { { 47, 66 }, { 55, 81 } }) };
    unphasedCall.readLength = 148;
    unphasedCall.isFastPathCall = false;
    EXPECT_EQ(estimate(unphasedCall).at("AT"), "7/7 7-9/7-9");

    // Phased het 40/50 call where Allele 1 (short allele) has no reads of its own while Allele 2 has 12 reads:
    // Allele 1's inflated consensus LPS (30) is still capped by locusEv (7).
    MotifCompositionCounts al1Counts;
    MotifCompositionCounts al2Counts = makeCounts({ { 1, 400 }, { 2, 60 } }, 12);
    al2Counts.motifPairs[{ 1, 1 }] = { 340, 12 };
    al2Counts.motifPairs[{ 1, 2 }] = { 60, 12 };
    MotifReadRunEvidence al2Ev;
    al2Ev.totalReadsInGroup = 12;
    al2Ev.totalSpanningReadsInGroup = 6;
    al2Ev.maxRunPerRead = std::vector<int>(12, 7);
    al2Ev.spanningMaxRunPerRead = std::vector<int>(6, 7);
    al2Counts.readRunEvidence[1] = al2Ev;

    Call emptyShortAllele { { repeat("AT", 30) + "GT" + repeat("AT", 9), repeat("AT", 7) + "GT" + repeat("AT", 7) },
                            makeCompositionWithAlleleGroups({ "AT", "GT" }, locusCounts, al1Counts, al2Counts),
                            makeGenotype(2, { 40, 50 }, { { 35, 50 }, { 45, 65 } }) };
    emptyShortAllele.readLength = 148;
    emptyShortAllele.isFastPathCall = false;
    EXPECT_EQ(estimate(emptyShortAllele).at("AT"), "7/7 7-9/6-9");
}

TEST(LongestPureSegments, FullGenotyperNonTruncatedIncompleteConsensusCapsAtCiUpper)
{
    // Incomplete consensus (motif AAGG missing from consensus) without >= 2 long read-end-truncated runs:
    // - With tight CI (9-9), LPS and LPSRangeHigh are capped at CI upper (9), whether 0 reads are truncated
    //   (non-truncated branch) or only 1 read is truncated (preventing contraction/adjacent-repeat blow-ups).
    MotifCompositionCounts counts = makeCounts({ { 1, 200 }, { 2, 100 } }, 12);
    MotifReadRunEvidence aaggEv;
    aaggEv.totalReadsInGroup = 12;
    aaggEv.totalSpanningReadsInGroup = 0;
    aaggEv.maxRunPerRead = { 21, 21, 20, 18, 18, 15, 15, 14, 13, 13, 12, 12 };
    counts.readRunEvidence[2] = aaggEv;

    Call tightCiNoTrunc { { repeat("AAGA", 9), repeat("AAGA", 9) }, makeComposition({ "AAGA", "AAGG" }, counts),
                          makeGenotype(4, { 9, 9 }, { { 9, 9 }, { 9, 9 } }) };
    tightCiNoTrunc.readLength = 150;
    tightCiNoTrunc.isFastPathCall = false;
    EXPECT_EQ(estimate(tightCiNoTrunc).at("AAGG"), "9/9 0-9/0-9");

    // With only 1 truncated read (nTruncAtRef == 1 < 2), tight CI still caps LPS at 9.
    counts.readRunEvidence[2].maxTruncatedRunPerRead = { 21 };
    Call tightCiOneTrunc { { repeat("AAGA", 9), repeat("AAGA", 9) }, makeComposition({ "AAGA", "AAGG" }, counts),
                           makeGenotype(4, { 9, 9 }, { { 9, 9 }, { 9, 9 } }) };
    tightCiOneTrunc.readLength = 150;
    tightCiOneTrunc.isFastPathCall = false;
    EXPECT_EQ(estimate(tightCiOneTrunc).at("AAGG"), "9/9 0-9/0-9");

    // With wide CI (9-30), LPS can still exceed Genotype (9) up to the raw-read estimate (21 <= CI upper 30).
    Call wideCiCall { { repeat("AAGA", 9), repeat("AAGA", 9) }, makeComposition({ "AAGA", "AAGG" }, counts),
                      makeGenotype(4, { 9, 9 }, { { 9, 30 }, { 9, 30 } }) };
    wideCiCall.readLength = 150;
    wideCiCall.isFastPathCall = false;
    EXPECT_EQ(estimate(wideCiCall).at("AAGG"), "21/21 0-21/0-21");
}

TEST(LongestPureSegments, FullGenotyperCiCapBypassRequiresThisMotifMissingAndAtLeastFiveUnits)
{
    // Motif TA IS present in the consensus (GT=10/10, CI=10-10); an unrelated minor motif TG missing from consensus
    // triggers allele-wide hasIncompleteConsensus, but MUST NOT allow TA to bypass its tight CI upper bound (10),
    // even when raw BWA reads carry long read-end-truncated TA runs (e.g., from a large reference contraction).
    MotifCompositionCounts counts = makeCounts({ { 1, 400 }, { 2, 20 } }, 20);
    MotifReadRunEvidence taEv;
    taEv.totalReadsInGroup = 20;
    taEv.totalSpanningReadsInGroup = 0;
    taEv.maxRunPerRead = std::vector<int>(20, 40);
    taEv.maxTruncatedRunPerRead = taEv.maxRunPerRead;
    counts.readRunEvidence[1] = taEv;

    Call consensusMotifCall { { repeat("TA", 10), repeat("TA", 10) }, makeComposition({ "TA", "TG" }, counts),
                              makeGenotype(2, { 10, 10 }, { { 10, 10 }, { 10, 10 } }) };
    consensusMotifCall.readLength = 148;
    consensusMotifCall.isFastPathCall = false;
    EXPECT_EQ(estimate(consensusMotifCall).at("TA"), "10/10 1-10/1-10");

    // A 29 bp VNTR motif missing from the consensus with only 3-4 read-end-truncated units (< 5) still exceeds
    // readLength / 2 in base pairs, but MUST NOT bypass its tight CI upper bound (2).
    const string refVntr = "TATATCATATATATCATATATATCATGTC";
    const string altVntr = "TATATCATATATATCATATATATCATGTA";
    MotifCompositionCounts vntrCounts = makeCounts({ { 1, 36 }, { 2, 7 } }, 22);
    MotifReadRunEvidence vntrEv;
    vntrEv.totalReadsInGroup = 22;
    vntrEv.totalSpanningReadsInGroup = 0;
    vntrEv.maxRunPerRead = std::vector<int>(22, 3);
    vntrEv.maxTruncatedRunPerRead = vntrEv.maxRunPerRead;
    vntrCounts.readRunEvidence[1] = vntrEv;

    Call vntrCall { { repeat(refVntr, 2), repeat(refVntr, 2) }, makeComposition({ altVntr, refVntr }, vntrCounts),
                    makeGenotype(29, { 2, 2 }, { { 1, 2 }, { 2, 2 } }) };
    vntrCall.readLength = 148;
    vntrCall.isFastPathCall = false;
    EXPECT_EQ(estimate(vntrCall).at(altVntr), "2/2 0-2/0-2");
}
