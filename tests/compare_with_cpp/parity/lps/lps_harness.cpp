// Differential harness for the Rust port (the longest pure segments, estimateLongestPureSegments).
//
// The C++ side writes the inputs once, as a text dump; the oracle (this program's "analyze" mode) and the Rust example
// crates/ehunter/examples/lps_parity.rs both run estimateLongestPureSegments on every record of the same dump and
// print canonical lines. run_lps_parity.sh compares only which calls are analyzed, by SHA-1, and counts the estimates
// that differ, since Rust computes them differently on purpose.
//
// Usage:
//   harness dump <catalog.json> <reference.fa> <reads.bam|cram>  > dump.txt
//       a record for every locus of the catalog without a RareRepeat (see hasRareRepeat in catalog_input.hh) at which
//       the oracle's own seeking-mode genotyping (genotypeLocusWithSeekingModeReads, consensus sequences on,
//       --output-motif-composition all-loci) estimates the longest pure segments: its consensus sequences, their read
//       support, the parts of the alleles missing from the consensus (interrupting indels), its genotype and confidence
//       intervals, the locus's mean read length, and the motif composition with the fields the JSON leaves out (pairs
//       into gap, the unincorporated-boundary-insertion flags and the read-run evidence, which C++ clears before it
//       keeps the composition): the composition is recomputed from the reads seeking mode collects (the oracle's own
//       collectCandidateReads, from sample/HtsSeekingSampleAnalysis.cpp, which seeking_collection.hh includes), split
//       as genotypeLocusWithSeekingModeReads splits them. Two checks of the dump (counts to stderr): the recomputed
//       composition, evidence aside, must equal the oracle's own, and the longest pure segments computed from the
//       record as read back must equal the oracle's own.
//   harness random <seed> <num_cases>  > dump.txt
//       pseudo-random calls (splitmix64): consensus sequences of mixed motif units with untrusted bases, Ns, partial
//       units and missing edge units, interrupting indels (valid or not), haploid and diploid genotypes with
//       confidence intervals, compositions with or without allele blocks, motif pairs, pairs into gap, boundary flags
//       and read-run evidence, read lengths, the fast-path flag, and some inputs of the wrong size
//   harness analyze <dump.txt>  > out.txt
//
// Dump format (tab-separated), one record per call:
//   L <id> <motif size> <number of alleles 1|2> <short allele> <short CI start> <short CI end> <long allele>
//     <long CI start> <long CI end> <read length> <is fast-path call 0|1>
//   A <consensus> <read support> <units missing at the left edge> <at the right edge> <of those, continuing the period
//     at the left edge> <at the right edge> <interrupting indels as leftmost:rightmost:deleted, comma-separated>
//     (one line per consensus sequence)
//   P <motifs, comma-separated> <has allele blocks 0|1>
//   g <group 0 locus|1 allele 1|2 allele 2> <id:occurrences:reads,...> <id-id:occurrences:reads,...>
//     <id:pairs into gap,...> <has unincorporated boundary insertions 0|1>                       (three lines)
//   e <group> <motif id> <reads in group> <spanning reads in group> <max runs> <spanning max runs> <truncated max runs>
//   E
//
// Output (analyze): for each record, as given and then with the fast-path flag flipped, "l <id> <fast-path flag>
// <number of motifs written>" and, per motif written, "s <motif> <LPS per allele, . when unknown, /-separated>
// <lowest-highest per allele, /-separated>".

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <boost/optional.hpp>

#include "spdlog/spdlog.h"

#include "core/Parameters.hh"
#include "core/ReadPairs.hh"
#include "io/LocusSpecDecoding.hh"
#include "locus/LocusSpecification.hh"
#include "locus/LongestPureSegments.hh"
#include "locus/MotifComposition.hh"
#include "sample/AnalyzerFinder.hh"

#include "motif_dump.hh"
#include "parity_common.hh"
#include "seeking_collection.hh"

using namespace ehunter;
using boost::optional;
using std::string;
using std::vector;

namespace
{

// ----------------------------------------------------------------------------------------------------------------
// Text helpers
// ----------------------------------------------------------------------------------------------------------------

// The non-empty items of a comma-separated list
vector<string> splitList(const string& text)
{
    vector<string> items;
    if (!text.empty())
    {
        items = split(text, ',');
    }
    return items;
}

vector<int> parseInts(const string& text)
{
    vector<int> values;
    for (const string& item : splitList(text))
    {
        values.push_back(std::stoi(item));
    }
    return values;
}

// ----------------------------------------------------------------------------------------------------------------
// Records
// ----------------------------------------------------------------------------------------------------------------

struct LpsRecord
{
    string id;
    int motifSize = 3;
    int numAlleles = 2;
    int shortAllele = 0;
    int shortCiStart = 0;
    int shortCiEnd = 0;
    int longAllele = 0;
    int longCiStart = 0;
    int longCiEnd = 0;
    int readLength = 150;
    bool isFastPathCall = false;
    vector<string> consensuses;
    vector<string> readSupport;
    vector<PartsOfAlleleMissingFromConsensus> partsMissing;
    MotifComposition composition;
};

void writeRecord(std::ostream& out, const LpsRecord& record)
{
    out << "L\t" << record.id << "\t" << record.motifSize << "\t" << record.numAlleles << "\t" << record.shortAllele
        << "\t" << record.shortCiStart << "\t" << record.shortCiEnd << "\t" << record.longAllele << "\t"
        << record.longCiStart << "\t" << record.longCiEnd << "\t" << record.readLength << "\t"
        << record.isFastPathCall << "\n";
    for (size_t index = 0; index != record.consensuses.size(); ++index)
    {
        const PartsOfAlleleMissingFromConsensus& parts = record.partsMissing.at(index);
        vector<string> indels;
        for (const InterruptingIndel& indel : parts.interruptingIndels)
        {
            indels.push_back(std::to_string(indel.leftmostPos) + ":" + std::to_string(indel.rightmostPos) + ":"
                + std::to_string(indel.deletedLength));
        }
        out << "A\t" << record.consensuses[index] << "\t" << record.readSupport.at(index) << "\t"
            << parts.unitsMissingAtTheLeftEdge << "\t" << parts.unitsMissingAtTheRightEdge << "\t"
            << parts.unitsMissingAtTheLeftEdgeThatContinueThePeriod << "\t"
            << parts.unitsMissingAtTheRightEdgeThatContinueThePeriod << "\t" << join(indels) << "\n";
    }
    const MotifComposition& composition = record.composition;
    out << "P\t" << join(composition.motifs) << "\t" << composition.hasAlleleBlocks << "\n";
    writeCounts(out, 0, composition.locus);
    writeCounts(out, 1, composition.allele1);
    writeCounts(out, 2, composition.allele2);
    writeEvidence(out, 0, composition.locus);
    writeEvidence(out, 1, composition.allele1);
    writeEvidence(out, 2, composition.allele2);
    out << "E\n";
}

MotifCompositionCounts& group(MotifComposition& composition, const string& groupIndex)
{
    return groupIndex == "0" ? composition.locus : (groupIndex == "1" ? composition.allele1 : composition.allele2);
}

// Reads the next record; false at the end of the dump
bool readRecord(std::istream& in, LpsRecord& record)
{
    record = LpsRecord();
    string line;
    while (std::getline(in, line))
    {
        const vector<string> fields = split(line, '\t');
        const string& kind = fields.at(0);
        if (kind == "L")
        {
            record.id = fields.at(1);
            record.motifSize = std::stoi(fields.at(2));
            record.numAlleles = std::stoi(fields.at(3));
            record.shortAllele = std::stoi(fields.at(4));
            record.shortCiStart = std::stoi(fields.at(5));
            record.shortCiEnd = std::stoi(fields.at(6));
            record.longAllele = std::stoi(fields.at(7));
            record.longCiStart = std::stoi(fields.at(8));
            record.longCiEnd = std::stoi(fields.at(9));
            record.readLength = std::stoi(fields.at(10));
            record.isFastPathCall = fields.at(11) == "1";
        }
        else if (kind == "A")
        {
            record.consensuses.push_back(fields.at(1));
            record.readSupport.push_back(fields.at(2));
            PartsOfAlleleMissingFromConsensus parts;
            parts.unitsMissingAtTheLeftEdge = std::stoi(fields.at(3));
            parts.unitsMissingAtTheRightEdge = std::stoi(fields.at(4));
            parts.unitsMissingAtTheLeftEdgeThatContinueThePeriod = std::stoi(fields.at(5));
            parts.unitsMissingAtTheRightEdgeThatContinueThePeriod = std::stoi(fields.at(6));
            for (const string& indel : splitList(fields.at(7)))
            {
                const vector<string> values = split(indel, ':');
                parts.interruptingIndels.push_back(
                    InterruptingIndel { std::stoi(values.at(0)), std::stoi(values.at(1)), std::stoi(values.at(2)) });
            }
            record.partsMissing.push_back(parts);
        }
        else if (kind == "P")
        {
            record.composition.motifs = splitList(fields.at(1));
            record.composition.hasAlleleBlocks = fields.at(2) == "1";
        }
        else if (kind == "g")
        {
            MotifCompositionCounts& counts = group(record.composition, fields.at(1));
            for (const string& item : splitList(fields.at(2)))
            {
                const vector<string> values = split(item, ':');
                counts.motifs[std::stoi(values.at(0))] = { std::stoi(values.at(1)), std::stoi(values.at(2)) };
            }
            for (const string& item : splitList(fields.at(3)))
            {
                const vector<string> values = split(item, ':');
                const vector<string> ids = split(values.at(0), '-');
                counts.motifPairs[{ std::stoi(ids.at(0)), std::stoi(ids.at(1)) }]
                    = { std::stoi(values.at(1)), std::stoi(values.at(2)) };
            }
            for (const string& item : splitList(fields.at(4)))
            {
                const vector<string> values = split(item, ':');
                counts.pairsIntoGap[std::stoi(values.at(0))] = std::stoi(values.at(1));
            }
            counts.hasUnincorporatedBoundaryInsertions = fields.at(5) == "1";
        }
        else if (kind == "e")
        {
            MotifReadRunEvidence& evidence
                = group(record.composition, fields.at(1)).readRunEvidence[std::stoi(fields.at(2))];
            evidence.totalReadsInGroup = std::stoi(fields.at(3));
            evidence.totalSpanningReadsInGroup = std::stoi(fields.at(4));
            evidence.maxRunPerRead = parseInts(fields.at(5));
            evidence.spanningMaxRunPerRead = parseInts(fields.at(6));
            evidence.maxTruncatedRunPerRead = parseInts(fields.at(7));
        }
        else if (kind == "E")
        {
            return true;
        }
    }
    return false;
}

RepeatGenotype genotypeOf(const LpsRecord& record)
{
    RepeatGenotype genotype = record.numAlleles == 1
        ? RepeatGenotype(record.motifSize, { record.shortAllele })
        : RepeatGenotype(record.motifSize, { record.shortAllele, record.longAllele });
    genotype.setShortAlleleSizeInUnitsCi(record.shortCiStart, record.shortCiEnd);
    genotype.setLongAlleleSizeInUnitsCi(record.longCiStart, record.longCiEnd);
    return genotype;
}

void printSegments(
    std::ostream& out, const string& id, bool isFastPathCall, const vector<MotifLongestPureSegments>& segments)
{
    out << "l\t" << id << "\t" << isFastPathCall << "\t" << segments.size() << "\n";
    for (const MotifLongestPureSegments& motifSegments : segments)
    {
        vector<string> lps, ranges;
        for (const AlleleLongestPureSegment& segment : motifSegments.alleles)
        {
            lps.push_back(segment.lps ? std::to_string(*segment.lps) : ".");
            ranges.push_back(std::to_string(segment.lowestLps) + "-" + std::to_string(segment.highestLps));
        }
        out << "s\t" << motifSegments.motif << "\t" << join(lps, "/") << "\t" << join(ranges, "/") << "\n";
    }
}

vector<MotifLongestPureSegments> estimate(const LpsRecord& record, bool isFastPathCall)
{
    return estimateLongestPureSegments(record.consensuses, record.readSupport, record.partsMissing,
        record.composition, genotypeOf(record), record.readLength, isFastPathCall);
}

int analyzeMode(const string& dumpPath)
{
    std::ifstream in(dumpPath);
    if (!in)
    {
        throw std::runtime_error("cannot open " + dumpPath);
    }
    LpsRecord record;
    while (readRecord(in, record))
    {
        for (const bool isFastPathCall : { record.isFastPathCall, !record.isFastPathCall })
        {
            printSegments(std::cout, record.id, isFastPathCall, estimate(record, isFastPathCall));
        }
    }
    return 0;
}

// ----------------------------------------------------------------------------------------------------------------
// dump mode: the oracle's own inputs at each locus genotyped in seeking mode
// ----------------------------------------------------------------------------------------------------------------

// The composition's counts as text, the read-run evidence left out
string countsText(const MotifComposition& composition)
{
    std::ostringstream out;
    out << join(composition.motifs) << "\t" << composition.hasAlleleBlocks << "\n";
    writeCounts(out, 0, composition.locus);
    writeCounts(out, 1, composition.allele1);
    writeCounts(out, 2, composition.allele2);
    return out.str();
}

int dumpMode(const string& catalogPath, const string& referencePath, const string& readsPath)
{
    const HeuristicParameters& heuristicParams = heuristics();
    SeekingInput input(
        catalogPath, referencePath, readsPath, heuristicParams, MotifCompositionMode::kAllLoci, true, false);

    size_t numLoci = 0, numEligible = 0, numGenotypingErrors = 0, numWithoutEstimate = 0, numRecords = 0,
           numCompositionMismatches = 0, numLpsMismatches = 0, numWithEvidence = 0, numWithIndels = 0,
           numWritten = 0;
    for (size_t locusOrdinal = 0; locusOrdinal != input.catalog.size(); ++locusOrdinal)
    {
        optional<LocusSpecification> spec
            = decodeLocusToGenotype(input.catalog[locusOrdinal], input.reference, heuristicParams);
        if (!spec)
        {
            continue;
        }
        ++numLoci;
        const VariantSpecification* variantSpec = motifCompositionVariant(*spec, input.typicalReadLength);
        if (variantSpec == nullptr)
        {
            continue;
        }
        ++numEligible;
        optional<LocusFindings> findings;
        try
        {
            // Consensus sequences on; the other REViewer outputs do not change them
            findings = input.genotype(makeSeekingAnalyzers(*spec, heuristicParams, true));
        }
        catch (const std::exception&)
        {
            ++numGenotypingErrors;
            continue;
        }
        const auto findingsIt = findings->findingsForEachVariant.find(variantSpec->id());
        const RepeatFindings* repeatFindings = findingsIt == findings->findingsForEachVariant.end()
            ? nullptr
            : dynamic_cast<const RepeatFindings*>(findingsIt->second.get());
        if (repeatFindings == nullptr || !repeatFindings->optionalGenotype()
            || repeatFindings->consensusSequences().empty() || !repeatFindings->motifComposition()
            || repeatFindings->motifComposition()->motifs.empty())
        {
            // addMotifComposition estimates nothing here; its LPS must be empty
            ++numWithoutEstimate;
            if (repeatFindings != nullptr && !repeatFindings->longestPureSegments().empty())
            {
                ++numLpsMismatches;
                std::fprintf(stderr, "check mismatch at %s: LPS without inputs\n", spec->locusId().c_str());
            }
            continue;
        }

        // The composition again, with the read-run evidence, from the reads seeking mode gives the analyzer
        auto analyzers = makeSeekingAnalyzers(*spec, heuristicParams, true);
        const AnalyzerFinder analyzerFinder(analyzers);
        const FullReadPairs readPairs = input.collectReads(analyzers, analyzerFinder);
        MotifCompositionLocus locus
            = motifCompositionLocus(*spec, *variantSpec, input.reference, findings->stats.meanFragLength());
        locus.knownMotifs = validateKnownMotifs(
            spec->knownMotifs(), static_cast<int>(locus.catalogMotif.size()), spec->locusId());
        const optional<MotifComposition> composition = computeMotifComposition(locus,
            heuristicParams.regionExtensionLength(), motifReadPairs(readPairs, analyzerFinder),
            repeatFindings->optionalGenotype(), false, /* offtargetReadPairs */ {}, true);
        if (!composition || countsText(*composition) != countsText(*repeatFindings->motifComposition()))
        {
            ++numCompositionMismatches;
            std::fprintf(stderr, "check mismatch at %s: composition\n", spec->locusId().c_str());
            continue;
        }

        const RepeatGenotype& genotype = *repeatFindings->optionalGenotype();
        LpsRecord record;
        record.id = spec->locusId();
        record.motifSize = genotype.repeatUnitLen();
        record.numAlleles = genotype.numAlleles();
        record.shortAllele = genotype.shortAlleleSizeInUnits();
        record.shortCiStart = genotype.shortAlleleSizeInUnitsCi().start();
        record.shortCiEnd = genotype.shortAlleleSizeInUnitsCi().end();
        record.longAllele = genotype.longAlleleSizeInUnits();
        record.longCiStart = genotype.longAlleleSizeInUnitsCi().start();
        record.longCiEnd = genotype.longAlleleSizeInUnitsCi().end();
        record.readLength = findings->stats.meanReadLength();
        record.isFastPathCall = repeatFindings->quickGenotype();
        record.consensuses = repeatFindings->consensusSequences();
        record.readSupport = repeatFindings->consensusReadSupport();
        record.partsMissing = repeatFindings->partsOfAllelesMissingFromConsensus();
        record.composition = *composition;
        std::ostringstream text;
        writeRecord(text, record);

        // The record as read back must give the oracle's own longest pure segments
        std::istringstream readBack(text.str());
        LpsRecord parsed;
        readRecord(readBack, parsed);
        std::ostringstream expected, observed;
        printSegments(expected, record.id, record.isFastPathCall, repeatFindings->longestPureSegments());
        printSegments(observed, record.id, record.isFastPathCall, estimate(parsed, parsed.isFastPathCall));
        if (expected.str() != observed.str())
        {
            ++numLpsMismatches;
            std::fprintf(stderr, "check mismatch at %s: LPS\n", record.id.c_str());
        }
        std::cout << text.str();
        ++numRecords;
        numWithEvidence += !composition->locus.readRunEvidence.empty();
        for (const PartsOfAlleleMissingFromConsensus& parts : record.partsMissing)
        {
            numWithIndels += !parts.interruptingIndels.empty();
        }
        numWritten += repeatFindings->longestPureSegments().size();
    }
    std::fprintf(stderr,
        "dump: %zu loci, %zu eligible, %zu genotyping errors, %zu without an estimate, %zu records (%zu with read-run "
        "evidence, %zu alleles with interrupting indels, %zu motifs written); check: %zu composition and %zu LPS "
        "mismatches\n",
        numLoci, numEligible, numGenotypingErrors, numWithoutEstimate, numRecords, numWithEvidence, numWithIndels,
        numWritten, numCompositionMismatches, numLpsMismatches);
    return numCompositionMismatches == 0 && numLpsMismatches == 0 ? 0 : 3;
}

// ----------------------------------------------------------------------------------------------------------------
// random mode
// ----------------------------------------------------------------------------------------------------------------

// Pure runs of a motif in reads, sorted descending (non-zero, as MotifComposition keeps them), and subsets of them
MotifReadRunEvidence randomEvidence(Rng& rng, int typicalRun)
{
    MotifReadRunEvidence evidence;
    evidence.totalReadsInGroup = rng.chance(0.08) ? 0 : rng.int32(1, 30);
    evidence.totalSpanningReadsInGroup = rng.int32(0, evidence.totalReadsInGroup);
    const int numRuns = rng.int32(0, evidence.totalReadsInGroup);
    for (int index = 0; index != numRuns; ++index)
    {
        const int run = std::max(1, typicalRun + rng.int32(-3, 3) - (rng.chance(0.3) ? rng.int32(0, typicalRun) : 0));
        evidence.maxRunPerRead.push_back(run);
        if (rng.chance(0.5))
        {
            evidence.spanningMaxRunPerRead.push_back(run);
        }
        if (rng.chance(0.4))
        {
            evidence.maxTruncatedRunPerRead.push_back(run);
        }
    }
    for (vector<int>* runs :
         { &evidence.maxRunPerRead, &evidence.spanningMaxRunPerRead, &evidence.maxTruncatedRunPerRead })
    {
        std::sort(runs->begin(), runs->end(), std::greater<int>());
    }
    return evidence;
}

MotifCompositionCounts randomCounts(Rng& rng, int numMotifs, int alleleUnits, bool withEvidence)
{
    MotifCompositionCounts counts;
    if (rng.chance(0.1))
    {
        return counts;
    }
    const int scale = rng.int32(1, 20);
    for (int id = 1; id <= numMotifs; ++id)
    {
        if (id == 1 ? rng.chance(0.9) : rng.chance(0.6))
        {
            const int occurrences = id == 1 ? rng.int32(1, std::max(1, alleleUnits) * scale) : rng.int32(1, 40);
            counts.motifs[id] = { occurrences, rng.int32(1, 40) };
        }
    }
    for (const auto& first : counts.motifs)
    {
        for (const auto& second : counts.motifs)
        {
            if (rng.chance(0.5))
            {
                counts.motifPairs[{ first.first, second.first }]
                    = { rng.int32(1, std::max(1, first.second.first)), rng.int32(1, 30) };
            }
        }
        if (rng.chance(0.4))
        {
            counts.pairsIntoGap[first.first] = rng.int32(0, 60);
        }
    }
    counts.hasUnincorporatedBoundaryInsertions = rng.chance(0.1);
    if (withEvidence)
    {
        for (const auto& idAndCounts : counts.motifs)
        {
            if (rng.chance(0.8))
            {
                counts.readRunEvidence[idAndCounts.first]
                    = randomEvidence(rng, idAndCounts.first == 1 ? std::max(1, alleleUnits) : rng.int32(1, 6));
            }
        }
    }
    return counts;
}

// A consensus of `units` repeat units, mostly of the first motif, with interruptions, partial units at either end
// and its read support
std::pair<string, string> randomConsensus(Rng& rng, const vector<string>& motifs, int motifSize, int units)
{
    string consensus;
    if (rng.chance(0.15))
    {
        consensus += rng.bases(rng.int32(1, motifSize - 1 > 0 ? motifSize - 1 : 1));
    }
    const double interruptionRate = rng.chance(0.5) ? 0.0 : rng.unif() * 0.3;
    for (int unit = 0; unit < units; ++unit)
    {
        if (rng.chance(interruptionRate))
        {
            const string& motif = motifs[rng.int32(0, static_cast<int>(motifs.size()) - 1)];
            consensus += motif.size() == static_cast<size_t>(motifSize) ? motif : rng.bases(motifSize);
        }
        else if (rng.chance(interruptionRate / 3))
        {
            string mutated = motifs[0];
            mutated[rng.int32(0, motifSize - 1)] = rng.base();
            consensus += mutated;
        }
        else
        {
            consensus += motifs[0];
        }
    }
    if (rng.chance(0.15))
    {
        consensus += rng.bases(rng.int32(1, motifSize));
    }
    if (rng.chance(0.05))
    {
        consensus = string(consensus.size(), 'N');
    }
    else if (rng.chance(0.2) && !consensus.empty())
    {
        const int start = rng.int32(0, static_cast<int>(consensus.size()) - 1);
        const int length = rng.int32(1, static_cast<int>(consensus.size()) - start);
        std::fill(consensus.begin() + start, consensus.begin() + start + length, 'N');
    }
    string support;
    const int supportKind = rng.int32(0, 3);
    for (size_t position = 0; position != consensus.size(); ++position)
    {
        char digit = '9';
        if (consensus[position] == 'N')
        {
            digit = '0';
        }
        else if (supportKind == 1)
        {
            digit = static_cast<char>('0' + rng.int32(0, 9));
        }
        else if (supportKind == 2)
        {
            digit = rng.chance(0.15) ? static_cast<char>('0' + rng.int32(0, 1)) : '9';
        }
        else if (supportKind == 3)
        {
            const size_t middle = consensus.size() / 2;
            const size_t distance = position > middle ? position - middle : middle - position;
            digit = distance < consensus.size() / 4 ? '1' : '5';
        }
        support += digit;
    }
    return { consensus, support };
}

PartsOfAlleleMissingFromConsensus randomPartsMissing(Rng& rng, int consensusLength, bool isFastPathCall)
{
    PartsOfAlleleMissingFromConsensus parts;
    if (isFastPathCall ? rng.chance(0.4) : rng.chance(0.05))
    {
        parts.unitsMissingAtTheLeftEdge = rng.chance(0.5) ? rng.int32(1, 5) : 0;
        parts.unitsMissingAtTheRightEdge = rng.chance(0.6) ? rng.int32(1, 5) : 0;
        parts.unitsMissingAtTheLeftEdgeThatContinueThePeriod = rng.int32(0, parts.unitsMissingAtTheLeftEdge);
        parts.unitsMissingAtTheRightEdgeThatContinueThePeriod = rng.int32(0, parts.unitsMissingAtTheRightEdge);
    }
    if (!isFastPathCall || rng.chance(0.1))
    {
        const int numIndels = rng.chance(0.6) ? 0 : rng.int32(1, 3);
        for (int index = 0; index != numIndels; ++index)
        {
            InterruptingIndel indel;
            indel.deletedLength = rng.chance(0.5) ? 0 : rng.int32(1, 4);
            indel.leftmostPos = rng.int32(-1, consensusLength + 1);
            indel.rightmostPos = indel.leftmostPos + indel.deletedLength + rng.int32(0, 6);
            if (rng.chance(0.1))
            {
                indel.deletedLength = -1;
            }
            parts.interruptingIndels.push_back(indel);
        }
        std::sort(parts.interruptingIndels.begin(), parts.interruptingIndels.end());
    }
    return parts;
}

LpsRecord randomRecord(Rng& rng, size_t caseIndex)
{
    LpsRecord record;
    record.id = "case" + std::to_string(caseIndex);
    record.motifSize = rng.chance(0.1) ? rng.int32(7, 30) : rng.int32(2, 6);
    record.isFastPathCall = rng.chance(0.5);
    record.readLength = rng.chance(0.05) ? rng.int32(0, 20) : rng.int32(60, 250);

    // Motifs: the main one, then one-base variants, rotations and new ones, rarely one of another length
    vector<string> motifs { rng.bases(record.motifSize) };
    const int numMotifs = rng.int32(1, 5);
    while (static_cast<int>(motifs.size()) < numMotifs)
    {
        string motif;
        const int kind = rng.int32(0, 3);
        if (kind == 0)
        {
            motif = motifs[0];
            motif[rng.int32(0, record.motifSize - 1)] = rng.base();
        }
        else if (kind == 1)
        {
            const int shift = rng.int32(1, record.motifSize - 1);
            motif = motifs[0].substr(shift) + motifs[0].substr(0, shift);
        }
        else if (kind == 2 || !rng.chance(0.2))
        {
            motif = rng.bases(record.motifSize);
        }
        else
        {
            motif = rng.bases(record.motifSize + 1);
        }
        if (std::find(motifs.begin(), motifs.end(), motif) == motifs.end())
        {
            motifs.push_back(motif);
        }
    }
    if (rng.chance(0.3))
    {
        std::swap(motifs[0], motifs[rng.int32(0, static_cast<int>(motifs.size()) - 1)]);
    }

    // The genotype, short allele first, with confidence intervals around the sizes
    record.numAlleles = rng.chance(0.2) ? 1 : 2;
    const int maxUnits = rng.chance(0.2) ? 150 : 40;
    int shortAllele = rng.int32(0, maxUnits);
    int longAllele = rng.chance(0.3) ? shortAllele : rng.int32(0, maxUnits);
    if (longAllele < shortAllele)
    {
        std::swap(shortAllele, longAllele);
    }
    if (record.numAlleles == 1)
    {
        longAllele = shortAllele;
    }
    record.shortAllele = shortAllele;
    record.longAllele = longAllele;
    record.shortCiStart = std::max(0, shortAllele - (rng.chance(0.5) ? 0 : rng.int32(0, 10)));
    record.shortCiEnd = shortAllele + (rng.chance(0.5) ? 0 : rng.int32(0, 30));
    record.longCiStart = std::max(0, longAllele - (rng.chance(0.5) ? 0 : rng.int32(0, 10)));
    record.longCiEnd = longAllele + (rng.chance(0.5) ? 0 : rng.int32(0, 60));
    if (record.numAlleles == 1)
    {
        record.shortCiStart = record.longCiStart;
        record.shortCiEnd = record.longCiEnd;
    }

    // Consensus sequences: the allele's size, or a tract of another length (fast path); the same for both alleles of
    // some homozygous calls
    const bool sameConsensus = record.numAlleles == 2 && shortAllele == longAllele && rng.chance(0.6);
    for (int allele = 0; allele != record.numAlleles; ++allele)
    {
        if (allele == 1 && sameConsensus)
        {
            record.consensuses.push_back(record.consensuses[0]);
            record.readSupport.push_back(record.readSupport[0]);
            record.partsMissing.push_back(record.partsMissing[0]);
            continue;
        }
        const int alleleUnits = allele == 0 ? shortAllele : longAllele;
        const int units = rng.chance(0.25) ? std::max(0, alleleUnits + rng.int32(-4, 4)) : alleleUnits;
        const auto consensusAndSupport = randomConsensus(rng, motifs, record.motifSize, units);
        record.consensuses.push_back(consensusAndSupport.first);
        record.readSupport.push_back(consensusAndSupport.second);
        record.partsMissing.push_back(randomPartsMissing(
            rng, static_cast<int>(consensusAndSupport.first.size()), record.isFastPathCall));
    }
    // Rarely, inputs of the wrong size
    if (rng.chance(0.02))
    {
        record.consensuses.pop_back();
        record.readSupport.pop_back();
        record.partsMissing.pop_back();
    }
    else if (rng.chance(0.02) && !record.readSupport[0].empty())
    {
        record.readSupport[0].pop_back();
    }

    // The composition
    MotifComposition& composition = record.composition;
    composition.motifs = motifs;
    const bool withEvidence = !record.isFastPathCall && rng.chance(0.8);
    composition.locus = randomCounts(rng, numMotifs, longAllele, withEvidence);
    if (record.numAlleles == 2 && rng.chance(0.5))
    {
        composition.hasAlleleBlocks = true;
        composition.allele1 = randomCounts(rng, numMotifs, shortAllele, withEvidence);
        composition.allele2 = randomCounts(rng, numMotifs, longAllele, withEvidence);
    }
    return record;
}

int randomMode(uint64_t seed, size_t numCases)
{
    Rng rng(seed);
    for (size_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        writeRecord(std::cout, randomRecord(rng, caseIndex));
    }
    return 0;
}

} // namespace

int main(int argc, char** argv)
{
    spdlog::set_level(spdlog::level::err);
    try
    {
        const string mode = argc > 1 ? argv[1] : "";
        if (mode == "analyze" && argc == 3)
        {
            return analyzeMode(argv[2]);
        }
        if (mode == "dump" && argc == 5)
        {
            return dumpMode(argv[2], argv[3], argv[4]);
        }
        if (mode == "random" && argc == 4)
        {
            return randomMode(std::stoull(argv[2]), std::stoul(argv[3]));
        }
        std::cerr << "usage: harness dump|random|analyze ...\n";
        return 2;
    }
    catch (const std::exception& e)
    {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
}
