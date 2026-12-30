// Code shared by the motif harnesses motif/motif_harness.cpp and lps/lps_harness.cpp: text helpers, the records of a
// motif composition's counts and read-run evidence, and the inputs of computeMotifComposition at a locus, taken as
// genotypeLocusWithSeekingModeReads and addMotifComposition take them.
#pragma once

#include <algorithm>
#include <cstdint>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

#include "core/Read.hh"
#include "core/ReadPairs.hh"
#include "core/Reference.hh"
#include "locus/LocusSpecification.hh"
#include "locus/MotifComposition.hh"
#include "sample/AnalyzerFinder.hh"

#include "seeking_collection.hh"

// The fields of the text, empty ones included (parity_dump.hh's splitTabs leaves out an empty last field)
inline std::vector<std::string> split(const std::string& text, char separator)
{
    std::vector<std::string> fields;
    size_t start = 0;
    while (true)
    {
        const size_t end = text.find(separator, start);
        fields.push_back(text.substr(start, end == std::string::npos ? std::string::npos : end - start));
        if (end == std::string::npos)
        {
            return fields;
        }
        start = end + 1;
    }
}

template <typename T> std::string join(const std::vector<T>& values, const char* separator = ",")
{
    std::ostringstream out;
    for (size_t index = 0; index != values.size(); ++index)
    {
        out << (index ? separator : "") << values[index];
    }
    return out.str();
}

// The g line of a group (0 locus, 1 allele 1, 2 allele 2): its counts of motifs, motif pairs and pairs into a gap
inline void writeCounts(std::ostream& out, int group, const ehunter::MotifCompositionCounts& counts)
{
    std::vector<std::string> motifs, pairs, gaps;
    for (const auto& idAndCounts : counts.motifs)
    {
        motifs.push_back(std::to_string(idAndCounts.first) + ":" + std::to_string(idAndCounts.second.first) + ":"
            + std::to_string(idAndCounts.second.second));
    }
    for (const auto& pairAndCounts : counts.motifPairs)
    {
        pairs.push_back(std::to_string(pairAndCounts.first.first) + "-" + std::to_string(pairAndCounts.first.second)
            + ":" + std::to_string(pairAndCounts.second.first) + ":" + std::to_string(pairAndCounts.second.second));
    }
    for (const auto& idAndCount : counts.pairsIntoGap)
    {
        gaps.push_back(std::to_string(idAndCount.first) + ":" + std::to_string(idAndCount.second));
    }
    out << "g\t" << group << "\t" << join(motifs) << "\t" << join(pairs) << "\t" << join(gaps) << "\t"
        << counts.hasUnincorporatedBoundaryInsertions << "\n";
}

// The e lines of a group, one per motif with read-run evidence
inline void writeEvidence(std::ostream& out, int group, const ehunter::MotifCompositionCounts& counts)
{
    for (const auto& idAndEvidence : counts.readRunEvidence)
    {
        const ehunter::MotifReadRunEvidence& evidence = idAndEvidence.second;
        out << "e\t" << group << "\t" << idAndEvidence.first << "\t" << evidence.totalReadsInGroup << "\t"
            << evidence.totalSpanningReadsInGroup << "\t" << join(evidence.maxRunPerRead) << "\t"
            << join(evidence.spanningMaxRunPerRead) << "\t" << join(evidence.maxTruncatedRunPerRead) << "\n";
    }
}

// The repeat variant addMotifComposition computes a composition for, or nullptr
// (HtsLowMemStreamingHelpers.cpp:1466-1489)
inline const ehunter::VariantSpecification*
motifCompositionVariant(const ehunter::LocusSpecification& spec, int typicalReadLength)
{
    const ehunter::VariantSpecification* repeatVariantSpec = nullptr;
    for (const ehunter::VariantSpecification& variantSpec : spec.variantSpecs())
    {
        if (variantSpec.classification().type == ehunter::VariantType::kRepeat)
        {
            if (repeatVariantSpec != nullptr)
            {
                return nullptr;
            }
            repeatVariantSpec = &variantSpec;
        }
    }
    if (repeatVariantSpec == nullptr)
    {
        return nullptr;
    }
    const std::string& motif = spec.regionGraph().nodeSeq(repeatVariantSpec->nodes().front());
    return ehunter::isEligibleForMotifComposition(static_cast<int>(motif.size()), typicalReadLength)
        ? repeatVariantSpec
        : nullptr;
}

// The locus of a composition, with 30-base flanks (shorter ones at a contig end) and without KnownMotifs
inline ehunter::MotifCompositionLocus motifCompositionLocus(
    const ehunter::LocusSpecification& spec, const ehunter::VariantSpecification& variantSpec,
    ehunter::Reference& reference, int meanFragmentLength)
{
    using ehunter::GenomicRegion;
    ehunter::MotifCompositionLocus locus;
    locus.contigIndex = variantSpec.referenceLocus().contigIndex();
    locus.locusStart = variantSpec.referenceLocus().start();
    locus.locusEnd = variantSpec.referenceLocus().end();
    locus.catalogMotif = spec.regionGraph().nodeSeq(variantSpec.nodes().front());
    locus.referenceRepeatSequence = reference.getSequence(variantSpec.referenceLocus());
    const int64_t contigSize = reference.contigInfo().getContigSize(locus.contigIndex);
    locus.leftFlankSequence = reference.getSequence(
        GenomicRegion(locus.contigIndex, std::max<int64_t>(0, locus.locusStart - 30), locus.locusStart));
    locus.rightFlankSequence = reference.getSequence(
        GenomicRegion(locus.contigIndex, locus.locusEnd, std::min<int64_t>(contigSize, locus.locusEnd + 30)));
    locus.meanFragmentLength = meanFragmentLength;
    return locus;
}

// The read pairs a composition is computed from: those the analyzer is given
inline std::vector<const ehunter::FullReadPair*>
motifReadPairs(const ehunter::FullReadPairs& readPairs, const ehunter::AnalyzerFinder& analyzerFinder)
{
    std::vector<const ehunter::FullReadPair*> pairs;
    for (const auto& fragmentIdAndReadPair : readPairs)
    {
        const ehunter::FullReadPair& readPair = fragmentIdAndReadPair.second;
        if (ehunter::findRegionTypeGivenToAnalyzer(analyzerFinder, readPair) == ehunter::locus::RegionType::kTarget)
        {
            pairs.push_back(&readPair);
        }
    }
    return pairs;
}
