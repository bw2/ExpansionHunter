//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Egor Dolzhenko <edolzhenko@illumina.com>
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
//

#include "io/JsonWriter.hh"

#include <sstream>
#include <vector>

#include <boost/algorithm/string/join.hpp>
#include <boost/optional.hpp>

#include "app/Version.hh"
#include "core/Common.hh"
#include "core/ReadSupportCalculator.hh"
#include "genotype_quality/GenotypeQualityAnnotator.hh"

namespace ehunter
{

using std::map;
using std::string;
using Json = nlohmann::json;
using boost::optional;
using std::to_string;
using std::vector;

// Round double to 3 decimal places for cleaner JSON output
static double round3(double value)
{
    return std::round(value * 1000.0) / 1000.0;
}

std::ostream& operator<<(std::ostream& out, JsonWriter& jsonWriter)
{
    jsonWriter.write(out);
    return out;
}

Json buildRunInfoRecord(
    AnalysisMode analysisMode, OptimizedStreamingGenotypingApproach genotypingApproach, int threadCount,
    const std::string& commandLine, const gq::GenotypeQualityModel* qualityModel)
{
    Json runInfoRecord;
    runInfoRecord["Source"] = kSourceUrl;
    runInfoRecord["ProgramVersion"] = kVersionNumber;
    runInfoRecord["Version"] = kCommitSha;
    runInfoRecord["AnalysisMode"] = analysisModeToString(analysisMode);
    if (analysisMode == AnalysisMode::kOptimizedStreaming)
    {
        // --genotyping-approach changes what optimized-streaming does at every locus (only-full writes no
        // QuickGenotype fields), so the approach is recorded next to the mode.
        runInfoRecord["GenotypingApproach"] = optimizedStreamingGenotypingApproachToString(genotypingApproach);
    }
    runInfoRecord["Threads"] = threadCount;
    runInfoRecord["CommandLine"] = commandLine;
    if (qualityModel)
    {
        runInfoRecord["GenotypeQualityModelVersion"] = qualityModel->version;
    }
    return runInfoRecord;
}

Json buildRunStatsRecord(std::time_t startedEpoch, bool completedNormally)
{
    Json runStatsRecord;
    runStatsRecord["Started"] = formatLocalTimestamp(startedEpoch);
    if (completedNormally)
    {
        const std::time_t completedEpoch = currentEpochSeconds();
        runStatsRecord["Completed"] = formatLocalTimestamp(completedEpoch);
        runStatsRecord["Runtime"] = formatRuntime(completedEpoch - startedEpoch);
    }
    runStatsRecord["PeakRssMemoryMb"] = peakRssMemoryMB();
    return runStatsRecord;
}

std::string formatAsTopLevelValue(const Json& record)
{
    const std::string json = record.dump(2);
    std::string indented;
    indented.reserve(json.size() + json.size() / 8);
    for (const char character : json)
    {
        indented += character;
        if (character == '\n')
        {
            indented += "  ";
        }
    }
    return indented;
}

Json buildLocusRecord(
    const ReferenceContigInfo& contigInfo, const LocusSpecification& locusSpec, const LocusFindings& locusFindings,
    bool copyCatalogFields, const gq::GenotypeQualityModel* qualityModel)
{
    Json locusRecord;

    // Copy extra annotation fields from input catalog first (if enabled),
    // so computed values take precedence in case of field name collisions
    if (copyCatalogFields && locusSpec.extraFields().has_value())
    {
        const nlohmann::json& extraFields = locusSpec.extraFields().value();
        for (auto it = extraFields.begin(); it != extraFields.end(); ++it)
        {
            locusRecord[it.key()] = it.value();
        }
    }

    locusRecord["LocusId"] = locusSpec.locusId();
    // One value for both the emitted field and the model's `coverage` feature, so the number
    // the model sees at inference is exactly the one the training parquets were built from.
    const double locusCoverage = std::round(locusFindings.stats.depth() * 100) / 100.0;
    locusRecord["Coverage"] = locusCoverage;
    locusRecord["ReadLength"] = locusFindings.stats.meanReadLength();
    locusRecord["FragmentLength"] = locusFindings.stats.meanFragLength();
    locusRecord["AlleleCount"] = static_cast<int>(locusFindings.stats.alleleCount());

    Json variantRecords;
    for (const auto& variantIdAndFindings : locusFindings.findingsForEachVariant)
    {
        const string& variantId = variantIdAndFindings.first;
        const VariantSpecification& variantSpec = locusSpec.getVariantSpecById(variantId);

        VariantJsonWriter variantWriter(contigInfo, locusSpec, variantSpec, qualityModel, locusCoverage);
        variantIdAndFindings.second->accept(&variantWriter);
        variantRecords[variantId] = variantWriter.record();
    }

    if (!variantRecords.empty())
    {
        locusRecord["Variants"] = variantRecords;
    }
    if (locusFindings.repeatAllelePhasing)
    {
        locusRecord["RepeatAllelePhasing"] = encodeRepeatAllelePhasing(*locusFindings.repeatAllelePhasing);
    }
    if (locusFindings.compressedReadViz)
    {
        locusRecord["CompressedReadViz"] = *locusFindings.compressedReadViz;
    }
    if (locusFindings.compressedReadVizWithOfftargetReads)
    {
        locusRecord["CompressedReadVizWithOfftargetReads"] = *locusFindings.compressedReadVizWithOfftargetReads;
    }
    return locusRecord;
}

JsonWriter::JsonWriter(
    const SampleParameters& sampleParams, const ReferenceContigInfo& contigInfo, const RegionCatalog& regionCatalog,
    const SampleFindings& sampleFindings, bool copyCatalogFields, const gq::GenotypeQualityModel* qualityModel,
    std::time_t startedEpoch, int threadCount, AnalysisMode analysisMode, const std::string& commandLine)
    : sampleParams_(sampleParams)
    , contigInfo_(contigInfo)
    , regionCatalog_(regionCatalog)
    , sampleFindings_(sampleFindings)
    , copyCatalogFields_(copyCatalogFields)
    , qualityModel_(qualityModel)
    , startedEpoch_(startedEpoch)
    , threadCount_(threadCount)
    , analysisMode_(analysisMode)
    , commandLine_(commandLine)
{
}

void JsonWriter::write(std::ostream& out)
{
    Json sampleParametersRecord;
    sampleParametersRecord["SampleId"] = sampleParams_.id();
    sampleParametersRecord["Sex"] = streamToString(sampleParams_.sex());

    Json resultsRecord;
    const unsigned locusCount(sampleFindings_.size());
    for (unsigned locusIndex(0); locusIndex < locusCount; ++locusIndex)
    {
        const LocusSpecification& locusSpec = regionCatalog_[locusIndex];
        resultsRecord[locusSpec.locusId()] = buildLocusRecord(
            contigInfo_, locusSpec, sampleFindings_[locusIndex], copyCatalogFields_, qualityModel_);
    }

    // Written field by field because a nlohmann::json object sorts its keys, which would put LocusResults first.
    // This writer only runs in seeking and streaming modes, so the genotyping approach is not written.
    const Json runInfoRecord = buildRunInfoRecord(
        analysisMode_, OptimizedStreamingGenotypingApproach::kAuto, threadCount_, commandLine_, qualityModel_);
    out << "{\n  \"SampleParameters\": " << formatAsTopLevelValue(sampleParametersRecord);
    out << ",\n  \"RunInfo\": " << formatAsTopLevelValue(runInfoRecord);
    if (!resultsRecord.empty())
    {
        out << ",\n  \"LocusResults\": " << formatAsTopLevelValue(resultsRecord);
    }
    out << ",\n  \"RunStats\": " << formatAsTopLevelValue(buildRunStatsRecord(startedEpoch_, true)) << "\n}"
        << std::endl;
}

Json encodeRepeatAllelePhasing(const RepeatAllelePhasing& phasing)
{
    Json phasingRecord;
    Json haplotypeRecords = Json::array();
    for (const auto& repeatSizeByVariantId : phasing.repeatSizeByVariantIdOnEachHaplotype)
    {
        haplotypeRecords.push_back(repeatSizeByVariantId);
    }
    phasingRecord["RepeatSizesOnEachHaplotype"] = haplotypeRecords;
    phasingRecord["NumberOfPossiblePairings"] = phasing.numberOfPossiblePairings;

    // With a single possible pairing there is nothing to compare against
    if (phasing.numberOfPossiblePairings > 1)
    {
        phasingRecord["FragmentsSupportingChosenPairingOverNextBest"]
            = phasing.fragmentsSupportingChosenPairingOverNextBest;
        phasingRecord["FragmentsSupportingNextBestPairingOverChosen"]
            = phasing.fragmentsSupportingNextBestPairingOverChosen;
        phasingRecord["ChosenPairingIsTiedWithNextBest"] = phasing.chosenPairingIsTiedWithNextBest;
    }

    return phasingRecord;
}

static string encodeGenotype(const RepeatGenotype& genotype)
{
    string encoding = std::to_string(genotype.shortAlleleSizeInUnits());

    if (genotype.numAlleles() == 2)
    {
        encoding = encoding + "/" + std::to_string(genotype.longAlleleSizeInUnits());
    }

    return encoding;
}

// Motif and motif-pair counts of one group of reads, keyed "<id>:<motif>" and "[<id>][<id>]", with values written
// as {"count": <occurrences>, "reads": <reads>}. A group with no counted motif is written as {}.
static Json encodeMotifCompositionCounts(const MotifCompositionCounts& counts, const vector<string>& motifs)
{
    if (counts.motifs.empty())
    {
        return Json::object();
    }
    auto encodeCounts = [](const std::pair<int, int>& occurrencesAndReads) {
        Json value;
        value["count"] = occurrencesAndReads.first;
        value["reads"] = occurrencesAndReads.second;
        return value;
    };
    Json motifCounts = Json::object();
    for (const auto& idAndCounts : counts.motifs)
    {
        motifCounts[to_string(idAndCounts.first) + ":" + motifs[idAndCounts.first - 1]] = encodeCounts(idAndCounts.second);
    }
    Json pairCounts = Json::object();
    for (const auto& pairAndCounts : counts.motifPairs)
    {
        const auto& ids = pairAndCounts.first;
        pairCounts["[" + to_string(ids.first) + "][" + to_string(ids.second) + "]"] = encodeCounts(pairAndCounts.second);
    }
    Json record;
    record["Motifs"] = motifCounts;
    record["MotifPairs"] = pairCounts;
    return record;
}

// The FlankingVariants record: one entry per repeat allele, shorter allele first. Each variant is written as a
// gnomAD-style "<contig>-<1-based position>-<REF>-<ALT>" string. HaplotypeRegion is null when no flank position is
// covered by enough of the allele's reads.
static Json encodeFlankingVariants(
    const ReferenceContigInfo& contigInfo, int32_t contigIndex, const vector<AlleleFlankingVariants>& alleles)
{
    const string& contigName = contigInfo.getContigName(contigIndex);
    Json alleleRecords = Json::array();
    for (const auto& allele : alleles)
    {
        Json variantRecords = Json::array();
        for (const auto& counts : allele.variants)
        {
            Json variantRecord;
            variantRecord["Variant"] = contigName + "-" + to_string(counts.variant.position + 1) + "-"
                + counts.variant.refAllele + "-" + counts.variant.altAllele;
            variantRecord["RefReads"] = counts.refReads;
            variantRecord["AltReads"] = counts.altReads;
            variantRecords.push_back(variantRecord);
        }

        Json alleleRecord;
        alleleRecord["AlleleSize"] = allele.alleleSize;
        alleleRecord["HaplotypeRegion"]
            = allele.haplotypeRegion ? Json(encode(contigInfo, *allele.haplotypeRegion)) : Json(nullptr);
        alleleRecord["Variants"] = variantRecords;
        alleleRecords.push_back(alleleRecord);
    }
    return alleleRecords;
}

void VariantJsonWriter::visit(const RepeatFindings* repeatFindingsPtr)
{
    assert(variantSpec_.classification().type == VariantType::kRepeat);

    const RepeatFindings& repeatFindings = *repeatFindingsPtr;

    record_.clear();
    record_["VariantId"] = variantSpec_.id();
    record_["ReferenceRegion"] = encode(contigInfo_, variantSpec_.referenceLocus());
    record_["VariantType"] = streamToString(variantSpec_.classification().type);
    record_["VariantSubtype"] = streamToString(variantSpec_.classification().subtype);

    const auto repeatNodeId = variantSpec_.nodes().front();
    const auto& repeatUnit = locusSpec_.regionGraph().nodeSeq(repeatNodeId);
    record_["RepeatUnit"] = repeatUnit;

    // Fraction of the reference repeat-region bases matching a perfect consecutive repeat sequence of the motif.
    // Omitted when not computed (sentinel -1.0).
    if (variantSpec_.referenceRepeatPurity() >= 0.0)
    {
        record_["ReferenceRepeatPurity"] = round3(variantSpec_.referenceRepeatPurity());
    }

    record_["CountsOfSpanningReads"] = streamToString(repeatFindings.countsOfSpanningReads());
    record_["CountsOfFlankingReads"] = streamToString(repeatFindings.countsOfFlankingReads());
    record_["CountsOfInrepeatReads"] = streamToString(repeatFindings.countsOfInrepeatReads());

    // Only output CountsOfHighQualityUnambiguousReads when allele quality metrics were computed
    const auto& hqUnambiguousCounts = repeatFindings.countsOfHighQualityUnambiguousReads();
    if (!hqUnambiguousCounts.getElementsWithNonzeroCounts().empty())
    {
        record_["CountsOfHighQualityUnambiguousReads"] = streamToString(hqUnambiguousCounts);
    }

    if (repeatFindings.optionalGenotype())
    {
        record_["Genotype"] = encodeGenotype(*repeatFindings.optionalGenotype());
        record_["GenotypeConfidenceInterval"] = streamToString(*repeatFindings.optionalGenotype());
    }

    // Only emitted where off-target region discovery ran (see locus/OfftargetRegionDiscovery.hh)
    if (repeatFindings.genotypeWithOfftargetReads())
    {
        record_["GenotypeWithOfftargetReads"] = encodeGenotype(*repeatFindings.genotypeWithOfftargetReads());
        record_["GenotypeConfidenceIntervalWithOfftargetReads"]
            = streamToString(*repeatFindings.genotypeWithOfftargetReads());
    }
    if (repeatFindings.countOfDiscoveredOfftargetReadPairs())
    {
        record_["CountOfOfftargetReadPairs"] = *repeatFindings.countOfDiscoveredOfftargetReadPairs();
    }

    // Only emitted for fast-path (optimized-streaming) genotypes, so full-genotyper output is unchanged.
    if (repeatFindings.quickGenotype())
    {
        record_["QuickGenotype"] = true;
    }

    // Only emitted for loci whose read set was reservoir-sampled because it exceeded the --max-depth cap.
    if (repeatFindings.reservoirSampling())
    {
        record_["ReservoirSampling"] = true;
    }

    // Only emitted under --output-genotype-timing (full-genotyped and fast-path loci); off by default to keep output deterministic.
    if (repeatFindings.genotypingTimeMillis())
    {
        record_["GenotypingTimeMillis"] = round3(*repeatFindings.genotypingTimeMillis());
    }

    const auto rfc1Status(repeatFindings.getRFC1Status());
    if (rfc1Status)
    {
        nlohmann::json rfc1Results;
        rfc1Results["Call"] = label(rfc1Status->call);
        rfc1Results["Description"] = rfc1Status->description;
        record_["RFC1MotifAnalysis"] = rfc1Results;
    }

    // Output AlleleQualityMetrics if present
    const auto alleleQualityMetrics = repeatFindings.alleleQualityMetrics();
    if (alleleQualityMetrics && alleleQualityMetrics->hasMetrics)
    {
        nlohmann::json metricsRecord;
        metricsRecord["VariantId"] = alleleQualityMetrics->variantId;

        nlohmann::json allelesArray = nlohmann::json::array();
        for (const auto& allele : alleleQualityMetrics->alleles)
        {
            nlohmann::json alleleRecord;
            alleleRecord["AlleleNumber"] = allele.alleleNumber;
            alleleRecord["AlleleSize"] = allele.alleleSize;
            alleleRecord["Depth"] = round3(allele.depth);
            // QD and the flank-normalized depths are not computed on the fast path, so omit them there
            // rather than emit a misleading 0.
            if (!repeatFindings.quickGenotype())
            {
                alleleRecord["QD"] = round3(allele.qd);
            }
            alleleRecord["MeanInsertedBasesWithinRepeats"] = round3(allele.meanInsertedBasesWithinRepeats);
            alleleRecord["MeanDeletedBasesWithinRepeats"] = round3(allele.meanDeletedBasesWithinRepeats);
            // Fraction of repeat-region read bases matching the motif; omitted when not computed (-1.0).
            if (allele.readRepeatPurity >= 0.0)
            {
                alleleRecord["ReadRepeatPurity"] = round3(allele.readRepeatPurity);
            }
            alleleRecord["StrandBiasBinomialPhred"] = round3(allele.strandBiasBinomialPhred);
            if (!repeatFindings.quickGenotype())
            {
                alleleRecord["LeftFlankNormalizedDepth"] = round3(allele.leftFlankNormalizedDepth);
                alleleRecord["RightFlankNormalizedDepth"] = round3(allele.rightFlankNormalizedDepth);
            }
            alleleRecord["HighQualityUnambiguousReads"] = allele.highQualityUnambiguousReads;
            alleleRecord["ConfidenceIntervalDividedByAlleleSize"] = round3(allele.confidenceIntervalDividedByAlleleSize);

            // Genotype-quality model predictions (only when a model is loaded and the genotype is present).
            // Not generated for a RareRepeat at a locus that specifies OfftargetRegions, the only kind of variant whose
            // genotype counts in-repeat read pairs from those regions: the model was trained without such variants,
            // and there it labeled known pathogenic expansions as too long and predicted corrections that shrink them
            // below the pathogenic range.
            const bool genotypeCountsOfftargetReads
                = variantSpec_.classification().subtype == VariantSubtype::kRareRepeat
                && !locusSpec_.offtargetReadExtractionRegions().empty();
            if (qualityModel_ != nullptr && repeatFindings.optionalGenotype() && !genotypeCountsOfftargetReads)
            {
                const RepeatGenotype& genotype = *repeatFindings.optionalGenotype();
                const int alleleRank = allele.alleleNumber - 1;
                const NumericInterval ci = (alleleRank <= 0) ? genotype.shortAlleleSizeInUnitsCi()
                                                             : genotype.longAlleleSizeInUnitsCi();
                const int numDistinctAlleles
                    = gq::numDistinctAllelesOf(genotype.isHomozygous(), genotype.numAlleles());
                const int otherAlleleSize = (genotype.numAlleles() >= 2)
                    ? ((alleleRank <= 0) ? genotype.longAlleleSizeInUnits() : genotype.shortAlleleSizeInUnits())
                    : -1;
                // Designated initializers: the trailing members are two adjacent doubles followed by
                // two adjacent ints, so a positional list would let a swapped pair compile silently
                // and feed the model the wrong feature.
                const gq::LocusFeatureContext ctx{
                    .motifSize = static_cast<int>(repeatUnit.length()),
                    .refSizeBp = static_cast<int>(variantSpec_.referenceLocus().length()),
                    .spanningReads = repeatFindings.countsOfSpanningReads(),
                    .flankingReads = repeatFindings.countsOfFlankingReads(),
                    .hqUnambiguousReads = repeatFindings.countsOfHighQualityUnambiguousReads(),
                    .referenceRepeatPurity = variantSpec_.referenceRepeatPurity(),
                    .coverage = locusCoverage_,
                    .numAlleles = genotype.numAlleles(),
                    .numDistinctAlleles = numDistinctAlleles,
                    .inrepeatReads = &repeatFindings.countsOfInrepeatReads(),
                    .otherAlleleSize = otherAlleleSize};
                const gq::AllelePrediction pred = gq::predictAllele(
                    *qualityModel_, repeatFindings.quickGenotype(), ctx, alleleRank, allele.alleleSize, ci.start(),
                    ci.end(), allele);
                // The length correction is meant only for calls the model doubts (pOk < 0.5, see
                // docs/07_AlleleQualityMetrics.md): its head is trained on such calls alone, and applied to a
                // confident call it mostly moves a correct size away from the truth. predictAllele already
                // returns a factor of 1 wherever the written (3-decimal) pOk is 0.5 or more, so dividing every
                // AlleleSize by it follows that rule.
                alleleRecord["PredictedLengthCorrectionFactor"] = round3(pred.lengthCorrectionFactor);
                alleleRecord["pOk"] = round3(pred.pOk);
                alleleRecord["pTooShort"] = round3(pred.pTooShort);
                alleleRecord["pTooLong"] = round3(pred.pTooLong);
            }

            allelesArray.push_back(alleleRecord);
        }
        metricsRecord["Alleles"] = allelesArray;
        record_["AlleleQualityMetrics"] = metricsRecord;
    }

    // Output ConsensusSequences and related statistics if present
    const auto& consensusSequences = repeatFindings.consensusSequences();
    if (!consensusSequences.empty())
    {
        nlohmann::json consensusArray = nlohmann::json::array();
        for (const auto& seq : consensusSequences)
        {
            consensusArray.push_back(seq);
        }
        record_["ConsensusSequences"] = consensusArray;

        // Output ConsensusSequencesReadSupport if available
        const auto& consensusReadSupport = repeatFindings.consensusReadSupport();
        if (!consensusReadSupport.empty())
        {
            nlohmann::json supportArray = nlohmann::json::array();
            for (const auto& support : consensusReadSupport)
            {
                supportArray.push_back(support);
            }
            record_["ConsensusSequencesReadSupport"] = supportArray;
        }
    }

    // Only emitted under --output-motif-composition.
    const auto& motifComposition = repeatFindings.motifComposition();
    if (motifComposition)
    {
        Json motifCompositionRecord = encodeMotifCompositionCounts(motifComposition->locus, motifComposition->motifs);
        if (motifComposition->hasAlleleBlocks)
        {
            motifCompositionRecord["Allele1"]
                = encodeMotifCompositionCounts(motifComposition->allele1, motifComposition->motifs);
            motifCompositionRecord["Allele2"]
                = encodeMotifCompositionCounts(motifComposition->allele2, motifComposition->motifs);
        }
        record_["MotifComposition"] = motifCompositionRecord;
    }

    // Written where both the motif composition and the consensus sequences are computed. Each value holds one entry
    // per allele, separated by "/" in the order of the Genotype field, with "." for an unknown LPS.
    const auto& longestPureSegments = repeatFindings.longestPureSegments();
    if (!longestPureSegments.empty())
    {
        Json longestPureSegmentsRecord = Json::object();
        for (const MotifLongestPureSegments& motifSegments : longestPureSegments)
        {
            string lps;
            string lpsRange;
            for (const AlleleLongestPureSegment& segment : motifSegments.alleles)
            {
                const string separator = lps.empty() ? "" : "/";
                lps += separator + (segment.lps ? to_string(*segment.lps) : ".");
                lpsRange += separator + to_string(segment.lowestLps) + "-" + to_string(segment.highestLps);
            }
            Json motifRecord;
            motifRecord["LPS"] = lps;
            motifRecord["LPSRange"] = lpsRange;
            longestPureSegmentsRecord[motifSegments.motif] = motifRecord;
        }
        record_["LongestPureSegments"] = longestPureSegmentsRecord;
    }

    // Only emitted under --output-flanking-variants.
    const auto& flankingVariants = repeatFindings.flankingVariants();
    if (flankingVariants)
    {
        record_["FlankingVariants"]
            = encodeFlankingVariants(contigInfo_, variantSpec_.referenceLocus().contigIndex(), *flankingVariants);
    }
}

void VariantJsonWriter::visit(const SmallVariantFindings* smallVariantFindingsPtr)
{
    const SmallVariantFindings& findings = *smallVariantFindingsPtr;
    record_.clear();
    record_["VariantId"] = variantSpec_.id();
    record_["VariantType"] = streamToString(variantSpec_.classification().type);
    record_["VariantSubtype"] = streamToString(variantSpec_.classification().subtype);
    record_["ReferenceRegion"] = encode(contigInfo_, variantSpec_.referenceLocus());
    record_["CountOfRefReads"] = findings.numRefReads();
    record_["CountOfAltReads"] = findings.numAltReads();
    record_["StatusOfRefAllele"] = streamToString(findings.refAllelePresenceStatus().status);
    record_["LogLikelihoodRefAllelePresent"] = streamToString(findings.refAllelePresenceStatus().logLikelihoodRatio);
    record_["StatusOfAltAllele"] = streamToString(findings.altAllelePresenceStatus().status);
    record_["LogLikelihoodAltAllelePresent"] = streamToString(findings.altAllelePresenceStatus().logLikelihoodRatio);
    if (findings.optionalGenotype())
    {
        record_["Genotype"] = streamToString(*findings.optionalGenotype());
    }
}

}
