// Differential check of the Rust port (the genotype-quality features, the annotator and the JSON writer's
// genotype-quality fields) against the C++ oracle library.
//
// Modes:
//   seeking <catalog> <reference> <reads> <sex> <out_prefix> <json_fields_out>
//       Genotypes every catalog locus without a RareRepeat with the oracle's seeking-mode pipeline (as
//       app/ExpansionHunter.cpp does, REViewer outputs on, plots off) and writes to stdout a case dump of every repeat
//       variant: the inputs the genotype-quality annotation reads, floats as bit patterns. Also writes to
//       <json_fields_out> the GQ fields that the oracle's buildLocusRecord writes for each allele of the real locus,
//       which must equal those `eval` writes from the dump (so the dump holds everything the annotation reads).
//   random <seed> <num_cases>
//       Writes pseudo-random cases (splitmix64) in the same format to stdout.
//   eval <dump>
//       For every case and every allele of its AlleleQualityMetrics: the regime, the canonical feature vector, the model
//       input vector and the prediction of the embedded model (as bit patterns, NaN as "nan"), the same under the Quick
//       regime for a full-genotyper call, and, if the metrics are those of the genotype's alleles, the four GQ fields
//       buildLocusRecord writes (or "absent").
//
// Dump format (tab-separated): "V locus_id variant_id quick motif ref_start ref_end purity depth num_alleles
// [size ci_start ci_end]... spanning flanking inrepeat hq aqm_state num_aqm_alleles", tables as "size:count,..." ("-"
// when empty), aqm_state 0 (none), 1 (hasMetrics false) or 2; then per AQM allele "A allele_number allele_size depth qd
// inserted deleted read_purity strand_bias left_flank right_flank hq_reads". Floats are 16 hex digits of their bits.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/CountTable.hh"
#include "core/Parameters.hh"
#include "core/Reference.hh"
#include "core/ReferenceContigInfo.hh"
#include "genotype_quality/GenotypeQualityAnnotator.hh"
#include "genotype_quality/GenotypeQualityFeatures.hh"
#include "genotype_quality/GenotypeQualityModel.hh"
#include "genotyping/RepeatGenotype.hh"
#include "io/BamletWriter.hh"
#include "io/CatalogLoading.hh"
#include "io/GraphBlueprint.hh"
#include "io/JsonWriter.hh"
#include "io/ParameterLoading.hh"
#include "io/RegionGraph.hh"
#include "io/SampleStats.hh"
#include "locus/LocusFindings.hh"
#include "locus/LocusSpecification.hh"
#include "locus/VariantFindings.hh"
#include "sample/HtsLowMemStreamingSampleAnalysis.hh"
#include "sample/HtsSeekingSampleAnalysis.hh"
#include "spdlog/spdlog.h"

#include "catalog_input.hh"
#include "parity_dump.hh"

using namespace ehunter;
using std::string;
using std::vector;

namespace
{

string hexOrNan(double value) { return std::isnan(value) ? "nan" : hexBits(value); }

CountTable decodeTable(const string& text)
{
    CountTable table;
    if (text == "-")
    {
        return table;
    }
    std::istringstream in(text);
    string item;
    while (std::getline(in, item, ','))
    {
        const auto colon = item.find(':');
        table.setCountOf(std::stoi(item.substr(0, colon)), std::stoi(item.substr(colon + 1)));
    }
    return table;
}

// ---- seeking mode ------------------------------------------------------------------------------------------------

// The read-length filter of app/ExpansionHunter.cpp:96-142 (a static function there)
void filterLociByReadLength(LocusDescriptionCatalog& catalog, int typicalReadLength)
{
    if (typicalReadLength <= 0)
    {
        return;
    }
    const auto isTooLarge = [typicalReadLength](const LocusDescription& locus) {
        if (locus.locusWithoutFlanksEnd() - locus.locusWithoutFlanksStart() > 2 * static_cast<int64_t>(typicalReadLength))
        {
            return true;
        }
        size_t largestMotifLength = 0;
        try
        {
            for (const auto& feature : decodeFeaturesFromRegex(locus.locusStructure()))
            {
                if (feature.type == GraphBlueprintFeatureType::kSkippableRepeat
                    || feature.type == GraphBlueprintFeatureType::kUnskippableRepeat)
                {
                    largestMotifLength = std::max(largestMotifLength, feature.sequences.front().length());
                }
            }
        }
        catch (const std::exception&)
        {
            return false;
        }
        return 2 * largestMotifLength > static_cast<size_t>(typicalReadLength);
    };
    catalog.erase(std::remove_if(catalog.begin(), catalog.end(), isTooLarge), catalog.end());
}

// Whether the metrics are those of the distinct alleles of the genotype, the shorter one first. The Rust version writes
// each allele's metrics with its size in the genotype, so only these are compared; not all random cases have them.
bool areMetricsOfGenotype(const vector<AlleleMetrics>& alleles, const boost::optional<RepeatGenotype>& genotype)
{
    if (!genotype || alleles.size() != (genotype->numAlleles() == 1 || genotype->isHomozygous() ? 1 : 2))
    {
        return false;
    }
    for (size_t index = 0; index != alleles.size(); ++index)
    {
        const int size = index == 0 ? genotype->shortAlleleSizeInUnits() : genotype->longAlleleSizeInUnits();
        if (alleles[index].alleleNumber != static_cast<int>(index) + 1 || alleles[index].alleleSize != size)
        {
            return false;
        }
    }
    return true;
}

void writeAlleleFields(std::ostream& out, const string& locusId, const string& variantId, const nlohmann::json& record)
{
    if (!record.contains("AlleleQualityMetrics"))
    {
        return;
    }
    // At a locus with several repeats, C++ can list the longer allele first
    auto alleles = record["AlleleQualityMetrics"]["Alleles"];
    std::stable_sort(alleles.begin(), alleles.end(), [](const auto& first, const auto& second) {
        return first["AlleleNumber"].template get<int>() < second["AlleleNumber"].template get<int>();
    });
    for (const auto& allele : alleles)
    {
        out << "J\t" << locusId << "\t" << variantId << "\t" << allele["AlleleSize"].dump();
        for (const char* key : { "PredictedLengthCorrectionFactor", "pOk", "pTooShort", "pTooLong" })
        {
            out << "\t" << key << "=" << (allele.contains(key) ? allele[key].dump() : string("absent"));
        }
        out << "\n";
    }
}

int seekingMode(const vector<string>& args)
{
    const string sex = args[3];
    vector<string> argStrings = { "ExpansionHunter", "--catalog", args[0], "--reference", args[1], "--reads", args[2],
        "--sex", sex, "--output-prefix", args[4], "--disable-all-plots", "--log-level", "error" };
    vector<char*> argv;
    for (auto& arg : argStrings)
    {
        argv.push_back(arg.data());
    }
    const auto optionalParams = tryLoadingProgramParameters(static_cast<int>(argv.size()), argv.data());
    const ProgramParameters& params = *optionalParams;
    const InputPaths& inputPaths = params.inputPaths();
    FastaReference reference(inputPaths.reference(), extractReferenceContigInfo(inputPaths.htsFile()));
    LocusDescriptionCatalog descriptions = loadLocusDescriptions(params, reference);
    const int typicalReadLength = probeTypicalReadLength(inputPaths);
    filterLociByReadLength(descriptions, typicalReadLength);
    RegionCatalog catalog = convertLocusDescriptionsToLocusSpecs(descriptions, params.heuristics(), reference);
    std::erase_if(catalog, hasRareRepeat);
    for (auto& locusSpec : catalog)
    {
        locusSpec.setPlotPolicy(PlotPolicy::kNone);
    }
    const SampleFindings sampleFindings = htsSeekingSampleAnalysis(
        params, params.heuristics(), catalog, std::make_shared<BamletWriter>(), reference.contigInfo(),
        typicalReadLength);

    std::ofstream jsonFieldsOut(args[5]);
    for (size_t index = 0; index != catalog.size(); ++index)
    {
        const LocusSpecification& locusSpec = catalog[index];
        const LocusFindings& locusFindings = sampleFindings[index];
        const nlohmann::json locusRecord = buildLocusRecord(
            reference.contigInfo(), locusSpec, locusFindings, false, params.genotypeQualityModel().get());
        std::map<string, const RepeatFindings*> repeats;
        for (const auto& idAndFindings : locusFindings.findingsForEachVariant)
        {
            if (const auto* repeatFindings = dynamic_cast<const RepeatFindings*>(idAndFindings.second.get()))
            {
                repeats[idAndFindings.first] = repeatFindings;
            }
        }
        for (const auto& idAndFindings : repeats)
        {
            const string& variantId = idAndFindings.first;
            const RepeatFindings& findings = *idAndFindings.second;
            const VariantSpecification& variantSpec = locusSpec.getVariantSpecById(variantId);
            std::cout << "V\t" << locusSpec.locusId() << "\t" << variantId << "\t" << findings.quickGenotype()
                      << "\t" << locusSpec.regionGraph().nodeSeq(variantSpec.nodes().front()) << "\t"
                      << variantSpec.referenceLocus().start() << "\t" << variantSpec.referenceLocus().end() << "\t"
                      << hexOrNan(variantSpec.referenceRepeatPurity()) << "\t" << hexOrNan(locusFindings.stats.depth());
            const auto& genotype = findings.optionalGenotype();
            std::cout << "\t" << (genotype ? genotype->numAlleles() : 0);
            if (genotype)
            {
                const auto writeAllele = [&](int size, const NumericInterval& ci) {
                    std::cout << "\t" << size << "\t" << ci.start() << "\t" << ci.end();
                };
                writeAllele(genotype->shortAlleleSizeInUnits(), genotype->shortAlleleSizeInUnitsCi());
                if (genotype->numAlleles() == 2)
                {
                    writeAllele(genotype->longAlleleSizeInUnits(), genotype->longAlleleSizeInUnitsCi());
                }
            }
            const auto metrics = findings.alleleQualityMetrics();
            std::cout << "\t" << encodeCounts(findings.countsOfSpanningReads()) << "\t"
                      << encodeCounts(findings.countsOfFlankingReads()) << "\t"
                      << encodeCounts(findings.countsOfInrepeatReads()) << "\t"
                      << encodeCounts(findings.countsOfHighQualityUnambiguousReads()) << "\t"
                      << (metrics ? (metrics->hasMetrics ? 2 : 1) : 0) << "\t" << (metrics ? metrics->alleles.size() : 0)
                      << "\n";
            if (metrics)
            {
                auto alleles = metrics->alleles;
                std::stable_sort(alleles.begin(), alleles.end(), [](const auto& first, const auto& second) {
                    return first.alleleNumber < second.alleleNumber;
                });
                for (const AlleleMetrics& allele : alleles)
                {
                    std::cout << "A\t" << allele.alleleNumber << "\t" << allele.alleleSize << "\t"
                              << hexOrNan(allele.depth) << "\t" << hexOrNan(allele.qd) << "\t"
                              << hexOrNan(allele.meanInsertedBasesWithinRepeats) << "\t"
                              << hexOrNan(allele.meanDeletedBasesWithinRepeats) << "\t"
                              << hexOrNan(allele.readRepeatPurity) << "\t" << hexOrNan(allele.strandBiasBinomialPhred)
                              << "\t" << hexOrNan(allele.leftFlankNormalizedDepth) << "\t"
                              << hexOrNan(allele.rightFlankNormalizedDepth) << "\t"
                              << allele.highQualityUnambiguousReads << "\n";
                }
            }
            writeAlleleFields(jsonFieldsOut, locusSpec.locusId(), variantId, locusRecord["Variants"][variantId]);
        }
    }
    return 0;
}

// ---- random mode -------------------------------------------------------------------------------------------------

// A double in [0, scale) with a fractional part; sometimes a 3- or 2-decimal value or one half a unit away from such a
// value (the rounding boundaries), sometimes exactly 0
double randomReal(Rng& rng, double scale)
{
    const int kind = static_cast<int>(rng.integer(0, 9));
    const double unit = rng.unif() * scale;
    if (kind == 0)
    {
        return 0.0;
    }
    if (kind == 1)
    {
        return std::round(unit * 1000.0) / 1000.0;
    }
    if (kind == 2)
    {
        return std::round(unit * 1000.0) / 1000.0 + 0.0005;
    }
    if (kind == 3)
    {
        return std::round(unit * 100.0) / 100.0 + 0.005;
    }
    return unit;
}

string randomTable(Rng& rng, const vector<int>& near, int maxEntries)
{
    CountTable table;
    const int numEntries = static_cast<int>(rng.integer(0, maxEntries));
    for (int entry = 0; entry != numEntries; ++entry)
    {
        const int center = rng.pick(near);
        const int size = static_cast<int>(std::max<int64_t>(0, center + rng.integer(-3, 3)));
        table.setCountOf(size, static_cast<int>(rng.integer(1, 40)));
    }
    return encodeCounts(table);
}

int randomMode(uint64_t seed, int numCases)
{
    Rng rng(seed);
    for (int caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        const int motifLength = static_cast<int>(rng.percent(80) ? rng.integer(1, 6) : rng.integer(7, 30));
        const string motif = rng.bases(motifLength);
        const int64_t refStart = rng.integer(1000, 100000);
        const int64_t refSize = rng.percent(5) ? 0 : motifLength * rng.integer(1, 60) + rng.integer(0, motifLength - 1);
        const double purity = rng.percent(20) ? -1.0 : (rng.percent(20) ? 1.0 : randomReal(rng, 1.0));
        const double depth = rng.percent(5) ? 0.0 : (rng.percent(3) ? 0.004 : randomReal(rng, 200.0));
        const bool quick = rng.percent(30);
        std::cout << "V\tR" << caseIndex << "\tR" << caseIndex << "_v\t" << quick << "\t" << motif << "\t" << refStart
                  << "\t" << refStart + refSize << "\t" << hexOrNan(purity) << "\t" << hexOrNan(depth);

        const int numAlleles = rng.percent(10) ? 0 : (rng.percent(30) ? 1 : 2);
        vector<int> sizes;
        if (numAlleles > 0)
        {
            const int first = static_cast<int>(rng.percent(10) ? rng.integer(0, 3) : rng.integer(0, 200));
            sizes.push_back(first);
            if (numAlleles == 2)
            {
                sizes.push_back(rng.percent(30) ? first : first + static_cast<int>(rng.integer(0, 150)));
            }
        }
        std::cout << "\t" << numAlleles;
        for (const int size : sizes)
        {
            const int ciStart = static_cast<int>(std::max<int64_t>(0, size - rng.integer(0, 20)));
            std::cout << "\t" << size << "\t" << ciStart << "\t" << size + rng.integer(0, 30);
        }
        vector<int> near = sizes;
        near.push_back(static_cast<int>(refSize / motifLength));
        std::cout << "\t" << randomTable(rng, near, 6) << "\t" << randomTable(rng, near, 4) << "\t"
                  << (quick ? "-" : randomTable(rng, near, 3)) << "\t" << randomTable(rng, near, 3);

        const int aqmState = rng.percent(90) ? 2 : static_cast<int>(rng.integer(0, 1));
        const int numDistinctAlleles = sizes.size() == 2 && sizes[0] != sizes[1] ? 2 : 1;
        const int numAqmAlleles
            = aqmState == 0 ? 0 : static_cast<int>(rng.percent(85) ? numDistinctAlleles : rng.integer(1, 3));
        std::cout << "\t" << aqmState << "\t" << numAqmAlleles << "\n";
        for (int allele = 0; allele != numAqmAlleles; ++allele)
        {
            const int alleleNumber = rng.percent(95) ? allele + 1 : static_cast<int>(rng.integer(0, 3));
            const int alleleSize = (!sizes.empty() && rng.percent(85))
                ? sizes[static_cast<size_t>(std::min<int64_t>(allele, static_cast<int64_t>(sizes.size()) - 1))]
                : static_cast<int>(rng.integer(0, 250));
            const double readPurity = rng.percent(20) ? -1.0 : randomReal(rng, 1.0);
            std::cout << "A\t" << alleleNumber << "\t" << alleleSize << "\t" << hexOrNan(randomReal(rng, 120.0)) << "\t"
                      << hexOrNan(randomReal(rng, 40.0)) << "\t" << hexOrNan(randomReal(rng, 5.0)) << "\t"
                      << hexOrNan(randomReal(rng, 5.0)) << "\t" << hexOrNan(readPurity) << "\t"
                      << hexOrNan(randomReal(rng, 300.0)) << "\t" << hexOrNan(randomReal(rng, 3.0)) << "\t"
                      << hexOrNan(randomReal(rng, 3.0)) << "\t" << rng.integer(0, 60) << "\n";
        }
    }
    return 0;
}

// ---- eval mode ---------------------------------------------------------------------------------------------------

string encodeRegime(gq::GenotypingRegime regime)
{
    switch (regime)
    {
    case gq::GenotypingRegime::Quick:
        return "quick";
    case gq::GenotypingRegime::FullSpanning:
        return "full_spanning";
    case gq::GenotypingRegime::FullNonspanning:
        return "full_nonspanning";
    }
    return "?";
}

string encodeVector(const vector<double>& values)
{
    string text;
    for (const double value : values)
    {
        text += (text.empty() ? "" : ",") + hexOrNan(value);
    }
    return text;
}

// One allele's regime, canonical features, model input and prediction, built as JsonWriter.cpp:432-460 does
void writePrediction(
    std::ostream& out, const string& tag, const gq::GenotypeQualityModel& model, bool quick,
    const gq::LocusFeatureContext& ctx, int alleleRank, const NumericInterval& ci, const AlleleMetrics& allele)
{
    const gq::GenotypingRegime regime = gq::genotypingRegimeOf(quick, ctx.spanningReads.countOf(allele.alleleSize));
    const vector<double> canonical
        = gq::assembleFeatures(ctx, alleleRank, allele.alleleSize, ci.start(), ci.end(), allele, regime);
    const bool isQuick = regime == gq::GenotypingRegime::Quick;
    const vector<int>& indices = isQuick ? model.canonicalFeatureIndicesQuick : model.canonicalFeatureIndicesFull;
    vector<double> x;
    for (const int index : indices)
    {
        x.push_back(canonical.at(static_cast<size_t>(index)));
    }
    const gq::AllelePrediction prediction
        = gq::predictAllele(model, quick, ctx, alleleRank, allele.alleleSize, ci.start(), ci.end(), allele);
    out << tag << "\t" << allele.alleleNumber << "\t" << encodeRegime(regime) << "\tF=" << encodeVector(canonical)
        << "\tX=" << encodeVector(x) << "\tP="
        << encodeVector({ prediction.lengthCorrectionFactor, prediction.pOk, prediction.pTooShort, prediction.pTooLong })
        << "\n";
}

int evalMode(const string& dumpPath)
{
    const auto model = gq::loadEmbeddedGenotypeQualityModel();
    model->validateCanonicalFeatures();
    const ReferenceContigInfo contigInfo({ { "chr1", 1000000000 } });
    std::ifstream in(dumpPath);
    string line;
    std::getline(in, line);
    while (!line.empty())
    {
        const vector<string> f = splitTabs(line);
        if (f.at(0) != "V")
        {
            throw std::runtime_error("expected a V line: " + line);
        }
        const string& locusId = f[1];
        const string& variantId = f[2];
        const bool quick = f[3] == "1";
        const string& motif = f[4];
        const int64_t refStart = std::stoll(f[5]);
        const int64_t refEnd = std::stoll(f[6]);
        const double purity = fromHexBits(f[7]);
        const double depth = fromHexBits(f[8]);
        const int numAlleles = std::stoi(f[9]);
        size_t field = 10;
        boost::optional<RepeatGenotype> genotype;
        if (numAlleles > 0)
        {
            vector<int> sizes;
            vector<std::pair<int, int>> cis;
            for (int allele = 0; allele != numAlleles; ++allele)
            {
                sizes.push_back(std::stoi(f[field]));
                cis.emplace_back(std::stoi(f[field + 1]), std::stoi(f[field + 2]));
                field += 3;
            }
            genotype = RepeatGenotype(static_cast<int>(motif.length()), sizes);
            genotype->setShortAlleleSizeInUnitsCi(cis.front().first, cis.front().second);
            genotype->setLongAlleleSizeInUnitsCi(cis.back().first, cis.back().second);
        }
        const CountTable spanning = decodeTable(f[field]);
        const CountTable flanking = decodeTable(f[field + 1]);
        const CountTable inrepeat = decodeTable(f[field + 2]);
        const CountTable hq = decodeTable(f[field + 3]);
        const int aqmState = std::stoi(f[field + 4]);
        const int numAqmAlleles = std::stoi(f[field + 5]);

        RepeatAlleleQualityMetrics metrics;
        metrics.variantId = variantId;
        metrics.hasMetrics = aqmState == 2;
        for (int allele = 0; allele != numAqmAlleles; ++allele)
        {
            std::getline(in, line);
            const vector<string> a = splitTabs(line);
            AlleleMetrics m;
            m.alleleNumber = std::stoi(a.at(1));
            m.alleleSize = std::stoi(a[2]);
            m.depth = fromHexBits(a[3]);
            m.qd = fromHexBits(a[4]);
            m.meanInsertedBasesWithinRepeats = fromHexBits(a[5]);
            m.meanDeletedBasesWithinRepeats = fromHexBits(a[6]);
            m.readRepeatPurity = fromHexBits(a[7]);
            m.strandBiasBinomialPhred = fromHexBits(a[8]);
            m.leftFlankNormalizedDepth = fromHexBits(a[9]);
            m.rightFlankNormalizedDepth = fromHexBits(a[10]);
            m.highQualityUnambiguousReads = std::stoi(a[11]);
            metrics.alleles.push_back(m);
        }
        if (!std::getline(in, line))
        {
            line.clear();
        }

        // The predictions, as the JSON writer computes them
        const double coverage = std::round(depth * 100) / 100.0;
        std::cout << "C\t" << locusId << "\t" << variantId << "\n";
        if (genotype && metrics.hasMetrics)
        {
            for (const AlleleMetrics& allele : metrics.alleles)
            {
                const int alleleRank = allele.alleleNumber - 1;
                const NumericInterval ci
                    = alleleRank <= 0 ? genotype->shortAlleleSizeInUnitsCi() : genotype->longAlleleSizeInUnitsCi();
                const int otherAlleleSize = genotype->numAlleles() >= 2
                    ? (alleleRank <= 0 ? genotype->longAlleleSizeInUnits() : genotype->shortAlleleSizeInUnits())
                    : -1;
                const gq::LocusFeatureContext ctx{ .motifSize = static_cast<int>(motif.length()),
                    .refSizeBp = static_cast<int>(refEnd - refStart),
                    .spanningReads = spanning,
                    .flankingReads = flanking,
                    .hqUnambiguousReads = hq,
                    .referenceRepeatPurity = purity,
                    .coverage = coverage,
                    .numAlleles = genotype->numAlleles(),
                    .numDistinctAlleles = gq::numDistinctAllelesOf(genotype->isHomozygous(), genotype->numAlleles()),
                    .inrepeatReads = &inrepeat,
                    .otherAlleleSize = otherAlleleSize };
                writePrediction(std::cout, "R", *model, quick, ctx, alleleRank, ci, allele);
                if (!quick)
                {
                    writePrediction(std::cout, "Q", *model, true, ctx, alleleRank, ci, allele);
                }
            }
        }

        // The JSON record of the variant at a one-variant locus built from the case
        const string flank = "ACGTTGCA";
        LocusSpecification locusSpec(
            locusId, ChromType::kAutosome, { GenomicRegion(0, refStart - 1000, refEnd + 1000) },
            makeRegionGraph(decodeFeaturesFromRegex(flank + "(" + motif + ")*" + flank), locusId), {},
            GenotyperParameters(10), false, {});
        locusSpec.addVariantSpecification(
            variantId, VariantClassification(VariantType::kRepeat, VariantSubtype::kCommonRepeat),
            GenomicRegion(0, refStart, refEnd), { 1 }, boost::none, purity);
        auto findings = std::make_unique<RepeatFindings>(
            spanning, flanking, inrepeat, AlleleCount::kTwo, genotype, static_cast<GenotypeFilter>(0));
        findings->setCountsOfHighQualityUnambiguousReads(hq);
        findings->setQuickGenotype(quick);
        if (aqmState > 0)
        {
            findings->setAlleleQualityMetrics(metrics);
        }
        LocusFindings locusFindings(LocusStats(AlleleCount::kTwo, 150, 300, depth));
        locusFindings.findingsForEachVariant.emplace(variantId, std::move(findings));
        const nlohmann::json record = buildLocusRecord(contigInfo, locusSpec, locusFindings, false, model.get());
        if (areMetricsOfGenotype(metrics.alleles, genotype))
        {
            writeAlleleFields(std::cout, locusId, variantId, record["Variants"][variantId]);
        }
    }
    return 0;
}

} // namespace

int main(int argc, char** argv)
{
    spdlog::set_level(spdlog::level::err);
    const vector<string> args(argv + 1, argv + argc);
    try
    {
        if (args.size() == 7 && args[0] == "seeking")
        {
            return seekingMode(vector<string>(args.begin() + 1, args.end()));
        }
        if (args.size() == 3 && args[0] == "random")
        {
            return randomMode(std::stoull(args[1]), std::stoi(args[2]));
        }
        if (args.size() == 2 && args[0] == "eval")
        {
            return evalMode(args[1]);
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
    std::cerr << "usage: gq_harness seeking <catalog> <reference> <reads> <sex> <out_prefix> <json_fields_out> | random "
                 "<seed> <num_cases> | eval <dump>\n";
    return 2;
}
