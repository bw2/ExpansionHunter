// C++ side of the differential check of the HTS read layer: prints the same lines as
// crates/ehunter/examples/hts_parity.rs (decoded reads of whole-file and per-contig streams, region queries at catalog
// loci, mate recoveries, locus routing of read pairs). Built and run by run_hts_parity.sh. Same commands as the Rust
// example:
//   stream <reads> <reference>
//   regions <reads> <reference>
//   seek <reads> <reference> <catalog>
//   mates <reads> <reference> <every>
//   route <reads> <reference> <catalog>
//   route-random <reads> <reference> <catalog> <seed> <n> [specs]
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "spdlog/spdlog.h"

#include "core/Parameters.hh"
#include "core/Read.hh"
#include "core/ReferenceContigInfo.hh"
#include "io/CatalogLoading.hh"
#include "io/LocusSpecDecoding.hh"
#include "io/SampleStats.hh"
#include "locus/LocusAnalyzer.hh"
#include "locus/LocusSpecification.hh"
#include "sample/AnalyzerFinder.hh"
#include "sample/GenomeQueryCollection.hh"
#include "sample/HtsFileSeeker.hh"
#include "sample/HtsFileStreamer.hh"
#include "sample/MateExtractor.hh"

#include "catalog_input.hh"
#include "parity_common.hh"

using namespace ehunter;
using htshelpers::HtsFileSeeker;
using htshelpers::HtsFileStreamer;
using htshelpers::MateCache;
using htshelpers::MateExtractor;
using htshelpers::MateRegionToRecover;
using std::string;
using std::vector;

namespace
{

std::ostream& out = std::cout;

int mateNumberInt(MateNumber mateNumber) { return mateNumber == MateNumber::kFirstMate ? 1 : 2; }

string readIdText(const ReadId& readId) { return readId.fragmentId() + "/" + std::to_string(mateNumberInt(readId.mateNumber())); }

string fullReadText(const FullRead& read)
{
    const LinearAlignmentStats& s = read.s;
    std::ostringstream line;
    line << readIdText(read.r.readId()) << "\t" << (read.r.isReversed() ? 1 : 0) << "\t" << read.r.sequence() << "\t"
         << s.chromId << "," << s.pos << "," << s.mapq << "," << s.mateChromId << "," << s.matePos << ","
         << (s.isPaired ? 1 : 0) << (s.isMapped ? 1 : 0) << (s.isMateMapped ? 1 : 0)
         << (s.isSupplementaryAlignment ? 1 : 0) << (s.isSecondaryAlignment ? 1 : 0)
         << (s.isFlaggedAsDuplicate ? 1 : 0) << (s.isFlaggedAsFailingQualityChecks ? 1 : 0) << "\t";
    for (size_t index = 0; index != s.cigar.size(); ++index)
    {
        if (index > 0) line << ",";
        line << s.cigar[index];
    }
    return line.str();
}

template <typename Reader> string decodedText(const Reader& reader)
{
    try
    {
        LinearAlignmentStats stats;
        Read read = reader.decodeRead(stats);
        return fullReadText(FullRead(std::move(read), std::move(stats)));
    }
    catch (const std::exception& e)
    {
        return string("ERR\t") + e.what();
    }
}

string regionText(const GenomicRegion& region)
{
    return std::to_string(region.contigIndex()) + ":" + std::to_string(region.start()) + "-"
        + std::to_string(region.end());
}

struct Catalog
{
    LocusDescriptionCatalog descriptions;
    vector<std::optional<LocusSpecification>> specs;
};

Catalog loadCatalog(const string& reads, const string& referencePath, const string& catalogPath, bool decodeSpecs)
{
    const HeuristicParameters heuristics(1000, 10, 20, false, graphtools::AlignerType::DAG_ALIGNER);
    CatalogInput input(catalogPath, referencePath, reads, heuristics);
    Catalog catalog;
    catalog.descriptions = input.catalog;
    if (decodeSpecs)
    {
        for (const auto& locus : catalog.descriptions)
        {
            try
            {
                catalog.specs.emplace_back(decodeLocusSpecification(locus, input.reference, heuristics, true));
            }
            catch (const std::exception& e)
            {
                out << "SPECERR\t" << locus.locusId() << "\t" << e.what() << "\n";
                catalog.specs.emplace_back(std::nullopt);
            }
        }
    }
    out << "CATALOG\t" << catalog.descriptions.size() << "\n";
    return catalog;
}

void stream(const string& reads, const string& reference)
{
    std::unique_ptr<HtsFileStreamer> streamer;
    try
    {
        streamer = std::make_unique<HtsFileStreamer>(reads, reference, 1);
    }
    catch (const std::exception& e)
    {
        out << "OPENERR\t" << e.what() << "\n";
        return;
    }
    string end = "END\tOK";
    try
    {
        while (streamer->tryReadingNextPrimaryAlignment())
        {
            out << "R\t" << streamer->currentReadContigId() << "\t" << streamer->currentReadPosition() << "\t"
                << streamer->currentMateContigId() << "\t" << streamer->currentMatePosition() << "\t"
                << (streamer->currentIsPaired() ? 1 : 0) << "\t" << (streamer->isStreamingAlignedReads() ? 1 : 0)
                << "\t" << decodedText(*streamer) << "\n";
        }
    }
    catch (const std::exception& e)
    {
        end = string("END\tERR\t") + e.what();
    }
    out << "AFTER\t" << (streamer->isStreamingAlignedReads() ? 1 : 0) << "\n";
    out << end << "\n";
}

void regions(const string& reads, const string& reference)
{
    std::unique_ptr<HtsFileStreamer> streamer;
    std::unique_ptr<ReferenceContigInfo> contigInfo;
    try
    {
        streamer = std::make_unique<HtsFileStreamer>(reads, reference, "", 1);
        contigInfo = std::make_unique<ReferenceContigInfo>(extractReferenceContigInfo(reads));
    }
    catch (const std::exception& e)
    {
        out << "OPENERR\t" << e.what() << "\n";
        return;
    }
    for (int contigIndex = 0; contigIndex != contigInfo->numContigs(); ++contigIndex)
    {
        const GenomicRegion region(contigIndex, 0, contigInfo->getContigSize(contigIndex));
        out << "REGION\t" << regionText(region) << "\n";
        try
        {
            streamer->setRegions({ region });
        }
        catch (const std::exception& e)
        {
            out << "SETERR\t" << e.what() << "\n";
            return;
        }
        try
        {
            while (streamer->tryReadingNextPrimaryAlignment())
            {
                out << "R\t" << streamer->currentReadContigId() << "\t" << streamer->currentReadPosition() << "\t"
                    << streamer->currentMateContigId() << "\t" << streamer->currentMatePosition() << "\t"
                    << (streamer->currentIsPaired() ? 1 : 0) << "\t" << decodedText(*streamer) << "\n";
            }
        }
        catch (const std::exception& e)
        {
            out << "END\tERR\t" << e.what() << "\n";
            return;
        }
        out << "END\tOK\n";
    }
}

// Every primary alignment the seeker finds in the region; false if reading failed
bool seekRegion(HtsFileSeeker& seeker, const GenomicRegion& region)
{
    out << "QUERY\t" << regionText(region) << "\n";
    try
    {
        seeker.setRegion(region);
    }
    catch (const std::exception& e)
    {
        out << "SETERR\t" << e.what() << "\n";
        return true;
    }
    try
    {
        while (seeker.trySeekingToNextPrimaryAlignment())
        {
            out << "S\t" << decodedText(seeker) << "\n";
        }
    }
    catch (const std::exception& e)
    {
        out << "END\tERR\t" << e.what() << "\n";
        return false;
    }
    out << "END\tOK\n";
    return true;
}

void seek(const string& reads, const string& reference, const string& catalogPath)
{
    const Catalog catalog = loadCatalog(reads, reference, catalogPath, true);
    std::unique_ptr<HtsFileSeeker> seeker;
    try
    {
        seeker = std::make_unique<HtsFileSeeker>(reads, "", reference);
    }
    catch (const std::exception& e)
    {
        out << "OPENERR\t" << e.what() << "\n";
        return;
    }
    for (size_t locusIndex = 0; locusIndex != catalog.descriptions.size(); ++locusIndex)
    {
        const auto& locus = catalog.descriptions[locusIndex];
        out << "LOCUS\t" << locus.locusId() << "\n";
        vector<GenomicRegion> regions{ GenomicRegion(
            locus.locusContigIndex(), locus.locusAndFlanksStart(), locus.locusAndFlanksEnd()) };
        const auto& spec = catalog.specs[locusIndex];
        if (spec)
        {
            for (const auto& region : spec->targetReadExtractionRegions()) regions.push_back(region);
            for (const auto& region : spec->offtargetReadExtractionRegions()) regions.push_back(region);
        }
        for (const auto& region : regions)
        {
            if (!seekRegion(*seeker, region)) return;
        }
    }
}

ReadId mateIdOf(const ReadId& readId)
{
    return ReadId(
        readId.fragmentId(),
        readId.mateNumber() == MateNumber::kFirstMate ? MateNumber::kSecondMate : MateNumber::kFirstMate);
}

string optionalReadText(MateExtractor& extractor, const ReadId& readId, const GenomicRegion& region)
{
    try
    {
        const auto found = extractor.extractMate(readId, region);
        return found ? fullReadText(*found) : string("NONE");
    }
    catch (const std::exception& e)
    {
        return string("ERR\t") + e.what();
    }
}

void mates(const string& reads, const string& reference, int every)
{
    vector<FullRead> sampled;
    {
        HtsFileStreamer streamer(reads, reference, 1);
        int numFar = 0;
        while (true)
        {
            try
            {
                if (!streamer.tryReadingNextPrimaryAlignment()) break;
            }
            catch (const std::exception&)
            {
                break;
            }
            const int64_t contig = streamer.currentReadContigId(), mateContig = streamer.currentMateContigId();
            const bool isFar = contig != mateContig
                || std::abs(streamer.currentReadPosition() - streamer.currentMatePosition()) >= 1000;
            if (contig < 0 || mateContig < 0 || !isFar) continue;
            if (numFar % every == 0)
            {
                try
                {
                    LinearAlignmentStats stats;
                    Read read = streamer.decodeRead(stats);
                    sampled.emplace_back(std::move(read), std::move(stats));
                }
                catch (const std::exception&)
                {
                }
            }
            ++numFar;
        }
    }
    out << "SAMPLED\t" << sampled.size() << "\n";

    {
        MateExtractor plain(reads, "", reference, false);
        MateExtractor caching(reads, "", reference, true);
        for (const FullRead& read : sampled)
        {
            const ReadId mateId = mateIdOf(read.r.readId());
            const int64_t mateStart = read.s.matePos;
            const GenomicRegion window(read.s.mateChromId, mateStart - 500, mateStart + 501);
            for (const string mode : { "plain", "caching" })
            {
                MateExtractor& extractor = mode == "plain" ? plain : caching;
                out << "MATE\t" << mode << "\t" << readIdText(mateId) << "\t" << regionText(window) << "\t"
                    << optionalReadText(extractor, mateId, window) << "\n";
            }
        }
    }

    // Seeking mode's batched recovery: mates within 2 kb of each other are fetched together
    vector<MateRegionToRecover> groups;
    for (const FullRead& read : sampled)
    {
        const int64_t mateStart = read.s.matePos;
        const GenomicRegion mateRegion(
            read.s.mateChromId, mateStart, mateStart + static_cast<int64_t>(read.r.sequence().length()));
        const ReadId mateId = mateIdOf(read.r.readId());
        bool found = false;
        for (auto& group : groups)
        {
            if (group.genomicRegion.distance(mateRegion) < 2000)
            {
                group.genomicRegion = GenomicRegion(group.genomicRegion.contigIndex(),
                    std::min(group.genomicRegion.start(), mateRegion.start()),
                    std::max(group.genomicRegion.end(), mateRegion.end()));
                group.mateReadIds.insert(mateId);
                found = true;
                break;
            }
        }
        if (!found)
        {
            MateRegionToRecover group{ mateRegion, {} };
            group.mateReadIds.insert(mateId);
            groups.push_back(group);
        }
    }
    {
        MateExtractor plain(reads, "", reference, false);
        MateExtractor caching(reads, "", reference, true);
        for (const auto& group : groups)
        {
            const string region = regionText(group.genomicRegion);
            for (const string mode : { "plain", "caching" })
            {
                MateExtractor& extractor = mode == "plain" ? plain : caching;
                try
                {
                    vector<FullRead> found = extractor.extractMates(group);
                    if (mode == "caching")
                    {
                        std::sort(found.begin(), found.end(), [](const FullRead& a, const FullRead& b) {
                            const auto keyA = std::make_pair(a.r.fragmentId(), mateNumberInt(a.r.mateNumber()));
                            const auto keyB = std::make_pair(b.r.fragmentId(), mateNumberInt(b.r.mateNumber()));
                            return keyA < keyB;
                        });
                    }
                    out << "MATES\t" << mode << "\t" << region << "\t" << found.size() << "\n";
                    for (const FullRead& read : found) out << "M\t" << fullReadText(read) << "\n";
                }
                catch (const std::exception& e)
                {
                    out << "MATES\t" << mode << "\t" << region << "\tERR\t" << e.what() << "\n";
                }
            }
        }
    }

    // The prepass cache: the sampled reads in two shards by contig parity, merged, looked up by read id
    MateCache shardA, shardB;
    for (const FullRead& read : sampled)
    {
        MateCache& shard = read.s.chromId % 2 == 0 ? shardA : shardB;
        if (!shard.emplace(read)) out << "DUP\t" << readIdText(read.r.readId()) << "\n";
    }
    std::shared_ptr<const MateCache> frozen = MateCache::mergeShards({ &shardA, &shardB });
    out << "MERGED\t" << frozen->size() << "\n";
    MateExtractor shared(reads, "", reference, true, frozen);
    for (const FullRead& read : sampled)
    {
        const int64_t start = read.s.pos;
        const GenomicRegion window(read.s.chromId, start - 500, start + 501);
        out << "SHARED\t" << optionalReadText(shared, read.r.readId(), window) << "\n";
    }
}

string bundlesText(const vector<AnalyzerBundle>& bundles)
{
    string text;
    for (size_t index = 0; index != bundles.size(); ++index)
    {
        if (index > 0) text += ',';
        const auto& bundle = bundles[index];
        text += std::to_string(bundle.locusIndex);
        text += bundle.inputType == AnalyzerInputType::kReadOnly ? 'R'
            : bundle.inputType == AnalyzerInputType::kMateOnly   ? 'M'
                                                                  : 'B';
    }
    return text.empty() ? "-" : text;
}

struct Span
{
    int32_t contig;
    int64_t start;
    int64_t end;
};

Span spanOf(const FullRead& read)
{
    return { read.s.chromId, read.s.pos, read.s.pos + static_cast<int64_t>(read.r.sequence().length()) };
}

struct Finders
{
    std::unique_ptr<AnalyzerFinder> allSpecs;
    std::unique_ptr<GenomeQueryCollection> descriptions;
    std::unique_ptr<AnalyzerFinder> subset;

    Finders(const LocusDescriptionCatalog& catalog, vector<std::unique_ptr<locus::LocusAnalyzer>>* analyzers)
    {
        if (analyzers) allSpecs = std::make_unique<AnalyzerFinder>(*analyzers);
        descriptions = std::make_unique<GenomeQueryCollection>(catalog);
        subset = std::make_unique<AnalyzerFinder>(catalog, catalog.size() / 3, 2 * catalog.size() / 3);
    }

    string text(const Span& read, const std::optional<Span>& mate) const
    {
        const GenomeMask& mask = descriptions->targetRegionMask;
        string text = std::to_string(mask.query(read.contig, read.start) ? 1 : 0)
            + std::to_string(mask.query(read.contig, read.end) ? 1 : 0);
        vector<const AnalyzerFinder*> finders;
        if (allSpecs) finders.push_back(allSpecs.get());
        finders.push_back(&descriptions->analyzerFinder);
        finders.push_back(subset.get());
        for (const AnalyzerFinder* finder : finders)
        {
            text += '\t';
            text += bundlesText(finder->query(read.contig, read.start, read.end));
            if (mate)
            {
                text += '|';
                text += bundlesText(
                    finder->query(read.contig, read.start, read.end, mate->contig, mate->start, mate->end));
            }
        }
        return text;
    }
};

// Without the off-target regions, to which Rust routes no reads
vector<std::unique_ptr<locus::LocusAnalyzer>> makeAnalyzers(vector<std::optional<LocusSpecification>> specs)
{
    HeuristicParameters heuristics(1000, 10, 20, false, graphtools::AlignerType::DAG_ALIGNER);
    vector<std::unique_ptr<locus::LocusAnalyzer>> analyzers;
    for (auto& spec : specs)
    {
        if (spec)
        {
            spec->setOfftargetReadExtractionRegions({});
            analyzers.push_back(
                std::make_unique<locus::LocusAnalyzer>(*spec, heuristics, nullptr, false, false, false, false));
        }
    }
    return analyzers;
}

void route(const string& reads, const string& reference, const string& catalogPath)
{
    const Catalog catalog = loadCatalog(reads, reference, catalogPath, true);
    auto analyzers = makeAnalyzers(catalog.specs);
    const Finders finders(catalog.descriptions, &analyzers);
    HtsFileSeeker seeker(reads, "", reference);
    MateExtractor extractor(reads, "", reference, false);

    for (size_t specIndex = 0; specIndex != analyzers.size(); ++specIndex)
    {
        const LocusSpecification& spec = analyzers[specIndex]->locusSpec();
        out << "LOCUS\t" << spec.locusId() << "\n";
        vector<std::unique_ptr<locus::LocusAnalyzer>> single;
        single.push_back(std::make_unique<locus::LocusAnalyzer>(
            spec, HeuristicParameters(1000, 10, 20, false, graphtools::AlignerType::DAG_ALIGNER), nullptr, false,
            false, false, false));
        const AnalyzerFinder seekingFinder(single);

        std::map<string, std::pair<std::optional<FullRead>, std::optional<FullRead>>> pairs;
        for (const auto& region : spec.targetReadExtractionRegions())
        {
            try
            {
                seeker.setRegion(region);
            }
            catch (const std::exception&)
            {
                continue;
            }
            while (true)
            {
                try
                {
                    if (!seeker.trySeekingToNextPrimaryAlignment()) break;
                }
                catch (const std::exception&)
                {
                    break;
                }
                std::optional<FullRead> read;
                try
                {
                    LinearAlignmentStats stats;
                    Read decoded = seeker.decodeRead(stats);
                    read.emplace(std::move(decoded), std::move(stats));
                }
                catch (const std::exception&)
                {
                    continue;
                }
                if (!read->s.isPaired) continue;
                auto& pair = pairs[read->r.fragmentId()];
                auto& slot = read->r.isSecondMate() ? pair.second : pair.first;
                if (!slot) slot = std::move(read);
            }
        }
        for (auto& fragmentIdAndPair : pairs)
        {
            auto& pair = fragmentIdAndPair.second;
            if (pair.first.has_value() == pair.second.has_value()) continue;
            const FullRead& read = pair.first ? *pair.first : *pair.second;
            if (read.s.mateChromId < 0) continue;
            const ReadId mateId = mateIdOf(read.r.readId());
            const int64_t mateStart = read.s.matePos;
            const GenomicRegion window(read.s.mateChromId, mateStart - 500, mateStart + 501);
            try
            {
                auto mate = extractor.extractMate(mateId, window);
                if (mate)
                {
                    auto& slot = mate->r.isSecondMate() ? pair.second : pair.first;
                    slot = std::move(*mate);
                }
            }
            catch (const std::exception&)
            {
            }
        }
        for (const auto& fragmentIdAndPair : pairs)
        {
            const auto& pair = fragmentIdAndPair.second;
            string line;
            if (pair.first && pair.second)
            {
                const Span first = spanOf(*pair.first), second = spanOf(*pair.second);
                line = bundlesText(seekingFinder.query(first.contig, first.start, first.end)) + "|"
                    + bundlesText(seekingFinder.query(
                        first.contig, first.start, first.end, second.contig, second.start, second.end))
                    + "\t" + finders.text(first, second) + "\t" + finders.text(second, first);
            }
            else
            {
                const Span read = spanOf(pair.first ? *pair.first : *pair.second);
                line = bundlesText(seekingFinder.query(read.contig, read.start, read.end)) + "\t"
                    + finders.text(read, std::nullopt);
            }
            out << "P\t" << specIndex << "\t" << fragmentIdAndPair.first << "\t" << line << "\n";
        }
    }
}

void routeRandom(
    const string& reads, const string& reference, const string& catalogPath, uint64_t seed, size_t count,
    bool withSpecs)
{
    const Catalog catalog = loadCatalog(reads, reference, catalogPath, withSpecs);
    auto analyzers = makeAnalyzers(catalog.specs);
    const Finders finders(catalog.descriptions, withSpecs ? &analyzers : nullptr);
    const int64_t numContigs = extractReferenceContigInfo(reads).numContigs();
    Rng rng{ seed };
    const int64_t numLoci = catalog.descriptions.size();
    const auto randomSpan = [&](Rng& rng) {
        const auto& locus = catalog.descriptions[rng.integer(0, numLoci - 1)];
        const int64_t length = rng.integer(30, 300);
        const int64_t window = locus.locusAndFlanksEnd() - locus.locusAndFlanksStart();
        const int64_t start = locus.locusAndFlanksStart() + rng.integer(-300, window + 300);
        int32_t contig = locus.locusContigIndex();
        if (rng.integer(0, 9) == 0) contig = static_cast<int32_t>(rng.integer(-1, numContigs));
        return Span{ contig, start, start + length };
    };
    for (size_t index = 0; index != count; ++index)
    {
        const Span read = randomSpan(rng);
        Span mate;
        const int64_t kind = rng.integer(0, 9);
        if (kind <= 4)
        {
            const int64_t start = read.start + rng.integer(-1200, 1200);
            const int64_t length = rng.integer(30, 300);
            mate = Span{ read.contig, start, start + length };
        }
        else if (kind <= 7)
        {
            mate = randomSpan(rng);
        }
        else
        {
            const int64_t start = rng.integer(-10, 250000000);
            const int32_t contig = static_cast<int32_t>(rng.integer(-1, numContigs));
            const int64_t length = rng.integer(0, 300);
            mate = Span{ contig, start, start + length };
        }
        out << "Q\t" << index << "\t" << read.contig << ":" << read.start << "-" << read.end << "\t" << mate.contig
            << ":" << mate.start << "-" << mate.end << "\t" << finders.text(read, mate) << "\n";
    }
}

}

int main(int argc, char** argv)
{
    spdlog::set_level(spdlog::level::off);
    std::ios::sync_with_stdio(false);
    const vector<string> args(argv + 1, argv + argc);
    const string& command = args.at(0);
    if (command == "stream") stream(args.at(1), args.at(2));
    else if (command == "regions") regions(args.at(1), args.at(2));
    else if (command == "seek") seek(args.at(1), args.at(2), args.at(3));
    else if (command == "mates") mates(args.at(1), args.at(2), std::stoi(args.at(3)));
    else if (command == "route") route(args.at(1), args.at(2), args.at(3));
    else if (command == "route-random")
        routeRandom(args.at(1), args.at(2), args.at(3), std::stoull(args.at(4)), std::stoul(args.at(5)),
            args.size() > 6 && args[6] == "specs");
    else
    {
        std::cerr << "unknown command " << command << std::endl;
        return 2;
    }
    out.flush();
    return 0;
}
