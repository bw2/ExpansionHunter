// Differential check of the Rust port (the optimized-streaming quick genotyper: processRead, processLocusFast and
// LocusStatsCalculatorFromReadAlignments) against the C++ oracle library.
//
// Modes:
//   dump <catalog> <reference> <reads>
//       For every catalog locus, the read pairs an optimized-streaming locus cache would hold: the primary reads
//       overlapping the locus window [locusAndFlanksStart, locusAndFlanksEnd], their mates (looked up at the mate
//       position when they are not in the window), kept when the window contains the read or its mate, in fragment-id
//       order. A few pairs lose their second mate (single-ended entries), the mates of some pairs are swapped, and some
//       loci are marked reservoir-sampled. Written to stdout as a text dump.
//   random <seed> <num_loci> <out_dir>
//       Pseudo-random loci (splitmix64): writes <out_dir>/reference.fa and <out_dir>/catalog.json and the dump of
//       simulated read pairs to stdout.
//   run <dump> <catalog> <reference> <config> <work_dir>
//       Runs the oracle's processLocusFast on every dumped locus with real IterativeJsonWriter / IterativeVcfWriter
//       instances writing to files in <work_dir>, and prints each locus's outcome and the JSON and VCF text it wrote.
//       The minimum coverage is 0, as the port's quick genotyper ignores it on purpose, and a locus without any
//       coverage is printed as declined, as the port does (see hasNoCoverage).
//   check-config <config>
//       Fails if the config has an unknown item.
//
// Dump format (tab-separated): "H typical_read_length region_extension_length", "C contig size" per contig of the
// reads header, then per locus "L locus_id reservoir_sampled num_pairs" followed by each pair's "P num_reads" and its
// reads, "M slot fragment_id mate_number bases is_reversed chrom_id pos mapq mate_chrom_id mate_pos flags cigar", where
// flags are 0/1 for paired, mapped, mate mapped, supplementary, secondary, duplicate and QC fail, and the CIGAR is the
// BAM-encoded operations separated by commas ("-" when empty).
//
// Config: comma-separated items: auto | onlyquick, female | male, and any of plotall, disableplots, skiphomref,
// skipmissing, noaqm, noconsensus, copyfields, gq (the JSON writer adds the embedded genotype-quality model's
// predictions) and motif (--output-motif-composition all-loci, which also gives the longest pure segments of quick
// genotypes).

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/HtsHelpers.hh"
#include "core/LocusStats.hh"
#include "core/Parameters.hh"
#include "core/Read.hh"
#include "core/Reference.hh"
#include "core/ReferenceContigInfo.hh"
#include "genotype_quality/GenotypeQualityModel.hh"
#include "io/CatalogLoading.hh"
#include "io/IterativeJsonWriter.hh"
#include "io/IterativeVcfWriter.hh"
#include "io/LocusSpecDecoding.hh"
#include "sample/HtsLowMemStreamingHelpers.hh"
#include "sample/HtsLowMemStreamingSampleAnalysis.hh"
#include "spdlog/spdlog.h"

#include "hts_input.hh"
#include "parity_common.hh"

using namespace ehunter;
using std::string;
using std::vector;

namespace
{

uint64_t fnv1a(const string& text)
{
    uint64_t hash = 0xcbf29ce484222325ULL;
    for (unsigned char c : text)
    {
        hash ^= c;
        hash *= 0x100000001b3ULL;
    }
    return hash;
}

uint32_t cigarOp(int64_t length, int op) { return (static_cast<uint32_t>(length) << BAM_CIGAR_SHIFT) | op; }

void writeRead(std::ostream& out, int slot, const FullRead& read)
{
    const LinearAlignmentStats& s = read.s;
    out << "M\t" << slot << '\t' << read.r.fragmentId() << '\t' << (read.r.isFirstMate() ? 1 : 2) << '\t'
        << read.r.sequence() << '\t' << (read.r.isReversed() ? 1 : 0) << '\t' << s.chromId << '\t' << s.pos << '\t'
        << s.mapq << '\t' << s.mateChromId << '\t' << s.matePos << '\t' << s.isPaired << s.isMapped << s.isMateMapped
        << s.isSupplementaryAlignment << s.isSecondaryAlignment << s.isFlaggedAsDuplicate
        << s.isFlaggedAsFailingQualityChecks << '\t';
    if (s.cigar.empty())
    {
        out << '-';
    }
    for (size_t i = 0; i != s.cigar.size(); ++i)
    {
        out << (i ? "," : "") << s.cigar[i];
    }
    out << '\n';
}

void writePair(std::ostream& out, const FullReadPair& pair)
{
    out << "P\t" << pair.numMatesSet() << '\n';
    if (pair.firstMate)
    {
        writeRead(out, 1, *pair.firstMate);
    }
    if (pair.secondMate)
    {
        writeRead(out, 2, *pair.secondMate);
    }
}

void writeHeader(std::ostream& out, int typicalReadLength, int regionExtensionLength, const ReferenceContigInfo& contigs)
{
    out << "H\t" << typicalReadLength << '\t' << regionExtensionLength << '\n';
    for (int32_t index = 0; index != contigs.numContigs(); ++index)
    {
        out << "C\t" << contigs.getContigName(index) << '\t' << contigs.getContigSize(index) << '\n';
    }
}

ProgramParameters makeParams(
    const string& catalogPath, const string& referencePath, int regionExtensionLength, const string& config)
{
    bool onlyQuick = false, male = false, plotAll = false, disablePlots = false, skipHomRef = false,
         skipMissing = false, aqm = true, consensus = true, copyFields = false, gq = false, motifComposition = false;
    std::stringstream in(config);
    string item;
    while (std::getline(in, item, ','))
    {
        if (item == "auto" || item == "onlyquick")
            onlyQuick = item == "onlyquick";
        else if (item == "female" || item == "male")
            male = item == "male";
        else if (item == "plotall")
            plotAll = true;
        else if (item == "disableplots")
            disablePlots = true;
        else if (item == "skiphomref")
            skipHomRef = true;
        else if (item == "skipmissing")
            skipMissing = true;
        else if (item == "noaqm")
            aqm = false;
        else if (item == "noconsensus")
            consensus = false;
        else if (item == "copyfields")
            copyFields = true;
        else if (item == "gq")
            gq = true;
        else if (item == "motif")
            motifComposition = true;
        else
            throw std::runtime_error("bad config item " + item);
    }
    const double minLocusCoverage = 0;
    HeuristicParameters heuristics(
        regionExtensionLength, minLocusCoverage, 20, true, graphtools::AlignerType::DAG_ALIGNER);
    heuristics.setIsOptimizedStreamingMode(true);
    ProgramParameters params(InputPaths("reads.bam", referencePath, catalogPath, ""), SortCatalogBy::kPosition,
        OutputPaths("out.vcf", "out.json", "out.bam", "out.tsv", "out"),
        SampleParameters("sample", male ? Sex::kMale : Sex::kFemale), heuristics, AnalysisMode::kOptimizedStreaming,
        "", "", 0, 0, false, plotAll, disablePlots, LogLevel::kError, 1, false, false, aqm, copyFields, skipHomRef,
        skipMissing,
        onlyQuick ? OptimizedStreamingGenotypingApproach::kOnlyQuick : OptimizedStreamingGenotypingApproach::kAuto,
        consensus, 150, false, false, 0, motifComposition ? MotifCompositionMode::kAllLoci : MotifCompositionMode::kOff,
        false, true, false, false);
    if (gq)
    {
        params.setGenotypeQualityModel(gq::loadEmbeddedGenotypeQualityModel());
    }
    return params;
}

// ---- dump of real reads ----

bool windowContains(const LocusDescription& locus, const FullRead& read)
{
    return read.s.chromId == locus.locusContigIndex() && locus.locusAndFlanksStart() <= read.s.pos
        && read.s.pos + static_cast<int64_t>(read.r.sequence().size()) <= locus.locusAndFlanksEnd();
}

int dumpMode(const string& catalogPath, const string& referencePath, const string& readsPath)
{
    HtsInput input(readsPath, referencePath);
    const ReferenceContigInfo contigInfo = htshelpers::decodeContigInfo(input.header);
    const int regionExtensionLength = 1000;
    const ProgramParameters params = makeParams(catalogPath, referencePath, regionExtensionLength, "auto");
    FastaReference reference(referencePath, contigInfo);
    const LocusDescriptionCatalog catalog = loadLocusDescriptions(params, reference);
    const int typicalReadLength = probeTypicalReadLength(InputPaths(readsPath, referencePath, catalogPath, ""));

    std::ostream& out = std::cout;
    writeHeader(out, typicalReadLength, regionExtensionLength, contigInfo);
    size_t numPairs = 0, numReads = 0;
    for (const LocusDescription& locus : catalog)
    {
        vector<CollectedFragment> fragments = collectFragments(
            input,
            { GenomicRegion(locus.locusContigIndex(), locus.locusAndFlanksStart(), locus.locusAndFlanksEnd() + 1) });
        std::sort(fragments.begin(), fragments.end(), [](const CollectedFragment& a, const CollectedFragment& b) {
            return a.id < b.id;
        });

        vector<FullReadPair> pairs;
        for (CollectedFragment& fragment : fragments)
        {
            FullReadPair& pair = fragment.mates;
            const uint64_t hash = fnv1a(fragment.id);
            if (pair.numMatesSet() == 2 && hash % 23 == 0)
                pair.secondMate.reset();  // a single-ended entry
            const bool contained = (pair.firstMate && windowContains(locus, *pair.firstMate))
                || (pair.secondMate && windowContains(locus, *pair.secondMate));
            if (!contained)
                continue;
            if (!pair.firstMate || (pair.secondMate && hash % 5 == 0))
                std::swap(pair.firstMate, pair.secondMate);
            numReads += pair.numMatesSet();
            pairs.push_back(std::move(pair));
        }
        out << "L\t" << locus.locusId() << '\t' << (fnv1a(locus.locusId()) % 9 == 0 ? 1 : 0) << '\t' << pairs.size()
            << '\n';
        for (const auto& pair : pairs)
            writePair(out, pair);
        numPairs += pairs.size();
    }
    std::cerr << "dump: loci=" << catalog.size() << " pairs=" << numPairs << " reads=" << numReads << std::endl;
    return 0;
}

// ---- random loci ----

struct Contig
{
    string name;
    string sequence;
    int64_t size;  // the size in the reads header (the FASTA lacks chrMissing)
};

// One read's alignment to the reference from its haplotype coordinates; see alignRead
struct Alignment
{
    int64_t pos;
    vector<uint32_t> cigar;
};

// The locus as the haplotypes see it: hapStart is the reference position of haplotype base 0
struct LocusLayout
{
    int64_t hapStart;
    int64_t locusStart;
    int64_t locusEnd;
    int motifSize;
};

// The alignment an aligner would give a read at haplotype [x, x + length) of a haplotype whose repeat occupies
// [repeatStart, repeatEnd): flanks as matches, a longer or shorter repeat as an insertion or deletion at either locus
// edge (sometimes a motif into the flank), a read that runs from a flank into more repeat than the reference has as a
// soft clip (or matches with mismatches), a read inside the repeat placed in the reference repeat
Alignment alignRead(Rng& rng, const LocusLayout& layout, int64_t x, int64_t length, int64_t repeatStart, int64_t repeatEnd)
{
    const int64_t refRepeatLength = layout.locusEnd - layout.locusStart;
    const int64_t hapRepeatLength = repeatEnd - repeatStart;
    const int64_t end = x + length;
    if (end <= repeatStart)
        return { layout.hapStart + x, { cigarOp(length, BAM_CMATCH) } };
    if (x >= repeatEnd)
        return { layout.locusEnd + (x - repeatEnd), { cigarOp(length, BAM_CMATCH) } };
    if (x >= repeatStart && end <= repeatEnd)
    {
        const int64_t offset = refRepeatLength > length ? rng.integer(0, refRepeatLength - length) : 0;
        return { layout.locusStart + offset, { cigarOp(length, BAM_CMATCH) } };
    }
    if (x < repeatStart && end > repeatEnd)
    {
        const int64_t left = repeatStart - x;
        const int64_t right = end - repeatEnd;
        const int64_t difference = hapRepeatLength - refRepeatLength;
        if (difference == 0)
            return { layout.hapStart + x, { cigarOp(length, BAM_CMATCH) } };
        // Where the indel goes: the locus end, the locus start, or a motif into a flank when the read has room. Bases
        // of the right flank stay matched in each case.
        int64_t leftMatched = left + std::min(hapRepeatLength, refRepeatLength);
        const int placement = static_cast<int>(rng.integer(0, 3));
        if (placement == 1)
            leftMatched = left;
        else if (placement == 2 && left > layout.motifSize + 2)
            leftMatched = left - layout.motifSize;
        else if (placement == 3 && right > layout.motifSize + 2)
            leftMatched = left + std::min(hapRepeatLength, refRepeatLength) + layout.motifSize;
        if (difference > 0)
        {
            const int64_t rightMatched = length - leftMatched - difference;
            return { layout.hapStart + x,
                { cigarOp(leftMatched, BAM_CMATCH), cigarOp(difference, BAM_CINS), cigarOp(rightMatched, BAM_CMATCH) } };
        }
        const int64_t rightMatched = length - leftMatched;
        return { layout.hapStart + x,
            { cigarOp(leftMatched, BAM_CMATCH), cigarOp(-difference, BAM_CDEL), cigarOp(rightMatched, BAM_CMATCH) } };
    }
    if (x < repeatStart)
    {
        // From the left flank into the repeat
        const int64_t intoRepeat = end - repeatStart;
        if (intoRepeat <= refRepeatLength || rng.chance(0.3))
            return { layout.hapStart + x, { cigarOp(length, BAM_CMATCH) } };
        const int64_t matched = (repeatStart - x) + refRepeatLength;
        return { layout.hapStart + x, { cigarOp(matched, BAM_CMATCH), cigarOp(length - matched, BAM_CSOFT_CLIP) } };
    }
    // From the repeat into the right flank
    const int64_t inRepeat = repeatEnd - x;
    if (inRepeat <= refRepeatLength || rng.chance(0.3))
        return { layout.locusEnd - inRepeat, { cigarOp(length, BAM_CMATCH) } };
    const int64_t clipped = inRepeat - refRepeatLength;
    return { layout.locusStart, { cigarOp(clipped, BAM_CSOFT_CLIP), cigarOp(length - clipped, BAM_CMATCH) } };
}

// A random CIGAR whose query length is `length` (every BAM operation, including N, H, P and B)
vector<uint32_t> randomCigar(Rng& rng, int64_t length)
{
    vector<uint32_t> cigar;
    int64_t remaining = length;
    if (rng.chance(0.2))
        cigar.push_back(cigarOp(rng.integer(1, 5), BAM_CHARD_CLIP));
    while (remaining > 0)
    {
        const int op = static_cast<int>(rng.integer(0, 9));
        const bool consumesQuery = op == BAM_CMATCH || op == BAM_CINS || op == BAM_CSOFT_CLIP || op == BAM_CEQUAL
            || op == BAM_CDIFF;
        const int64_t opLength = consumesQuery ? rng.integer(1, std::min<int64_t>(remaining, 40)) : rng.integer(1, 12);
        cigar.push_back(cigarOp(opLength, op));
        if (consumesQuery)
            remaining -= opLength;
    }
    return cigar;
}

// Sequencing errors (substitutions), low-quality (lowercase) bases and Ns
void addReadErrors(Rng& rng, string& bases, double lowQualityRate)
{
    for (char& base : bases)
    {
        if (rng.chance(0.004))
            base = rng.base();
        if (rng.chance(0.0005))
            base = 'N';
        else if (rng.chance(lowQualityRate))
            base = static_cast<char>(std::tolower(base));
    }
}

string repeatSequence(Rng& rng, const string& motif, int64_t units)
{
    string sequence;
    for (int64_t i = 0; i < units; ++i)
        sequence += expandIupac(rng, motif);
    return sequence;
}

string randomMotif(Rng& rng)
{
    const int64_t sizes[] = { 1, 2, 2, 3, 3, 3, 3, 4, 4, 5, 5, 6, 6, 7, 8, 10, 12 };
    const int64_t size = sizes[rng.integer(0, 16)];
    if (size == 3 && rng.chance(0.05))
        return rng.chance(0.5) ? "GCN" : "AAR";
    string motif;
    do
    {
        motif = rng.bases(size);
    } while (size > 1 && motif.find_first_not_of(motif[0]) == string::npos);
    return motif;
}

int randomMode(uint64_t seed, int numLoci, const string& outDir)
{
    Rng rng(seed);
    const int regionExtensionLength = 250;
    const int readLength = rng.chance(0.5) ? 100 : 150;
    vector<Contig> contigs = { { "chr1", "", 0 }, { "chrX", "", 0 }, { "chrMissing", "", 2000000 } };
    for (int i : { 0, 1 })
        contigs[i].sequence = rng.bases(1500);

    std::ostringstream lociOut;
    std::ostringstream catalog;
    catalog << "[\n";
    size_t numPairs = 0;
    for (int locusIndex = 0; locusIndex < numLoci; ++locusIndex)
    {
        const string id = "L" + std::to_string(locusIndex);
        const int contigIndex = rng.chance(0.08) ? 1 : (rng.chance(0.02) ? 2 : 0);
        Contig& contig = contigs[contigIndex];
        const string motif = randomMotif(rng);
        const int64_t motifSize = motif.size();
        const int64_t refUnits = rng.integer(std::max<int64_t>(1, 6 / motifSize), std::max<int64_t>(2, 60 / motifSize));
        const bool twoRepeats = rng.chance(0.03);
        const bool referenceStretchNearby = rng.chance(0.08);

        // Reference: random flank, the repeat(s), random flank; a read-length stretch of the motif just left of the
        // locus for some loci
        string& sequence = contigIndex == 2 ? contigs[0].sequence : contig.sequence;  // chrMissing loci take chr1's
        string leftFlank = rng.bases(rng.integer(400, 700));
        if (referenceStretchNearby)
            leftFlank += repeatSequence(rng, motif, 200 / motifSize + 1) + rng.bases(rng.integer(5, 60));
        const int64_t locusStart = static_cast<int64_t>(sequence.size() + leftFlank.size());
        const string refRepeat = repeatSequence(rng, motif, refUnits);
        string secondMotif, interruption;
        int64_t secondStart = 0, secondUnits = 0;
        if (twoRepeats)
        {
            secondMotif = rng.bases(motifSize);
            interruption = rng.bases(rng.integer(2, 6));
            secondUnits = rng.integer(2, 8);
            secondStart = locusStart + refRepeat.size() + interruption.size();
        }
        const int64_t locusEnd = locusStart + refRepeat.size();
        const string tail = twoRepeats ? interruption + repeatSequence(rng, secondMotif, secondUnits) : "";
        const string rightFlank = rng.bases(rng.integer(400, 700));
        sequence += leftFlank + refRepeat + tail + rightFlank;
        if (contigIndex == 2)
            contig.size = std::max<int64_t>(contig.size, sequence.size() + 1000);

        // Catalog record
        std::ostringstream record;
        const string region = contig.name + ":" + std::to_string(locusStart) + "-" + std::to_string(locusEnd);
        record << "  {\"LocusId\": \"" << id << "\", ";
        if (twoRepeats)
        {
            record << "\"LocusStructure\": \"(" << motif << ")*" << interruption << "(" << secondMotif << ")*\", "
                   << "\"ReferenceRegion\": [\"" << region << "\", \"" << contig.name << ":" << secondStart << "-"
                   << secondStart + secondUnits * motifSize << "\"], \"VariantType\": [\"Repeat\", \"Repeat\"]";
        }
        else if (rng.chance(0.02))
        {
            // A single-region small-variant locus at the repeat's first base (declined before decoding)
            record << "\"LocusStructure\": \"(A|C)\", \"ReferenceRegion\": \"" << contig.name << ":" << locusStart
                   << "-" << locusStart + 1 << "\", \"VariantType\": \"SmallVariant\"";
        }
        else
        {
            record << "\"LocusStructure\": \"(" << motif << ")*\", \"ReferenceRegion\": \"" << region
                   << "\", \"VariantType\": \"" << (rng.chance(0.06) ? "RareRepeat" : "Repeat") << "\"";
        }
        if (rng.chance(0.1))
        {
            // The oracle checks the first repeat, and the port needs an ApplyTo that picks it if there are two
            const char* ops[] = { "<", "<=", "=", "!=", ">=", ">" };
            record << ", \"PlotReadVisualization\": [{\"If\": \"" << (rng.chance(0.5) ? "LongAllele" : "ShortAllele")
                   << "\", \"Is\": \"" << ops[rng.integer(0, 5)] << "\", \"Threshold\": "
                   << refUnits + rng.integer(-2, 3) << (twoRepeats ? ", \"ApplyTo\": [true, false]" : "") << "}]";
        }
        if (contigIndex == 1 && rng.chance(0.2))
            record << ", \"IsInsidePseudoautosomalRegion\": true";
        if (rng.chance(0.05))
            record << ", \"Gene\": \"G" << locusIndex << "\"";
        record << "}";
        catalog << (locusIndex ? ",\n" : "") << record.str();

        // The sample's two alleles, in units
        int64_t alleles[2] = { refUnits, refUnits };
        const int64_t pattern = rng.integer(0, 9);
        if (pattern <= 2)
            alleles[1] = std::max<int64_t>(0, refUnits + rng.integer(-3, 6));
        else if (pattern == 3)
            alleles[0] = alleles[1] = std::max<int64_t>(0, refUnits + rng.integer(-2, 4));
        else if (pattern == 4)
        {
            alleles[0] = std::max<int64_t>(0, refUnits + rng.integer(-3, 3));
            alleles[1] = std::max<int64_t>(0, refUnits + rng.integer(-3, 8));
        }
        else if (pattern == 5)
            alleles[1] = refUnits + rng.integer(1, 3) * readLength / motifSize;  // an expansion longer than a read
        // Haplotype repeats: a sequence-heterozygous pair of equal length, or an interruption
        string haplotypeRepeats[2] = { repeatSequence(rng, motif, alleles[0]), repeatSequence(rng, motif, alleles[1]) };
        if (rng.chance(0.15) && !haplotypeRepeats[1].empty())
            haplotypeRepeats[1][rng.integer(0, haplotypeRepeats[1].size() - 1)] = rng.base();
        if (rng.chance(0.1) && !haplotypeRepeats[0].empty())
            haplotypeRepeats[0][rng.integer(0, haplotypeRepeats[0].size() - 1)] = rng.base();

        const int64_t hapStart = std::max<int64_t>(0, locusStart - 600);
        const string refBeforeRepeat = sequence.substr(hapStart, locusStart - hapStart);
        const string refAfterRepeat = sequence.substr(locusEnd, 600);
        const LocusLayout layout { hapStart, locusStart, locusEnd, static_cast<int>(motifSize) };
        const int64_t windowStart = locusStart - regionExtensionLength;
        const int64_t windowEnd = (twoRepeats ? secondStart + secondUnits * motifSize : locusEnd) + regionExtensionLength;
        const double depth = rng.chance(0.15) ? rng.integer(1, 6) : rng.integer(8, 50);
        const int64_t numFragments = static_cast<int64_t>(depth * (windowEnd - windowStart + 400) / (2.0 * readLength));
        const double lowQualityRate = rng.chance(0.3) ? 0.08 : 0.01;
        const bool lowMapqLocus = rng.chance(0.1);

        vector<FullReadPair> pairs;
        for (int64_t fragmentIndex = 0; fragmentIndex < numFragments; ++fragmentIndex)
        {
            const string fragmentId = id + "_f" + std::to_string(fragmentIndex);
            // Stutter: a read pair whose repeat is a unit off its haplotype's
            const int haplotype = static_cast<int>(rng.integer(0, 1));
            string repeat = haplotypeRepeats[haplotype];
            if (rng.chance(0.08))
            {
                if (rng.chance(0.5))
                    repeat += repeatSequence(rng, motif, 1);
                else if (repeat.size() >= static_cast<size_t>(motifSize))
                    repeat.resize(repeat.size() - motifSize);
            }
            const string haplotypeSequence = refBeforeRepeat + repeat + refAfterRepeat;
            const int64_t repeatStart = refBeforeRepeat.size();
            const int64_t repeatEnd = repeatStart + repeat.size();
            const int64_t fragmentLength = rng.integer(readLength + 20, 3 * readLength);
            if (static_cast<int64_t>(haplotypeSequence.size()) < fragmentLength)
                continue;
            const int64_t fragmentStart = rng.integer(0, haplotypeSequence.size() - fragmentLength);
            const bool firstMateReversed = rng.chance(0.5);
            const int mapq = lowMapqLocus ? static_cast<int>(rng.integer(0, 30)) : (rng.chance(0.1) ? rng.integer(0, 59) : 60);

            std::optional<FullRead> reads[2];
            for (int mate : { 0, 1 })
            {
                const int64_t x = mate == 0 ? fragmentStart : fragmentStart + fragmentLength - readLength;
                string bases = haplotypeSequence.substr(x, readLength);
                addReadErrors(rng, bases, lowQualityRate);
                Alignment alignment = alignRead(rng, layout, x, readLength, repeatStart, repeatEnd);
                LinearAlignmentStats stats;
                stats.chromId = contigIndex;
                stats.pos = static_cast<int32_t>(alignment.pos);
                stats.mapq = mapq;
                stats.isPaired = true;
                stats.isMapped = true;
                stats.isMateMapped = true;
                stats.cigar = alignment.cigar;
                const bool inRepeat = x >= repeatStart && x + readLength <= repeatEnd;
                if (inRepeat)
                    stats.mapq = static_cast<int>(rng.integer(0, 3));
                if (inRepeat && rng.chance(0.5))
                {
                    stats.isMapped = false;
                    stats.cigar.clear();
                }
                if (rng.chance(0.03))
                    stats.cigar = randomCigar(rng, readLength);
                if (rng.chance(0.01))
                    stats.isSupplementaryAlignment = true;
                if (rng.chance(0.01))
                    stats.isSecondaryAlignment = true;
                if (rng.chance(0.02))
                {
                    stats.chromId = contigIndex == 0 ? 1 : 0;  // a mate mapped elsewhere
                    stats.pos = static_cast<int32_t>(rng.integer(0, 1000));
                }
                reads[mate].emplace(
                    Read(ReadId(fragmentId, mate == 0 ? MateNumber::kFirstMate : MateNumber::kSecondMate), bases,
                        mate == 0 ? firstMateReversed : !firstMateReversed),
                    stats);
            }
            // An unmapped mate is placed at its mate's position
            for (int mate : { 0, 1 })
            {
                if (!reads[mate]->s.isMapped)
                {
                    reads[mate]->s.chromId = reads[1 - mate]->s.chromId;
                    reads[mate]->s.pos = reads[1 - mate]->s.pos;
                    reads[1 - mate]->s.isMateMapped = false;
                }
                reads[mate]->s.mateChromId = reads[1 - mate]->s.chromId;
                reads[mate]->s.matePos = reads[1 - mate]->s.pos;
            }
            auto contained = [&](const FullRead& read) {
                return read.s.chromId == contigIndex && windowStart <= read.s.pos
                    && read.s.pos + static_cast<int64_t>(read.r.sequence().size()) <= windowEnd;
            };
            if (!contained(*reads[0]) && !contained(*reads[1]))
                continue;
            FullReadPair pair;
            pair.firstMate = std::move(reads[0]);
            if (!rng.chance(0.05))
                pair.secondMate = std::move(reads[1]);
            else if (!contained(*pair.firstMate))
                pair.firstMate = std::move(reads[1]);
            if (pair.secondMate && rng.chance(0.3))
                std::swap(pair.firstMate, pair.secondMate);
            pairs.push_back(std::move(pair));
        }
        std::sort(pairs.begin(), pairs.end(), [](const FullReadPair& a, const FullReadPair& b) {
            return a.firstMate->r.fragmentId() < b.firstMate->r.fragmentId();
        });
        lociOut << "L\t" << id << '\t' << (rng.chance(0.1) ? 1 : 0) << '\t' << pairs.size() << '\n';
        for (const auto& pair : pairs)
            writePair(lociOut, pair);
        numPairs += pairs.size();
    }
    catalog << "\n]\n";
    for (int i : { 0, 1 })
    {
        contigs[i].sequence += rng.bases(1500);
        contigs[i].size = contigs[i].sequence.size();
    }

    std::ofstream(outDir + "/catalog.json") << catalog.str();
    std::ofstream fasta(outDir + "/reference.fa");
    for (int i : { 0, 1 })
    {
        fasta << '>' << contigs[i].name << '\n';
        for (size_t start = 0; start < contigs[i].sequence.size(); start += 60)
            fasta << contigs[i].sequence.substr(start, 60) << '\n';
    }
    fasta.close();
    vector<std::pair<string, int64_t>> namesAndSizes;
    for (const auto& contig : contigs)
        namesAndSizes.emplace_back(contig.name, contig.size);
    writeHeader(std::cout, readLength, regionExtensionLength, ReferenceContigInfo(namesAndSizes));
    std::cout << lociOut.str();
    std::cerr << "random: loci=" << numLoci << " pairs=" << numPairs << std::endl;
    return 0;
}

// ---- run ----

vector<string> split(const string& line, char separator)
{
    vector<string> fields;
    std::stringstream in(line);
    string field;
    while (std::getline(in, field, separator))
        fields.push_back(field);
    return fields;
}

FullRead parseRead(const vector<string>& fields)
{
    LinearAlignmentStats stats;
    stats.chromId = std::stoi(fields[6]);
    stats.pos = std::stoi(fields[7]);
    stats.mapq = std::stoi(fields[8]);
    stats.mateChromId = std::stoi(fields[9]);
    stats.matePos = std::stoi(fields[10]);
    const string& flags = fields[11];
    stats.isPaired = flags[0] == '1';
    stats.isMapped = flags[1] == '1';
    stats.isMateMapped = flags[2] == '1';
    stats.isSupplementaryAlignment = flags[3] == '1';
    stats.isSecondaryAlignment = flags[4] == '1';
    stats.isFlaggedAsDuplicate = flags[5] == '1';
    stats.isFlaggedAsFailingQualityChecks = flags[6] == '1';
    if (fields[12] != "-")
        for (const string& op : split(fields[12], ','))
            stats.cigar.push_back(static_cast<uint32_t>(std::stoul(op)));
    return FullRead(Read(ReadId(fields[2], fields[3] == "1" ? MateNumber::kFirstMate : MateNumber::kSecondMate),
                        fields[4], fields[5] == "1"),
        stats);
}

string readFile(const string& path)
{
    std::ifstream in(path, std::ios::binary);
    std::stringstream text;
    text << in.rdbuf();
    return text.str();
}

// Whether no read counts towards the locus's coverage. Under only-quick, the oracle then writes a no-call even if the
// minimum coverage is 0, while the port declines the locus.
bool hasNoCoverage(
    const ProgramParameters& params, const ReferenceContigInfo& contigInfo, const LocusDescription& locus,
    const vector<std::shared_ptr<FullReadPair>>& readPairs)
{
    const GenomicRegion region = locus.referenceRegion(0);
    LocusStatsCalculatorFromReadAlignments calculator(
        locus.chromType(), region, params.heuristics().regionExtensionLength(),
        contigInfo.getContigSize(region.contigIndex()));
    for (const auto& readPair : readPairs)
        calculator.inspect(*readPair);
    return calculator.estimate(params.sample().sex()).meanReadLength() == 0;
}

int runMode(const string& dumpPath, const string& catalogPath, const string& referencePath, const string& config,
    const string& workDir)
{
    std::ifstream dump(dumpPath);
    string line;
    std::getline(dump, line);
    const vector<string> header = split(line, '\t');
    if (header.size() != 3 || header[0] != "H")
        throw std::runtime_error("no header line in " + dumpPath);
    const int typicalReadLength = std::stoi(header[1]);
    const int regionExtensionLength = std::stoi(header[2]);
    vector<std::pair<string, int64_t>> namesAndSizes;
    while (dump.peek() == 'C' && std::getline(dump, line))
    {
        const vector<string> fields = split(line, '\t');
        namesAndSizes.emplace_back(fields[1], std::stoll(fields[2]));
    }
    const ReferenceContigInfo contigInfo(namesAndSizes);
    const ProgramParameters params = makeParams(catalogPath, referencePath, regionExtensionLength, config);
    FastaReference reference(referencePath, contigInfo);
    const LocusDescriptionCatalog catalog = loadLocusDescriptions(params, reference);
    std::map<string, size_t> indexById;
    for (size_t index = 0; index != catalog.size(); ++index)
        indexById[catalog[index].locusId()] = index;

    const string jsonPath = workDir + "/run.json";
    const string vcfPath = workDir + "/run.vcf";
    struct Outcome
    {
        string locusId;
        string result;
        string decodeError;
        std::uintmax_t jsonStart, jsonEnd, vcfStart, vcfEnd;
    };
    vector<Outcome> outcomes;
    {
        IterativeJsonWriter jsonWriter(
            params.sample(), contigInfo, jsonPath, params.copyCatalogFields(), params.genotypeQualityModel().get());
        IterativeVcfWriter vcfWriter(params.sample().id(), reference, {}, vcfPath);
        while (std::getline(dump, line))
        {
            const vector<string> fields = split(line, '\t');
            if (fields[0] != "L")
                throw std::runtime_error("expected a locus line: " + line);
            const bool reservoirSampled = fields[2] == "1";
            const size_t numPairs = std::stoul(fields[3]);
            vector<std::shared_ptr<FullReadPair>> readPairs;
            for (size_t pairIndex = 0; pairIndex != numPairs; ++pairIndex)
            {
                std::getline(dump, line);
                const int numReads = std::stoi(split(line, '\t')[1]);
                auto pair = std::make_shared<FullReadPair>();
                for (int readIndex = 0; readIndex != numReads; ++readIndex)
                {
                    std::getline(dump, line);
                    const vector<string> readFields = split(line, '\t');
                    (readFields[1] == "1" ? pair->firstMate : pair->secondMate) = parseRead(readFields);
                }
                readPairs.push_back(pair);
            }
            const LocusDescription& locus = catalog.at(indexById.at(fields[1]));
            Outcome outcome { fields[1], "", "", jsonWriter.flushAndGetFileSize(), 0, vcfWriter.flushAndGetFileSize(), 0 };
            try
            {
                const bool done = processLocusFast(
                    params, reference, locus, readPairs, reservoirSampled, typicalReadLength, jsonWriter, vcfWriter);
                outcome.result = done ? "done" : "declined";
                if (done)
                {
                    try
                    {
                        decodeLocusSpecification(locus, reference, params.heuristics(), false);
                    }
                    catch (const std::exception& e)
                    {
                        outcome.decodeError = e.what();
                    }
                }
            }
            catch (const std::exception& e)
            {
                outcome.result = string("EXC ") + e.what();
            }
            outcome.jsonEnd = jsonWriter.flushAndGetFileSize();
            outcome.vcfEnd = vcfWriter.flushAndGetFileSize();
            if (outcome.result == "done" && outcome.decodeError.empty()
                && hasNoCoverage(params, contigInfo, locus, readPairs))
            {
                outcome.result = "declined";
                outcome.jsonStart = outcome.jsonEnd;
                outcome.vcfStart = outcome.vcfEnd;
            }
            outcomes.push_back(outcome);
        }
        jsonWriter.close();
        vcfWriter.close();
    }
    const string jsonText = readFile(jsonPath);
    const string vcfText = readFile(vcfPath);
    for (const Outcome& outcome : outcomes)
    {
        string json = jsonText.substr(outcome.jsonStart, outcome.jsonEnd - outcome.jsonStart);
        if (json.compare(0, 2, ", ") == 0)
            json.erase(0, 2);
        std::cout << "L\t" << outcome.locusId << '\t' << outcome.result << '\n';
        if (!outcome.decodeError.empty())
            std::cout << "E\t" << outcome.decodeError << '\n';
        std::cout << json << "\n--\n"
                  << vcfText.substr(outcome.vcfStart, outcome.vcfEnd - outcome.vcfStart) << "==\n";
    }
    return 0;
}

} // namespace

int main(int argc, char** argv)
{
    spdlog::set_level(spdlog::level::off);
    try
    {
        const vector<string> args(argv + 1, argv + argc);
        if (args.size() == 4 && args[0] == "dump")
            return dumpMode(args[1], args[2], args[3]);
        if (args.size() == 4 && args[0] == "random")
            return randomMode(std::stoull(args[1]), std::stoi(args[2]), args[3]);
        if (args.size() == 6 && args[0] == "run")
            return runMode(args[1], args[2], args[3], args[4], args[5]);
        if (args.size() == 2 && args[0] == "check-config")
        {
            makeParams("", "", 0, args[1]);
            return 0;
        }
        std::cerr << "usage: quick_harness dump CATALOG REFERENCE READS | random SEED NUM_LOCI OUT_DIR | "
                     "run DUMP CATALOG REFERENCE CONFIG WORK_DIR | check-config CONFIG\n";
        return 2;
    }
    catch (const std::exception& e)
    {
        std::cerr << "error: " << e.what() << std::endl;
        return 1;
    }
}
