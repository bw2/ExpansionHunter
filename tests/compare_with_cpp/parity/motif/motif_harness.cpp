// Differential harness for the Rust port (motif composition and the RFC1 motif analysis).
//
// The C++ side writes the inputs once, as a text dump; the oracle (this program's "analyze" mode) and the Rust example
// crates/ehunter/examples/motif_parity.rs both run the ported functions on every record of the same dump and print the
// same canonical lines, which run_motif_parity.sh compares by SHA-1, except the counts of each allele and whether there
// are any, which Rust computes differently on purpose.
//
// Usage:
//   harness dump <catalog.json> <reference.fa> <reads.bam|cram>  > dump.txt
//       a motif record for every locus of the catalog that decodes, has no RareRepeat and that addMotifComposition
//       computes a composition for (one repeat, an eligible motif): the reads seeking mode collects for it (its target
//       regions, then far mates), kept as copies before graph alignment, exactly as genotypeLocusWithSeekingModeReads
//       does; the oracle's genotype and mean fragment length; the locus fields addMotifComposition reads from the
//       reference. Each locus is also genotyped by the oracle's own genotypeLocusWithSeekingModeReads with
//       --output-motif-composition all-loci, whose composition must equal the one computed from the record (a check of
//       the dump; the counts go to stderr).
//   harness random-motif <seed> <num_cases>  > dump.txt
//       pseudo-random loci (splitmix64) with simulated reads, their BAM-style alignments (CIGARs with soft clips,
//       insertions and deletions around the repeat edges), mates, unmapped and far-placed in-repeat reads, base
//       qualities, KnownMotifs lists and genotypes
//   harness random-rfc1 <seed> <num_cases>  > dump.txt
//       pseudo-random RFC1 alignment buffers: reads of random alleles made of RFC1-like motifs, with graph alignments
//       to a three-node (AARRG)* graph, strands, base qualities, genotypes, depths and read lengths
//   harness random-poisson <seed> <num_cases>  > dump.txt
//       pseudo-random (mean, count) pairs for computePoissonUpperTail across every branch of boost::math::gamma_p
//   harness analyze <dump.txt>  > out.txt
//
// Dump format (tab-separated):
//   M <id> <contig> <start> <end> <catalog motif> <reference repeat> <left flank> <right flank> <mean fragment length>
//     <flank length>
//   K <n> <KnownMotifs entry as written> ...
//   G <number of alleles 0|1|2> <short allele> <long allele>     (0: no genotype)
//   R <fragment id> <read 1 or -> <read 2 or ->, a read being 8 fields: <mate number> <is reversed> <bases> <contig>
//     <pos> <mapq> <flags: 1 paired, 2 mapped, 4 mate mapped, 8 supplementary, 16 secondary> <CIGAR as comma-separated
//     BAM-encoded operations, or *>
//   F <id> <left flank> <right flank> <number of alleles 1|2> <short allele> <long allele> <depth as 16 hex digits>
//     <mean read length>
//   f <fragment id> <read bases> <read path start> <read graph CIGAR> <read is forward> <mate bases> <mate path start>
//     <mate graph CIGAR> <mate is forward>
//   E                                  ends an M or F record
//   Q <mean as 16 hex digits> <count>
//
// Output (analyze): for each motif record and each (loci-with-non-ref-motifs flag, collectReadRunEvidence flag) in
// (0,0), (0,1), (1,0), (1,1): "C <id> <nonref> <collect> NONE", or "C <id> <nonref> <collect> <motifs> <has allele
// blocks>" and, per group (0 locus, 1 allele 1, 2 allele 2), "g <group> <motifs> <motif pairs> <pairs into gap>
// <unincorporated boundary insertions>" and per read-run evidence entry "e <group> <motif id> <reads in group>
// <spanning reads in group> <max runs> <spanning max runs> <truncated max runs>"; then "k <id> <validated KnownMotifs>".
// For each RFC1 record "r <id> <call> <description>" or "r <id> ERR <message>"; for each Q line
// "q <mean> <count> <tail as 16 hex digits>".

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <boost/optional.hpp>
#include <htslib/sam.h>

#include "spdlog/spdlog.h"

#include "graphalign/GraphAlignment.hh"
#include "graphalign/GraphAlignmentOperations.hh"
#include "graphcore/Graph.hh"
#include "graphutils/SequenceOperations.hh"

#include "core/Parameters.hh"
#include "core/Read.hh"
#include "core/ReadPairs.hh"
#include "io/GraphBlueprint.hh"
#include "io/LocusSpecDecoding.hh"
#include "io/RegionGraph.hh"
#include "locus/AlignmentBuffer.hh"
#include "locus/LocusSpecification.hh"
#include "locus/MotifComposition.hh"
#include "locus/RFC1MotifAnalysis.hh"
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
// Records
// ----------------------------------------------------------------------------------------------------------------

struct MotifRecord
{
    string id;
    MotifCompositionLocus locus;
    int64_t flankLength = 1000;
    vector<string> knownMotifsAsWritten;
    int numAlleles = 0;
    int shortAllele = 0;
    int longAllele = 0;
    vector<FullReadPair> readPairs;
};

struct Rfc1Fragment
{
    string fragmentId;
    string readBases;
    int readStart = 0;
    string readCigar;
    bool readIsForward = true;
    string mateBases;
    int mateStart = 0;
    string mateCigar;
    bool mateIsForward = false;
};

struct Rfc1Record
{
    string id;
    string leftFlank;
    string rightFlank;
    int numAlleles = 1;
    int shortAllele = 0;
    int longAllele = 0;
    double depth = 0;
    int meanReadLength = 0;
    vector<Rfc1Fragment> fragments;
};

void writeRead(std::ostream& out, const std::optional<FullRead>& read)
{
    if (!read)
    {
        out << "\t-";
        return;
    }
    const LinearAlignmentStats& s = read->s;
    const int flags = (s.isPaired ? 1 : 0) | (s.isMapped ? 2 : 0) | (s.isMateMapped ? 4 : 0)
        | (s.isSupplementaryAlignment ? 8 : 0) | (s.isSecondaryAlignment ? 16 : 0);
    out << "\t" << (read->r.isFirstMate() ? 1 : 2) << "\t" << read->r.isReversed() << "\t" << read->r.sequence() << "\t"
        << s.chromId << "\t" << s.pos << "\t" << s.mapq << "\t" << flags << "\t"
        << (s.cigar.empty() ? string("*") : join(s.cigar));
}

void writeMotifRecord(std::ostream& out, const MotifRecord& record)
{
    const MotifCompositionLocus& locus = record.locus;
    out << "M\t" << record.id << "\t" << locus.contigIndex << "\t" << locus.locusStart << "\t" << locus.locusEnd << "\t"
        << locus.catalogMotif << "\t" << locus.referenceRepeatSequence << "\t" << locus.leftFlankSequence << "\t"
        << locus.rightFlankSequence << "\t" << locus.meanFragmentLength << "\t" << record.flankLength << "\n";
    out << "K\t" << record.knownMotifsAsWritten.size();
    for (const string& motif : record.knownMotifsAsWritten)
    {
        out << "\t" << motif;
    }
    out << "\n";
    out << "G\t" << record.numAlleles << "\t" << record.shortAllele << "\t" << record.longAllele << "\n";
    for (const FullReadPair& pair : record.readPairs)
    {
        const FullRead& anyRead = pair.firstMate ? *pair.firstMate : *pair.secondMate;
        out << "R\t" << anyRead.r.fragmentId();
        writeRead(out, pair.firstMate);
        writeRead(out, pair.secondMate);
        out << "\n";
    }
    out << "E\n";
}

void writeRfc1Record(std::ostream& out, const Rfc1Record& record)
{
    out << "F\t" << record.id << "\t" << record.leftFlank << "\t" << record.rightFlank << "\t" << record.numAlleles
        << "\t" << record.shortAllele << "\t" << record.longAllele << "\t" << hexBits(record.depth) << "\t"
        << record.meanReadLength << "\n";
    for (const Rfc1Fragment& f : record.fragments)
    {
        out << "f\t" << f.fragmentId << "\t" << f.readBases << "\t" << f.readStart << "\t" << f.readCigar << "\t"
            << f.readIsForward << "\t" << f.mateBases << "\t" << f.mateStart << "\t" << f.mateCigar << "\t"
            << f.mateIsForward << "\n";
    }
    out << "E\n";
}

std::optional<FullRead> parseRead(const vector<string>& fields, size_t& index, const string& fragmentId)
{
    if (fields.at(index) == "-")
    {
        ++index;
        return std::nullopt;
    }
    const MateNumber mateNumber = fields.at(index) == "1" ? MateNumber::kFirstMate : MateNumber::kSecondMate;
    const bool isReversed = fields.at(index + 1) == "1";
    Read read(ReadId(fragmentId, mateNumber), fields.at(index + 2), isReversed);
    LinearAlignmentStats stats;
    stats.chromId = std::stoi(fields.at(index + 3));
    stats.pos = std::stoi(fields.at(index + 4));
    stats.mapq = std::stoi(fields.at(index + 5));
    const int flags = std::stoi(fields.at(index + 6));
    stats.isPaired = flags & 1;
    stats.isMapped = flags & 2;
    stats.isMateMapped = flags & 4;
    stats.isSupplementaryAlignment = flags & 8;
    stats.isSecondaryAlignment = flags & 16;
    const string& cigar = fields.at(index + 7);
    if (cigar != "*")
    {
        std::istringstream operations(cigar);
        string operation;
        while (std::getline(operations, operation, ','))
        {
            stats.cigar.push_back(static_cast<uint32_t>(std::stoul(operation)));
        }
    }
    index += 8;
    return FullRead(std::move(read), std::move(stats));
}

// ----------------------------------------------------------------------------------------------------------------
// analyze mode
// ----------------------------------------------------------------------------------------------------------------

void printCounts(std::ostream& out, int group, const MotifCompositionCounts& counts)
{
    writeCounts(out, group, counts);
    writeEvidence(out, group, counts);
}

void printComposition(
    std::ostream& out, const string& id, int nonref, int collect, const optional<MotifComposition>& composition)
{
    out << "C\t" << id << "\t" << nonref << "\t" << collect << "\t";
    if (!composition)
    {
        out << "NONE\n";
        return;
    }
    out << join(composition->motifs) << "\t" << composition->hasAlleleBlocks << "\n";
    printCounts(out, 0, composition->locus);
    printCounts(out, 1, composition->allele1);
    printCounts(out, 2, composition->allele2);
}

optional<RepeatGenotype> genotypeOf(const MotifRecord& record)
{
    if (record.numAlleles == 0)
    {
        return boost::none;
    }
    const int motifSize = record.locus.catalogMotif.size();
    return record.numAlleles == 1 ? RepeatGenotype(motifSize, { record.shortAllele })
                                  : RepeatGenotype(motifSize, { record.shortAllele, record.longAllele });
}

optional<MotifComposition> computeFromRecord(const MotifRecord& record, bool nonref, bool collect)
{
    MotifCompositionLocus locus = record.locus;
    locus.knownMotifs
        = validateKnownMotifs(record.knownMotifsAsWritten, static_cast<int>(locus.catalogMotif.size()), record.id);
    vector<const FullReadPair*> pairs;
    for (const FullReadPair& pair : record.readPairs)
    {
        pairs.push_back(&pair);
    }
    return computeMotifComposition(
        locus, record.flankLength, pairs, genotypeOf(record), nonref, /* offtargetReadPairs */ {}, collect);
}

void analyzeMotifRecord(std::ostream& out, const MotifRecord& record)
{
    for (int nonref = 0; nonref != 2; ++nonref)
    {
        for (int collect = 0; collect != 2; ++collect)
        {
            printComposition(out, record.id, nonref, collect, computeFromRecord(record, nonref, collect));
        }
    }
    out << "k\t" << record.id << "\t"
        << join(validateKnownMotifs(
               record.knownMotifsAsWritten, static_cast<int>(record.locus.catalogMotif.size()), record.id))
        << "\n";
}

void analyzeRfc1Record(std::ostream& out, const Rfc1Record& record)
{
    out << "r\t" << record.id << "\t";
    try
    {
        const graphtools::Graph graph
            = makeRegionGraph(decodeFeaturesFromRegex(record.leftFlank + "(AARRG)*" + record.rightFlank));
        locus::AlignmentBuffer buffer;
        for (const Rfc1Fragment& f : record.fragments)
        {
            locus::AlignedFragment fragment { f.fragmentId,
                f.readBases,
                graphtools::decodeGraphAlignment(f.readStart, f.readCigar, &graph),
                f.readIsForward,
                f.mateBases,
                graphtools::decodeGraphAlignment(f.mateStart, f.mateCigar, &graph),
                f.mateIsForward,
                /* isOfftargetIrrPair */ false };
            buffer.tryInsertFragment(fragment);
        }
        const AlleleCount alleleCount = record.numAlleles == 1 ? AlleleCount::kOne : AlleleCount::kTwo;
        LocusFindings findings(LocusStats(alleleCount, record.meanReadLength, 0, record.depth));
        const RepeatGenotype genotype = record.numAlleles == 1
            ? RepeatGenotype(5, { record.shortAllele })
            : RepeatGenotype(5, { record.shortAllele, record.longAllele });
        findings.findingsForEachVariant.emplace(
            "RFC1",
            std::make_unique<RepeatFindings>(
                CountTable(), CountTable(), CountTable(), alleleCount, genotype, GenotypeFilter()));
        runRFC1MotifAnalysis(buffer, findings);
        const auto status
            = dynamic_cast<const RepeatFindings*>(findings.findingsForEachVariant.at("RFC1").get())->getRFC1Status();
        out << label(status->call) << "\t" << status->description << "\n";
    }
    catch (const std::exception& e)
    {
        out << "ERR\t" << e.what() << "\n";
    }
}

int analyzeMode(const string& dumpPath)
{
    std::ifstream in(dumpPath);
    if (!in)
    {
        throw std::runtime_error("cannot open " + dumpPath);
    }
    std::ostream& out = std::cout;
    string line;
    optional<MotifRecord> motifRecord;
    optional<Rfc1Record> rfc1Record;
    while (std::getline(in, line))
    {
        const vector<string> fields = split(line, '\t');
        const string& kind = fields.at(0);
        if (kind == "M")
        {
            motifRecord = MotifRecord();
            motifRecord->id = fields.at(1);
            MotifCompositionLocus& locus = motifRecord->locus;
            locus.contigIndex = std::stoi(fields.at(2));
            locus.locusStart = std::stoll(fields.at(3));
            locus.locusEnd = std::stoll(fields.at(4));
            locus.catalogMotif = fields.at(5);
            locus.referenceRepeatSequence = fields.at(6);
            locus.leftFlankSequence = fields.at(7);
            locus.rightFlankSequence = fields.at(8);
            locus.meanFragmentLength = std::stoi(fields.at(9));
            motifRecord->flankLength = std::stoll(fields.at(10));
        }
        else if (kind == "K")
        {
            const size_t count = std::stoul(fields.at(1));
            for (size_t index = 0; index != count; ++index)
            {
                motifRecord->knownMotifsAsWritten.push_back(fields.at(2 + index));
            }
        }
        else if (kind == "G")
        {
            motifRecord->numAlleles = std::stoi(fields.at(1));
            motifRecord->shortAllele = std::stoi(fields.at(2));
            motifRecord->longAllele = std::stoi(fields.at(3));
        }
        else if (kind == "R")
        {
            FullReadPair pair;
            size_t index = 2;
            pair.firstMate = parseRead(fields, index, fields.at(1));
            pair.secondMate = parseRead(fields, index, fields.at(1));
            motifRecord->readPairs.push_back(pair);
        }
        else if (kind == "F")
        {
            rfc1Record = Rfc1Record();
            rfc1Record->id = fields.at(1);
            rfc1Record->leftFlank = fields.at(2);
            rfc1Record->rightFlank = fields.at(3);
            rfc1Record->numAlleles = std::stoi(fields.at(4));
            rfc1Record->shortAllele = std::stoi(fields.at(5));
            rfc1Record->longAllele = std::stoi(fields.at(6));
            rfc1Record->depth = fromHexBits(fields.at(7));
            rfc1Record->meanReadLength = std::stoi(fields.at(8));
        }
        else if (kind == "f")
        {
            Rfc1Fragment f;
            f.fragmentId = fields.at(1);
            f.readBases = fields.at(2);
            f.readStart = std::stoi(fields.at(3));
            f.readCigar = fields.at(4);
            f.readIsForward = fields.at(5) == "1";
            f.mateBases = fields.at(6);
            f.mateStart = std::stoi(fields.at(7));
            f.mateCigar = fields.at(8);
            f.mateIsForward = fields.at(9) == "1";
            rfc1Record->fragments.push_back(f);
        }
        else if (kind == "E")
        {
            if (motifRecord)
            {
                analyzeMotifRecord(out, *motifRecord);
                motifRecord = boost::none;
            }
            if (rfc1Record)
            {
                analyzeRfc1Record(out, *rfc1Record);
                rfc1Record = boost::none;
            }
        }
        else if (kind == "Q")
        {
            const double mean = fromHexBits(fields.at(1));
            const int count = std::stoi(fields.at(2));
            out << "q\t" << fields.at(1) << "\t" << count << "\t"
                << hexBits(motifcomposition::computePoissonUpperTail(mean, count)) << "\n";
        }
    }
    return 0;
}

// ----------------------------------------------------------------------------------------------------------------
// dump mode: the reads seeking mode collects for each locus
// ----------------------------------------------------------------------------------------------------------------

int dumpMode(const string& catalogPath, const string& referencePath, const string& readsPath)
{
    const HeuristicParameters& heuristicParams = heuristics();
    SeekingInput input(
        catalogPath, referencePath, readsPath, heuristicParams, MotifCompositionMode::kAllLoci, false, false);

    std::ostream& out = std::cout;
    size_t numLoci = 0, numRecords = 0, numReadPairs = 0, numChecked = 0, numMismatches = 0, numWithComposition = 0;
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
        // The oracle's own seeking-mode genotyping, with its motif composition
        optional<LocusFindings> findings;
        try
        {
            findings = input.genotype(makeSeekingAnalyzers(*spec, heuristicParams));
        }
        catch (const std::exception&)
        {
            continue;
        }
        const auto findingsIt = findings->findingsForEachVariant.find(variantSpec->id());
        const RepeatFindings* repeatFindings = findingsIt == findings->findingsForEachVariant.end()
            ? nullptr
            : dynamic_cast<const RepeatFindings*>(findingsIt->second.get());
        if (repeatFindings == nullptr)
        {
            continue;
        }

        auto analyzers = makeSeekingAnalyzers(*spec, heuristicParams);
        const AnalyzerFinder analyzerFinder(analyzers);
        const FullReadPairs readPairs = input.collectReads(analyzers, analyzerFinder);

        MotifRecord record;
        record.id = spec->locusId();
        record.flankLength = heuristicParams.regionExtensionLength();
        record.knownMotifsAsWritten = spec->knownMotifs();
        for (const FullReadPair* readPair : motifReadPairs(readPairs, analyzerFinder))
        {
            record.readPairs.push_back(*readPair);
        }
        record.locus = motifCompositionLocus(*spec, *variantSpec, input.reference, findings->stats.meanFragLength());
        if (repeatFindings->optionalGenotype())
        {
            const RepeatGenotype& genotype = *repeatFindings->optionalGenotype();
            record.numAlleles = genotype.numAlleles();
            record.shortAllele = genotype.shortAlleleSizeInUnits();
            record.longAllele = genotype.longAlleleSizeInUnits();
        }
        writeMotifRecord(out, record);
        ++numRecords;
        numReadPairs += record.readPairs.size();

        // The record must give the oracle's own composition (all-loci, no read-run evidence); a locus without reads has
        // the empty composition, which addMotifComposition sets without calling computeMotifComposition
        std::ostringstream expected, observed;
        printComposition(expected, record.id, 0, 0, repeatFindings->motifComposition());
        const optional<MotifComposition> composition = record.readPairs.empty()
            ? optional<MotifComposition>(MotifComposition())
            : computeFromRecord(record, false, false);
        printComposition(observed, record.id, 0, 0, composition);
        numWithComposition += composition && !composition->motifs.empty();
        ++numChecked;
        if (expected.str() != observed.str())
        {
            ++numMismatches;
            std::fprintf(stderr, "check mismatch at %s:\n%s---\n%s", record.id.c_str(), expected.str().c_str(),
                observed.str().c_str());
        }
    }
    std::fprintf(stderr,
        "dump: %zu loci, %zu motif records (%zu with motifs), %zu read pairs; check: %zu records, %zu mismatches\n",
        numLoci, numRecords, numWithComposition, numReadPairs, numChecked, numMismatches);
    return numMismatches == 0 ? 0 : 3;
}

// ----------------------------------------------------------------------------------------------------------------
// random modes
// ----------------------------------------------------------------------------------------------------------------

// The sequence with each of R, Y, S, W, K, M and N replaced by a random base it stands for (more codes than the shared
// expandIupac, drawn differently)
string expandAllIupac(Rng& rng, const string& sequence)
{
    string expanded = sequence;
    for (char& base : expanded)
    {
        const char* choices = nullptr;
        switch (base)
        {
        case 'R': choices = "AG"; break;
        case 'Y': choices = "CT"; break;
        case 'S': choices = "CG"; break;
        case 'W': choices = "AT"; break;
        case 'K': choices = "GT"; break;
        case 'M': choices = "AC"; break;
        case 'N': choices = "ACGT"; break;
        default: break;
        }
        if (choices != nullptr)
        {
            base = choices[rng.integer(0, static_cast<int64_t>(std::strlen(choices)) - 1)];
        }
    }
    return expanded;
}

string repeatOf(Rng& rng, const string& motif, int64_t units)
{
    string sequence;
    for (int64_t unit = 0; unit < units; ++unit)
    {
        sequence += expandAllIupac(rng, motif);
    }
    return sequence;
}

string rotate(const string& motif, size_t shift)
{
    shift %= motif.size();
    return motif.substr(shift) + motif.substr(0, shift);
}

string mutateBases(Rng& rng, const string& sequence, double rate)
{
    string mutated = sequence;
    for (char& base : mutated)
    {
        if (rng.chance(rate))
        {
            base = rng.base();
        }
    }
    return mutated;
}

// Lower-cases (low quality) a run at the 3' end in sequencing order, sprinkled bases, or the whole read; adds Ns
string addQualities(Rng& rng, string bases, bool isReversed)
{
    const double pattern = rng.unif();
    if (pattern < 0.25 && !bases.empty())
    {
        const int64_t runLength = rng.integer(1, std::min<int64_t>(80, bases.size()));
        for (int64_t index = 0; index != runLength; ++index)
        {
            const size_t position = isReversed ? index : bases.size() - 1 - index;
            bases[position] = static_cast<char>(std::tolower(bases[position]));
        }
    }
    else if (pattern < 0.40)
    {
        const double rate = rng.pick(vector<double> { 0.01, 0.05, 0.3 });
        for (char& base : bases)
        {
            if (rng.chance(rate))
            {
                base = static_cast<char>(std::tolower(base));
            }
        }
    }
    else if (pattern < 0.43)
    {
        std::transform(bases.begin(), bases.end(), bases.begin(), [](char base) { return std::tolower(base); });
    }
    if (rng.chance(0.05) && !bases.empty())
    {
        bases[rng.integer(0, bases.size() - 1)] = rng.chance(0.5) ? 'N' : 'n';
    }
    return bases;
}

uint32_t cigarOp(int64_t length, int operation)
{
    return (static_cast<uint32_t>(length) << BAM_CIGAR_SHIFT) | static_cast<uint32_t>(operation);
}

struct CigarOp
{
    int op; // BAM_CMATCH, BAM_CINS, BAM_CDEL, BAM_CSOFT_CLIP
    int64_t length;
};

// The alignment of the haplotype window [start, end) given the haplotype's operations against the reference (M, I and
// D only), as (reference position of the first aligned base, CIGAR); none if no base aligns
optional<std::pair<int64_t, vector<CigarOp>>> alignWindow(
    const vector<CigarOp>& haplotypeOps, int64_t referenceStart, int64_t start, int64_t end)
{
    vector<CigarOp> ops;
    int64_t haplotypePosition = 0;
    int64_t referencePosition = referenceStart;
    optional<int64_t> firstAlignedReferencePosition;
    for (const CigarOp& op : haplotypeOps)
    {
        if (op.op == BAM_CDEL)
        {
            if (haplotypePosition > start && haplotypePosition < end)
            {
                ops.push_back(op);
            }
            referencePosition += op.length;
            continue;
        }
        const int64_t overlapStart = std::max(start, haplotypePosition);
        const int64_t overlapEnd = std::min(end, haplotypePosition + op.length);
        if (overlapStart < overlapEnd)
        {
            if (op.op == BAM_CMATCH && !firstAlignedReferencePosition)
            {
                firstAlignedReferencePosition = referencePosition + (overlapStart - haplotypePosition);
            }
            ops.push_back({ op.op, overlapEnd - overlapStart });
        }
        if (op.op == BAM_CMATCH)
        {
            referencePosition += op.length;
        }
        haplotypePosition += op.length;
    }
    if (!firstAlignedReferencePosition)
    {
        return boost::none;
    }
    // Insertions at the ends become soft clips (a deletion is kept only between aligned bases)
    if (ops.front().op == BAM_CINS)
    {
        ops.front().op = BAM_CSOFT_CLIP;
    }
    if (ops.back().op == BAM_CINS)
    {
        ops.back().op = BAM_CSOFT_CLIP;
    }
    return std::make_pair(*firstAlignedReferencePosition, ops);
}

// Turns up to `length` query bases at the start (atStart) or end of the alignment into a soft clip; returns the new
// reference start
int64_t softClip(vector<CigarOp>& ops, int64_t referenceStart, int64_t length, bool atStart)
{
    vector<CigarOp> result;
    int64_t remaining = length;
    int64_t clipped = 0;
    vector<CigarOp> sequence = ops;
    if (!atStart)
    {
        std::reverse(sequence.begin(), sequence.end());
    }
    size_t index = 0;
    // Existing soft clip at that end
    if (index < sequence.size() && sequence[index].op == BAM_CSOFT_CLIP)
    {
        clipped += sequence[index].length;
        ++index;
    }
    int64_t referenceConsumed = 0;
    while (index < sequence.size() && remaining > 0)
    {
        CigarOp& op = sequence[index];
        if (op.op == BAM_CDEL)
        {
            referenceConsumed += op.length;
            ++index;
            continue;
        }
        if (op.op == BAM_CSOFT_CLIP)
        {
            break;
        }
        const int64_t take = std::min(remaining, op.length);
        clipped += take;
        remaining -= take;
        if (op.op == BAM_CMATCH)
        {
            referenceConsumed += take;
        }
        op.length -= take;
        if (op.length == 0)
        {
            ++index;
        }
    }
    // Leading deletions after the clip are dropped
    while (index < sequence.size() && sequence[index].op == BAM_CDEL)
    {
        referenceConsumed += sequence[index].length;
        ++index;
    }
    bool hasMatch = false;
    for (size_t rest = index; rest != sequence.size(); ++rest)
    {
        hasMatch = hasMatch || (sequence[rest].op == BAM_CMATCH && sequence[rest].length > 0);
    }
    if (!hasMatch)
    {
        return referenceStart;
    }
    if (clipped > 0)
    {
        result.push_back({ BAM_CSOFT_CLIP, clipped });
    }
    for (; index != sequence.size(); ++index)
    {
        if (sequence[index].length > 0)
        {
            result.push_back(sequence[index]);
        }
    }
    if (!atStart)
    {
        std::reverse(result.begin(), result.end());
    }
    ops = result;
    return atStart ? referenceStart + referenceConsumed : referenceStart;
}

vector<uint32_t> encodeCigar(Rng& rng, const vector<CigarOp>& ops)
{
    vector<uint32_t> cigar;
    for (const CigarOp& op : ops)
    {
        int operation = op.op;
        if (operation == BAM_CMATCH && rng.chance(0.03))
        {
            operation = rng.chance(0.5) ? BAM_CEQUAL : BAM_CDIFF;
        }
        cigar.push_back(cigarOp(op.length, operation));
    }
    return cigar;
}

FullRead makeFullRead(const string& name, MateNumber mateNumber, const string& bases, bool isReversed, int32_t chromId,
    int64_t pos, int mapq, bool isMapped, vector<uint32_t> cigar)
{
    Read read(ReadId(name, mateNumber), bases.empty() ? "A" : bases, isReversed);
    LinearAlignmentStats stats;
    stats.chromId = chromId;
    stats.pos = static_cast<int32_t>(pos);
    stats.mapq = mapq;
    stats.isPaired = true;
    stats.isMapped = isMapped;
    stats.isMateMapped = true;
    stats.cigar = std::move(cigar);
    return FullRead(std::move(read), std::move(stats));
}

// A random alternative motif of the same length: a one-base variant, a rotation, or new bases
string alternativeMotif(Rng& rng, const string& concreteMotif)
{
    const double kind = rng.unif();
    if (kind < 0.5)
    {
        string variant = concreteMotif;
        variant[rng.integer(0, variant.size() - 1)] = rng.base();
        return variant;
    }
    if (kind < 0.65)
    {
        return rotate(concreteMotif, rng.integer(1, concreteMotif.size()));
    }
    return rng.bases(concreteMotif.size());
}

MotifRecord randomMotifRecord(Rng& rng, size_t caseIndex)
{
    MotifRecord record;
    record.id = "case" + std::to_string(caseIndex);
    const int64_t motifSize = rng.chance(0.75) ? rng.integer(2, 6) : rng.integer(7, 16);
    string motif = rng.bases(motifSize);
    if (rng.chance(0.12))
    {
        const int64_t numCodes = rng.integer(1, std::min<int64_t>(2, motifSize));
        for (int64_t code = 0; code != numCodes; ++code)
        {
            motif[rng.integer(0, motifSize - 1)] = "RYSWKMN"[rng.integer(0, 6)];
        }
    }
    const string concreteMotif = expandAllIupac(rng, motif);

    // Reference repeat sequence with impurities and a partial last unit
    const int64_t referenceUnits = rng.integer(2, 15);
    string referenceRepeat = repeatOf(rng, motif, referenceUnits);
    if (rng.chance(0.3))
    {
        referenceRepeat[rng.integer(0, referenceRepeat.size() - 1)] = rng.base();
    }
    if (rng.chance(0.25))
    {
        referenceRepeat += concreteMotif.substr(0, rng.integer(1, motifSize - 1));
    }
    if (rng.chance(0.1))
    {
        referenceRepeat.insert(rng.integer(1, referenceRepeat.size() - 1), rng.bases(rng.integer(1, 2)));
    }

    // Reference context around the repeat, with repeats of other motifs next to it at times
    const int64_t contextLength = 400;
    string leftContext = rng.bases(contextLength);
    string rightContext = rng.bases(contextLength);
    if (rng.chance(0.2))
    {
        const string flankRepeat = repeatOf(rng, alternativeMotif(rng, concreteMotif), rng.integer(3, 8));
        leftContext.replace(contextLength - flankRepeat.size(), flankRepeat.size(), flankRepeat);
    }
    if (rng.chance(0.2))
    {
        const string flankRepeat = repeatOf(rng, alternativeMotif(rng, concreteMotif), rng.integer(3, 8));
        rightContext.replace(0, flankRepeat.size(), flankRepeat);
    }
    if (rng.chance(0.15))
    {
        // The repeat continues a little into a flank
        const string continuation = repeatOf(rng, concreteMotif, rng.integer(1, 2));
        if (rng.chance(0.5))
        {
            leftContext.replace(contextLength - continuation.size(), continuation.size(), continuation);
        }
        else
        {
            rightContext.replace(0, continuation.size(), continuation);
        }
    }
    if (rng.chance(0.05))
    {
        leftContext[contextLength - rng.integer(1, 30)] = 'N';
    }

    const int64_t locusStart = 10000;
    MotifCompositionLocus& locus = record.locus;
    locus.contigIndex = 0;
    locus.locusStart = locusStart;
    locus.locusEnd = locusStart + referenceRepeat.size();
    locus.catalogMotif = motif;
    locus.referenceRepeatSequence = referenceRepeat;
    const int64_t leftFlankLength = rng.chance(0.05) ? rng.integer(0, 29) : 30;
    const int64_t rightFlankLength = rng.chance(0.05) ? rng.integer(0, 29) : 30;
    locus.leftFlankSequence = leftContext.substr(contextLength - leftFlankLength);
    locus.rightFlankSequence = rightContext.substr(0, rightFlankLength);
    locus.meanFragmentLength = rng.chance(0.2) ? 0 : static_cast<int>(rng.integer(150, 500));
    record.flankLength = rng.chance(0.8) ? 1000 : rng.integer(0, 1000);
    const int64_t readLength = rng.chance(0.8) ? rng.pick(vector<int64_t> { 100, 150 }) : rng.integer(40, 250);

    // KnownMotifs as a catalog could list them
    if (rng.chance(0.3))
    {
        const int64_t numEntries = rng.integer(1, 4);
        for (int64_t entry = 0; entry != numEntries; ++entry)
        {
            const double kind = rng.unif();
            string known;
            if (kind < 0.4)
            {
                known = rotate(alternativeMotif(rng, concreteMotif), rng.integer(0, motifSize));
            }
            else if (kind < 0.55)
            {
                known = rotate(concreteMotif, rng.integer(0, motifSize));
            }
            else if (kind < 0.65)
            {
                known = rng.bases(motifSize + rng.pick(vector<int64_t> { -1, 1 }));
            }
            else if (kind < 0.75)
            {
                known = concreteMotif;
                known[0] = 'N';
            }
            else if (kind < 0.85 && !record.knownMotifsAsWritten.empty())
            {
                known = rotate(record.knownMotifsAsWritten.back(), 1);
            }
            else
            {
                known = alternativeMotif(rng, concreteMotif);
                std::transform(known.begin(), known.end(), known.begin(), [](char base) { return std::tolower(base); });
            }
            record.knownMotifsAsWritten.push_back(known);
        }
    }

    // Alleles: repeat units of the motif, with interruptions, runs of other motifs and partial units
    const int64_t maxUnits = std::max<int64_t>(4, 3 * readLength / motifSize);
    const int64_t numHaplotypes = rng.chance(0.2) ? 1 : 2;
    vector<int64_t> alleleUnits;
    vector<string> alleles;
    for (int64_t haplotype = 0; haplotype != numHaplotypes; ++haplotype)
    {
        const double sizeKind = rng.unif();
        int64_t units = sizeKind < 0.4
            ? referenceUnits
            : (sizeKind < 0.7 ? std::max<int64_t>(0, referenceUnits + rng.integer(-3, 3)) : rng.integer(0, maxUnits));
        alleleUnits.push_back(units);
        const string otherMotif = alternativeMotif(rng, concreteMotif);
        const double interruptionRate = rng.pick(vector<double> { 0.0, 0.0, 0.05, 0.2, 0.5 });
        const bool hasRun = rng.chance(0.25);
        const int64_t runStart = rng.integer(0, std::max<int64_t>(0, units - 1));
        const int64_t runLength = rng.integer(2, 8);
        string allele;
        for (int64_t unit = 0; unit < units; ++unit)
        {
            if (hasRun && unit >= runStart && unit < runStart + runLength)
            {
                allele += otherMotif;
            }
            else if (rng.chance(interruptionRate))
            {
                allele += alternativeMotif(rng, concreteMotif);
            }
            else
            {
                allele += expandAllIupac(rng, motif);
            }
        }
        if (rng.chance(0.3))
        {
            allele += concreteMotif.substr(0, rng.integer(1, motifSize - 1));
        }
        if (rng.chance(0.1) && !allele.empty())
        {
            allele.insert(rng.integer(0, allele.size()), rng.bases(rng.integer(1, motifSize + 1)));
        }
        alleles.push_back(allele);
    }

    // Genotype: usually the haplotypes' sizes, at times another one or none
    if (rng.chance(0.85))
    {
        vector<int64_t> sizes = alleleUnits;
        if (rng.chance(0.2))
        {
            sizes.back() = rng.integer(0, maxUnits);
        }
        std::sort(sizes.begin(), sizes.end());
        record.numAlleles = rng.chance(0.15) ? 1 : 2;
        record.shortAllele = static_cast<int>(sizes.front());
        record.longAllele = static_cast<int>(record.numAlleles == 1 ? sizes.front() : sizes.back());
    }

    // Read pairs
    const int64_t numPairs = rng.chance(0.05) ? 0 : rng.integer(1, 70);
    const double errorRate = rng.pick(vector<double> { 0.0, 0.002, 0.01 });
    const int64_t referenceLength = referenceRepeat.size();
    for (int64_t pairIndex = 0; pairIndex != numPairs; ++pairIndex)
    {
        const size_t alleleIndex = rng.integer(0, alleles.size() - 1);
        const string& allele = alleles[alleleIndex];
        const string haplotype = leftContext + allele + rightContext;
        const int64_t alleleLength = allele.size();
        // How the alignment represents the allele's length difference: at S, at E or inside
        vector<CigarOp> haplotypeOps;
        const int64_t difference = alleleLength - referenceLength;
        const int64_t positionKind = rng.integer(0, 2);
        if (difference == 0)
        {
            haplotypeOps = { { BAM_CMATCH, static_cast<int64_t>(haplotype.size()) } };
        }
        else
        {
            const int64_t shorter = std::min(alleleLength, referenceLength);
            int64_t position = positionKind == 0 ? 0 : (positionKind == 1 ? shorter : rng.integer(0, shorter));
            if (rng.chance(0.5))
            {
                position -= position % motifSize;
            }
            haplotypeOps.push_back({ BAM_CMATCH, contextLength + position });
            haplotypeOps.push_back({ difference > 0 ? BAM_CINS : BAM_CDEL, std::abs(difference) });
            haplotypeOps.push_back({ BAM_CMATCH, shorter - position + contextLength });
        }
        const int64_t referenceStart = locusStart - contextLength;

        const int64_t fragmentLength = rng.integer(readLength + 10, std::max<int64_t>(readLength + 10, 3 * readLength));
        const int64_t fragmentStart = rng.integer(0, static_cast<int64_t>(haplotype.size()) - fragmentLength);
        const string name = "frag" + std::to_string(pairIndex);
        const bool firstMateIsForward = rng.chance(0.85);
        FullReadPair pair;
        for (int mate = 0; mate != 2; ++mate)
        {
            const int64_t readStart = mate == 0 ? fragmentStart : fragmentStart + fragmentLength - readLength;
            const bool isForward = (mate == 0) == firstMateIsForward;
            string bases = mutateBases(rng, haplotype.substr(readStart, readLength), errorRate);
            bases = addQualities(rng, bases, !isForward);
            const MateNumber mateNumber = mate == 0 ? MateNumber::kFirstMate : MateNumber::kSecondMate;
            auto alignment = alignWindow(haplotypeOps, referenceStart, readStart, readStart + readLength);
            const bool isInsideAllele = readStart >= contextLength && readStart + readLength <= contextLength + alleleLength;
            std::optional<FullRead>& read = mate == 0 ? pair.firstMate : pair.secondMate;
            const double placement = rng.unif();
            if (!alignment || (isInsideAllele && alleleLength > referenceLength + readLength / 2 && placement < 0.5))
            {
                // Unmapped, stored as sequenced
                const string stored = isForward ? bases : graphtools::reverseComplement(bases);
                read = makeFullRead(name, mateNumber, stored, rng.chance(0.2), 0,
                    alignment ? alignment->first : referenceStart + readStart, 0, false, {});
            }
            else if (isInsideAllele && placement < 0.7)
            {
                // Placed elsewhere: another contig, or far away on this one
                const int32_t contig = rng.chance(0.5) ? 1 : 0;
                const int64_t pos = contig == 1 ? rng.integer(1000, 100000) : rng.pick(vector<int64_t> { 1000, 50000, locusStart + 1500 });
                read = makeFullRead(name, mateNumber, bases, !isForward, contig, pos,
                    static_cast<int>(rng.pick(vector<int64_t> { 0, 3, 10, 60 })), true,
                    { cigarOp(readLength, BAM_CMATCH) });
            }
            else
            {
                vector<CigarOp> ops = alignment->second;
                int64_t pos = alignment->first;
                if (rng.chance(0.25))
                {
                    pos = softClip(ops, pos, rng.integer(1, readLength / 2), rng.chance(0.5));
                }
                int mapq = rng.chance(0.07) ? static_cast<int>(rng.integer(0, 3)) : 60;
                read = makeFullRead(name, mateNumber, bases, !isForward, 0, pos, mapq, true, encodeCigar(rng, ops));
                read->s.isSecondaryAlignment = rng.chance(0.02);
                read->s.isSupplementaryAlignment = rng.chance(0.02);
            }
            if (rng.chance(0.03))
            {
                read->s.isMapped = !read->s.isMapped;
            }
        }
        if (rng.chance(0.05))
        {
            (rng.chance(0.5) ? pair.firstMate : pair.secondMate) = std::nullopt;
        }
        record.readPairs.push_back(pair);
    }
    return record;
}

int randomMotifMode(uint64_t seed, size_t numCases)
{
    Rng rng(seed);
    for (size_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        writeMotifRecord(std::cout, randomMotifRecord(rng, caseIndex));
    }
    return 0;
}

// The graph CIGAR and path start of the window [start, end) of a haplotype made of the left flank, `units` copies of a
// 5-base unit and the right flank, aligned to the graph left flank (node 0), (AARRG)* (node 1) and right flank (node 2)
std::pair<int, string> graphAlignmentOfWindow(int64_t leftLength, int64_t units, int64_t start, int64_t end)
{
    struct Segment
    {
        int node;
        int64_t start;
        int64_t length;
    };
    vector<Segment> segments { { 0, 0, leftLength } };
    for (int64_t unit = 0; unit != units; ++unit)
    {
        segments.push_back({ 1, leftLength + 5 * unit, 5 });
    }
    segments.push_back({ 2, leftLength + 5 * units, 1 << 20 });
    std::ostringstream cigar;
    int pathStart = -1;
    for (const Segment& segment : segments)
    {
        const int64_t overlapStart = std::max(start, segment.start);
        const int64_t overlapEnd = std::min(end, segment.start + segment.length);
        if (overlapStart >= overlapEnd)
        {
            continue;
        }
        if (pathStart < 0)
        {
            pathStart = static_cast<int>(overlapStart - segment.start);
        }
        cigar << segment.node << "[" << overlapEnd - overlapStart << "M]";
    }
    return { pathStart, cigar.str() };
}

Rfc1Record randomRfc1Record(Rng& rng, size_t caseIndex)
{
    Rfc1Record record;
    record.id = "rfc1_" + std::to_string(caseIndex);
    const int64_t leftLength = rng.integer(20, 160);
    const int64_t rightLength = rng.integer(20, 160);
    record.leftFlank = rng.bases(leftLength);
    record.rightFlank = rng.bases(rightLength);
    record.meanReadLength = rng.chance(0.05) ? static_cast<int>(rng.integer(0, 30))
                                             : static_cast<int>(rng.pick(vector<int64_t> { 100, 150, 151, 250 }));
    record.depth = rng.chance(0.1) ? 0.0 : rng.unif() * rng.pick(vector<double> { 5.0, 40.0, 120.0 });

    const vector<string> motifs { "AAAAG", "AAAGG", "AAGGG", "ACAGG", "AAGAG", "AGAGG", "AAAGG" };
    const auto alleleSize = [&]() {
        return rng.chance(0.45) ? rng.integer(5, 15) : rng.integer(16, 400);
    };
    vector<int64_t> sizes { alleleSize(), alleleSize() };
    std::sort(sizes.begin(), sizes.end());
    record.numAlleles = rng.chance(0.1) ? 1 : 2;
    record.shortAllele = static_cast<int>(sizes[0]);
    record.longAllele = static_cast<int>(record.numAlleles == 1 ? sizes[0] : sizes[1]);

    // Each allele's reads: units drawn from a mix of motifs
    vector<string> haplotypes;
    vector<int64_t> haplotypeUnits;
    for (int allele = 0; allele != record.numAlleles; ++allele)
    {
        const int64_t units = allele == 0 ? record.shortAllele : record.longAllele;
        const string mainMotif = rng.pick(motifs);
        const string otherMotif = rng.pick(motifs);
        const double otherFraction = rng.pick(vector<double> { 0.0, 0.0, 0.1, 0.3, 0.5 });
        string sequence = record.leftFlank;
        for (int64_t unit = 0; unit != units; ++unit)
        {
            string unitBases = rng.chance(otherFraction) ? otherMotif : mainMotif;
            if (rng.chance(0.01))
            {
                unitBases[rng.integer(0, 4)] = rng.base();
            }
            sequence += unitBases;
        }
        sequence += record.rightFlank;
        haplotypes.push_back(sequence);
        haplotypeUnits.push_back(units);
    }

    const int64_t numFragments = rng.chance(0.05) ? 0 : rng.integer(1, 70);
    for (int64_t fragmentIndex = 0; fragmentIndex != numFragments; ++fragmentIndex)
    {
        Rfc1Fragment fragment;
        char name[32];
        std::snprintf(name, sizeof name, "frag%03lld", static_cast<long long>(fragmentIndex));
        fragment.fragmentId = name;
        if (rng.chance(0.05) && fragmentIndex > 0)
        {
            fragment.fragmentId = "frag000"; // a repeated id keeps the first fragment
        }
        const size_t allele = rng.integer(0, haplotypes.size() - 1);
        const string& haplotype = haplotypes[allele];
        const int64_t readLength = rng.chance(0.05) ? rng.integer(6, 15) : rng.integer(60, 150);
        for (int mate = 0; mate != 2; ++mate)
        {
            const int64_t length = std::min<int64_t>(readLength, haplotype.size());
            const int64_t start = rng.integer(0, haplotype.size() - length);
            const auto alignment = graphAlignmentOfWindow(leftLength, haplotypeUnits[allele], start, start + length);
            const bool isForward = rng.chance(0.5);
            string bases = addQualities(rng, haplotype.substr(start, length), !isForward);
            if (mate == 0)
            {
                fragment.readBases = bases;
                fragment.readStart = alignment.first;
                fragment.readCigar = alignment.second;
                fragment.readIsForward = isForward;
            }
            else
            {
                fragment.mateBases = bases;
                fragment.mateStart = alignment.first;
                fragment.mateCigar = alignment.second;
                fragment.mateIsForward = isForward;
            }
        }
        record.fragments.push_back(fragment);
    }
    return record;
}

int randomRfc1Mode(uint64_t seed, size_t numCases)
{
    Rng rng(seed);
    for (size_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        writeRfc1Record(std::cout, randomRfc1Record(rng, caseIndex));
    }
    return 0;
}

// (mean, count) pairs across the branches of gamma_p: finite sums, series, continued fractions, Temme's expansion,
// large x, tiny x, and the values motif composition passes (multiples of 0.001 / 3)
int randomPoissonMode(uint64_t seed, size_t numCases)
{
    Rng rng(seed);
    for (size_t caseIndex = 0; caseIndex != numCases; ++caseIndex)
    {
        double mean;
        int64_t count;
        const double kind = rng.unif();
        if (kind < 0.3)
        {
            mean = 0.001 / 3 * static_cast<double>(rng.integer(0, 200000));
            count = rng.integer(-1, 500);
        }
        else if (kind < 0.5)
        {
            count = rng.integer(1, 400);
            mean = static_cast<double>(count) * (0.5 + rng.unif());
        }
        else if (kind < 0.6)
        {
            count = rng.integer(1, 3000);
            mean = rng.unif() * 3000;
        }
        else if (kind < 0.7)
        {
            count = rng.integer(1, 2000);
            mean = 1000 + rng.unif() * 5000;
        }
        else if (kind < 0.8)
        {
            count = rng.integer(1, 300);
            mean = std::ldexp(rng.unif(), -static_cast<int>(rng.integer(20, 60)));
        }
        else if (kind < 0.9)
        {
            count = rng.integer(1, 40);
            mean = rng.unif() * 2;
        }
        else
        {
            count = rng.integer(0, 60);
            mean = rng.unif() * 80 - 5;
        }
        std::cout << "Q\t" << hexBits(mean) << "\t" << count << "\n";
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
        if (argc == 4 && (mode == "random-motif" || mode == "random-rfc1" || mode == "random-poisson"))
        {
            const uint64_t seed = std::stoull(argv[2]);
            const size_t numCases = std::stoul(argv[3]);
            return mode == "random-motif" ? randomMotifMode(seed, numCases)
                                          : (mode == "random-rfc1" ? randomRfc1Mode(seed, numCases)
                                                                   : randomPoissonMode(seed, numCases));
        }
        std::cerr << "usage: harness dump|random-motif|random-rfc1|random-poisson|analyze ...\n";
        return 2;
    }
    catch (const std::exception& e)
    {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
}
