// Differential harness for the genotyping port: generates pseudo-random inputs from a seed (splitmix64, mirrored
// draw for draw by crates/ehunter/examples/genotyping_parity.rs) and prints the oracle's outputs, one line per case.
// Built and run by run_genotyping_parity.sh.
// Usage: harness <component> <seed> <num_cases> [first_case] [verbose]
//   components: str, svg, allele, lgamma, pdf, stats
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <boost/math/distributions/poisson.hpp>
#include <boost/math/special_functions/gamma.hpp>

#include "graphalign/GraphAlignment.hh"
#include "graphalign/GraphAlignmentOperations.hh"
#include "graphcore/Graph.hh"
#include "graphcore/GraphBuilders.hh"

#include "core/CountTable.hh"
#include "core/LocusStats.hh"
#include "genotyping/AlignMatrix.hh"
#include "genotyping/AlignMatrixFiltering.hh"
#include "genotyping/AlleleChecker.hh"
#include "genotyping/FragLogliks.hh"
#include "genotyping/RepeatGenotype.hh"
#include "genotyping/SmallVariantGenotyper.hh"
#include "genotyping/StrGenotyper.hh"

#include "parity_common.hh"

using namespace ehunter;
using graphtools::Graph;
using graphtools::GraphAlignment;
using std::string;
using std::vector;

static int firstCase = 0;

struct Locus
{
    int leftLen, motifLen, rightLen;
    Graph graph;
    Locus(int l, int m, int r)
        : leftLen(l)
        , motifLen(m)
        , rightLen(r)
        , graph(graphtools::makeStrGraph(string(l, 'A'), string("ACGTAC").substr(0, m), string(r, 'G')))
    {
    }
};

struct Ops
{
    vector<std::pair<char, int>> ops;
    void emit(char c, int n)
    {
        if (!ops.empty() && ops.back().first == c)
            ops.back().second += n;
        else
            ops.emplace_back(c, n);
    }
    string str() const
    {
        string s;
        for (auto& op : ops)
            s += std::to_string(op.second) + op.first;
        return s;
    }
};

// A read of readLen bases starting at haplotype position start (left flank + allele motifs + right flank); bases
// outside the haplotype are soft-clipped. Returns the graph alignment.
static GraphAlignment genAlignment(
    Rng& rng, const Locus& locus, int allele, int readLen, int start, double pMm, double pIns, double pDel)
{
    const int L = locus.leftLen, m = locus.motifLen, R = locus.rightLen;
    const int H = L + allele * m + R;
    const int s = start, e = start + readLen;
    const int cs = std::max(s, 0), ce = std::min(e, H);
    const int leadClip = cs - s, trailClip = e - ce;
    struct Seg
    {
        int node, offset, n;
    };
    vector<Seg> segs;
    for (int p = cs; p < ce;)
    {
        int node, nodeStart, nodeEnd;
        if (p < L)
        {
            node = 0;
            nodeStart = 0;
            nodeEnd = L;
        }
        else if (p < L + allele * m)
        {
            const int k = (p - L) / m;
            node = 1;
            nodeStart = L + k * m;
            nodeEnd = L + (k + 1) * m;
        }
        else
        {
            node = 2;
            nodeStart = L + allele * m;
            nodeEnd = H;
        }
        const int segEnd = std::min(nodeEnd, ce);
        segs.push_back({ node, p - nodeStart, segEnd - p });
        p = segEnd;
    }
    string cigar;
    for (size_t j = 0; j != segs.size(); ++j)
    {
        const int n = segs[j].n;
        vector<char> bases(n);
        for (int i = 0; i != n; ++i)
            bases[i] = rng.unif() < pMm ? 'X' : 'M';
        if (n >= 2 && rng.unif() < pDel)
            bases[rng.integer(0, n - 1)] = 'D';
        int insPos = -1, insLen = 0;
        if (rng.unif() < pIns)
        {
            insPos = static_cast<int>(rng.integer(0, n));
            insLen = static_cast<int>(rng.integer(1, 3));
        }
        Ops ops;
        if (j == 0 && leadClip > 0)
            ops.emit('S', leadClip);
        for (int i = 0; i != n; ++i)
        {
            if (i == insPos)
                ops.emit('I', insLen);
            ops.emit(bases[i], 1);
        }
        if (insPos == n)
            ops.emit('I', insLen);
        if (j + 1 == segs.size() && trailClip > 0)
            ops.emit('S', trailClip);
        cigar += std::to_string(segs[j].node) + "[" + ops.str() + "]";
    }
    return graphtools::decodeGraphAlignment(segs.front().offset, cigar, &locus.graph);
}

static void feedHash(uint64_t& h, int64_t v)
{
    h ^= static_cast<uint64_t>(static_cast<uint32_t>(v));
    h *= 0x100000001b3ULL;
}

static uint64_t hashMatrix(const strgt::AlignMatrix& matrix)
{
    uint64_t h = 0xcbf29ce484222325ULL;
    for (int r = 0; r != matrix.numReads(); ++r)
    {
        const StrAlign best = matrix.getBestAlign(r);
        feedHash(h, static_cast<int>(best.type()));
        feedHash(h, best.numMotifs());
        feedHash(h, best.score());
        feedHash(h, best.numIndels());
        for (const StrAlign& a : matrix.matrix()[r])
        {
            feedHash(h, static_cast<int>(a.type()));
            feedHash(h, a.numMotifs());
            feedHash(h, a.score());
            feedHash(h, a.numIndels());
        }
        feedHash(h, -1);
    }
    return h;
}

static string countTableString(const CountTable& t)
{
    std::ostringstream out;
    out << t;
    return out.str();
}

static string genotypeString(const RepeatGenotype& gt)
{
    std::ostringstream out;
    out << gt.numAlleles() << ":" << gt.shortAlleleSizeInUnits() << "," << gt.longAlleleSizeInUnits() << ":" << gt;
    return out.str();
}

static string setString(const std::set<int>& s)
{
    string out = "{";
    for (int v : s)
        out += std::to_string(v) + ",";
    return out + "}";
}

static void runStr(uint64_t seed, int numCases, bool verbose)
{
    const double pChoices[3] = { 0.0, 0.005, 0.02 };
    const double pIndelChoices[3] = { 0.0, 0.02, 0.1 };
    for (int caseIndex = firstCase; caseIndex < numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        const bool isLong = rng.integer(0, 99) == 0;
        const int m = static_cast<int>(rng.integer(1, 6));
        const int readLen = static_cast<int>(isLong ? rng.integer(5000, 8000) : rng.integer(100, 250));
        const int L = static_cast<int>(isLong ? rng.integer(5000, 9000) : rng.integer(50, 400));
        const int R = static_cast<int>(isLong ? rng.integer(5000, 9000) : rng.integer(50, 400));
        const int scale = static_cast<int>(rng.integer(0, 2));
        const int maxAllele = isLong ? (rng.integer(0, 1) == 0 ? 100 : 3000)
                                     : (scale == 0 ? 20 : scale == 1 ? readLen / m : 3 * readLen / m);
        int a1 = static_cast<int>(rng.integer(0, maxAllele));
        int a2 = static_cast<int>(rng.integer(0, maxAllele));
        if (a1 > a2)
            std::swap(a1, a2);
        const double pMm = pChoices[rng.integer(0, 2)];
        // Long reads get many indels, so that some exceed the 255 indels a StrAlign can hold
        double pIns = pIndelChoices[rng.integer(0, 2)];
        pIns = isLong ? 0.5 : pIns;
        double pDel = pIndelChoices[rng.integer(0, 2)];
        pDel = isLong ? 0.5 : pDel;
        const int numFrags = static_cast<int>(isLong ? rng.integer(1, 3) : rng.integer(0, 100));
        const int fragLenParam = rng.integer(0, 1) == 0 ? 0 : static_cast<int>(rng.integer(readLen, 3 * readLen));
        const int numIrrPairs = rng.integer(0, 3) == 0 ? static_cast<int>(rng.integer(1, 30)) : 0;
        const bool opt = rng.integer(0, 1) == 1;

        Locus locus(L, m, R);
        strgt::AlignMatrix matrix(1);
        string error;
        for (int f = 0; f != numFrags && error.empty(); ++f)
        {
            const int allele = rng.integer(0, 1) == 1 ? a2 : a1;
            const int H = L + allele * m + R;
            const int kind = static_cast<int>(rng.integer(0, 9));
            const int s = static_cast<int>(rng.integer(-readLen / 4, H - 1));
            GraphAlignment read = genAlignment(rng, locus, allele, readLen, s, pMm, pIns, pDel);
            GraphAlignment mate = read;
            if (kind == 1)
            {
                const int ms = static_cast<int>(rng.integer(-(readLen / 2), std::max(-(readLen / 2), L - readLen)));
                mate = genAlignment(rng, locus, allele, readLen, ms, pMm, pIns, pDel);
            }
            else if (kind >= 2)
            {
                const int fragActual = static_cast<int>(rng.integer(readLen, 2 * readLen + 100));
                const int ms = std::min(s + fragActual - readLen, H - 1);
                mate = genAlignment(rng, locus, allele, readLen, ms, pMm, pIns, pDel);
            }
            const bool swap = rng.integer(0, 1) == 1;
            try
            {
                if (swap)
                    matrix.add(mate, read);
                else
                    matrix.add(read, mate);
            }
            catch (const std::exception& e)
            {
                error = e.what();
            }
        }
        if (!error.empty())
        {
            std::printf("%d error %s\n", caseIndex, error.c_str());
            continue;
        }
        if (verbose)
        {
            for (int r = 0; r != matrix.numReads(); ++r)
            {
                std::ostringstream out;
                const StrAlign b = matrix.getBestAlign(r);
                out << "  read " << r << " best " << static_cast<int>(b.type()) << "," << b.numMotifs() << ","
                    << b.score() << "," << b.numIndels() << " row";
                for (const StrAlign& a : matrix.matrix()[r])
                    out << " " << static_cast<int>(a.type()) << "," << a.numMotifs() << "," << a.score() << ","
                        << a.numIndels();
                std::printf("%s\n", out.str().c_str());
            }
        }

        const int maxMotifsInRead = std::ceil(readLen / static_cast<double>(m));
        bool irrAdded = false;
        if (numIrrPairs)
            irrAdded = strgt::addIrrPairsIfPossibleExpansion(maxMotifsInRead, matrix, numIrrPairs);
        const string spanning = countTableString(strgt::countAligns(StrAlign::Type::kSpanning, matrix));
        const string flanking = countTableString(strgt::countAligns(StrAlign::Type::kFlanking, matrix));
        const string inrepeat = countTableString(strgt::countAligns(StrAlign::Type::kInRepeat, matrix));
        const uint64_t h = hashMatrix(matrix);

        strgt::AlignMatrix copy2 = matrix;
        const RepeatGenotype gt2 = strgt::genotype(AlleleCount::kTwo, m, readLen, fragLenParam, copy2, opt);
        const std::set<int> candidates = strgt::getAlleleCandidates(readLen, m, copy2);
        string fl;
        {
            strgt::FragLogliks logliks(m, readLen, fragLenParam, &copy2);
            const int nf = logliks.numFrags();
            for (int i = 0; i != std::min(4, nf); ++i)
            {
                const int fi = static_cast<int>(rng.integer(0, nf - 1));
                const int allele = static_cast<int>(rng.integer(0, 3 * maxAllele + 5));
                fl += hexBits(logliks.getLoglik(fi, allele)) + ",";
            }
        }
        strgt::AlignMatrix copy1 = matrix;
        const RepeatGenotype gt1 = strgt::genotype(AlleleCount::kOne, m, readLen, fragLenParam, copy1, opt);

        std::printf(
            "%d n=%d hash=%016llx irr=%d span=%s flank=%s inrep=%s filtered=%d cand=%s gt2=%s gt1=%s fl=%s\n",
            caseIndex, matrix.numReads(), static_cast<unsigned long long>(h), irrAdded ? 1 : 0, spanning.c_str(),
            flanking.c_str(), inrepeat.c_str(), copy2.numReads(), setString(candidates).c_str(),
            genotypeString(gt2).c_str(), genotypeString(gt1).c_str(), fl.c_str());
    }
}

static double randomDepth(Rng& rng)
{
    if (rng.integer(0, 49) == 0)
        return 0.0;
    switch (rng.integer(0, 3))
    {
    case 0:
        return rng.unif() * 5;
    case 1:
        return rng.unif() * 50;
    case 2:
        return rng.unif() * 500 + 500;
    default:
        return rng.unif() * 10000;
    }
}

static int randomCount(Rng& rng)
{
    if (rng.integer(0, 99) == 0)
        return -1;
    const int64_t maxCount[3] = { 10, 200, 50000 };
    return static_cast<int>(rng.integer(0, maxCount[rng.integer(0, 2)]));
}

static string pdfString(double mean, int k)
{
    return hexBits(boost::math::pdf(boost::math::poisson_distribution<>(mean), k));
}

static void runSvg(uint64_t seed, int numCases)
{
    for (int caseIndex = firstCase; caseIndex < numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        const double depth = randomDepth(rng);
        const AlleleCount alleleCount = rng.integer(1, 2) == 1 ? AlleleCount::kOne : AlleleCount::kTwo;
        const int refCount = randomCount(rng);
        const int altCount = randomCount(rng);
        string result;
        try
        {
            SmallVariantGenotyper genotyper(depth, alleleCount);
            const auto gt = genotyper.genotype(refCount, altCount);
            if (gt)
            {
                std::ostringstream out;
                out << *gt;
                result = out.str();
            }
            else
                result = "none";
        }
        catch (const std::exception& e)
        {
            result = string("error ") + e.what();
        }
        string pdfs;
        if (refCount >= 0 && altCount >= 0)
        {
            pdfs = pdfString(0.05, refCount) + "," + pdfString(0.05, altCount);
            if (depth > 0)
            {
                for (int copies = 1; copies <= 2; ++copies)
                    pdfs += "," + pdfString(copies * depth, refCount) + "," + pdfString(copies * depth, altCount);
            }
        }
        std::printf(
            "%d depth=%s ac=%d ref=%d alt=%d gt=%s pdf=%s\n", caseIndex, hexBits(depth).c_str(),
            static_cast<int>(alleleCount), refCount, altCount, result.c_str(), pdfs.c_str());
    }
}

static void runAllele(uint64_t seed, int numCases)
{
    for (int caseIndex = firstCase; caseIndex < numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        const int64_t errorChoice = rng.integer(0, 2);
        const double errorRate = errorChoice == 0 ? 0.02 : errorChoice == 1 ? rng.unif() * 0.2 + 0.001 : rng.unif();
        const int64_t thresholdChoice = rng.integer(0, 9);
        const double threshold = thresholdChoice == 0 ? -1.0 : thresholdChoice <= 5 ? 10000.0 : rng.unif() * 1e6;
        const double depth = randomDepth(rng);
        const int target = randomCount(rng);
        const int other = randomCount(rng);
        string result;
        try
        {
            AlleleChecker checker(errorRate, threshold);
            const AlleleCheckSummary summary = checker.check(depth, target, other);
            std::ostringstream out;
            out << summary.status << " " << hexBits(summary.logLikelihoodRatio);
            result = out.str();
        }
        catch (const std::exception& e)
        {
            result = string("error ") + e.what();
        }
        std::printf(
            "%d er=%s thr=%s depth=%s t=%d o=%d %s\n", caseIndex, hexBits(errorRate).c_str(),
            hexBits(threshold).c_str(), hexBits(depth).c_str(), target, other, result.c_str());
    }
}

static void runLgamma(uint64_t seed, int numCases)
{
    for (int caseIndex = firstCase; caseIndex < numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        double z;
        if (rng.integer(0, 1) == 0)
            z = static_cast<double>(rng.integer(1, 2000000));
        else
        {
            const double u = rng.unif();
            z = u * powerOfTen(rng.integer(-12, 7)) + 1e-300;
        }
        std::printf("%d %s %s\n", caseIndex, hexBits(z).c_str(), hexBits(boost::math::lgamma(z)).c_str());
    }
}

static void runPdf(uint64_t seed, int numCases)
{
    const int64_t maxK[3] = { 10, 1000, 100000 };
    for (int caseIndex = firstCase; caseIndex < numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        const double u = rng.unif();
        const double mean = u * powerOfTen(rng.integer(-3, 4)) + 1e-9;
        const int k = static_cast<int>(rng.integer(0, maxK[rng.integer(0, 2)]));
        std::printf("%d %s %d %s\n", caseIndex, hexBits(mean).c_str(), k, pdfString(mean, k).c_str());
    }
}

static void runStats(uint64_t seed, int numCases)
{
    for (int caseIndex = firstCase; caseIndex < numCases; ++caseIndex)
    {
        Rng rng(caseSeed(seed, caseIndex));
        const int m = static_cast<int>(rng.integer(1, 6));
        const int L = static_cast<int>(rng.integer(5, 400));
        const int R = static_cast<int>(rng.integer(5, 400));
        const int readLen = static_cast<int>(rng.integer(30, 250));
        const int allele = static_cast<int>(rng.integer(0, 50));
        const int numFrags = static_cast<int>(rng.integer(0, 60));
        const int64_t chrom = rng.integer(0, 3);
        const ChromType chromType = chrom == 0 ? ChromType::kX
            : chrom == 1                       ? ChromType::kY
            : chrom == 2                       ? ChromType::kAutosome
                                               : ChromType::kPseudoautosomalRegion;
        const Sex sex = rng.integer(0, 1) == 0 ? Sex::kMale : Sex::kFemale;
        Locus locus(L, m, R);
        LocusStatsCalculator calculator(chromType, locus.graph);
        const int H = L + allele * m + R;
        for (int f = 0; f != numFrags; ++f)
        {
            const int kind = static_cast<int>(rng.integer(0, 2));
            const int s = static_cast<int>(rng.integer(-readLen / 4, H - 1));
            GraphAlignment read = genAlignment(rng, locus, allele, readLen, s, 0.01, 0.05, 0.05);
            if (kind == 0)
            {
                const int fragActual = static_cast<int>(rng.integer(readLen, 2 * readLen + 100));
                const int ms = std::min(s + fragActual - readLen, H - 1);
                GraphAlignment mate = genAlignment(rng, locus, allele, readLen, ms, 0.01, 0.05, 0.05);
                calculator.inspect(read, mate);
            }
            else if (kind == 1)
                calculator.inspectRead(read);
            else
                calculator.recordReadLen(read);
        }
        const LocusStats stats = calculator.estimate(sex);
        std::printf(
            "%d ac=%d rl=%d fl=%d depth=%s\n", caseIndex, static_cast<int>(stats.alleleCount()),
            stats.meanReadLength(), stats.meanFragLength(), hexBits(stats.depth()).c_str());
    }
}

int main(int argc, char** argv)
{
    if (argc < 4)
    {
        std::fprintf(stderr, "Usage: %s <str|svg|allele|lgamma|pdf|stats> <seed> <num_cases> [first_case] [verbose]\n", argv[0]);
        return 2;
    }
    const string component = argv[1];
    const uint64_t seed = std::strtoull(argv[2], nullptr, 10);
    const int numCases = std::atoi(argv[3]);
    firstCase = argc > 4 ? std::atoi(argv[4]) : 0;
    const bool verbose = argc > 5;
    if (component == "str")
        runStr(seed, numCases, verbose);
    else if (component == "svg")
        runSvg(seed, numCases);
    else if (component == "allele")
        runAllele(seed, numCases);
    else if (component == "lgamma")
        runLgamma(seed, numCases);
    else if (component == "pdf")
        runPdf(seed, numCases);
    else if (component == "stats")
        runStats(seed, numCases);
    else
    {
        std::fprintf(stderr, "Unknown component %s\n", component.c_str());
        return 2;
    }
}
