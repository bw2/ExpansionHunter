// Differential driver for the graph-tools GappedGraphAligner (DAG aligner): generates STR-like graphs and reads from a
// splitmix64 stream and prints every alignment. Mirrors crates/graphtools/tests/support/aligner_diff.rs (run by the
// example crates/graphtools/examples/gapped_aligner_diff.rs) exactly; run_gapped_aligner_parity.sh builds and compares
// the two.
// Usage: gapped_aligner_diff_driver <seed> <num_graphs> <reads_per_graph>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "graphalign/GappedAligner.hh"
#include "graphcore/Graph.hh"

#include "parity_common.hh"

using namespace graphtools;

static const char* kBases = "ACGT";
static const char* kIupac = "NRYKMSWBDHV";

static char randBase(Rng& rng) { return kBases[rng.next() % 4]; }

static std::string makeSeq(Rng& rng, int64_t len, uint64_t iupacPermille)
{
    std::string seq;
    int iupacCount = 0;
    for (int64_t i = 0; i < len; ++i)
    {
        // At most 3 degenerate symbols: Graph::setNodeSeq materializes every expansion of the node
        if (iupacPermille > 0 && rng.next() % 1000 < iupacPermille && iupacCount < 3)
        {
            ++iupacCount;
            seq.push_back(kIupac[rng.next() % 11]);
        }
        else
        {
            seq.push_back(randBase(rng));
        }
    }
    return seq;
}

static std::string expansion(char c)
{
    switch (c)
    {
    case 'A': return "A";
    case 'C': return "C";
    case 'G': return "G";
    case 'T': return "T";
    case 'R': return "AG";
    case 'Y': return "CT";
    case 'K': return "GT";
    case 'M': return "AC";
    case 'S': return "CG";
    case 'W': return "AT";
    case 'B': return "CGT";
    case 'D': return "AGT";
    case 'H': return "ACT";
    case 'V': return "ACG";
    default: return "ACGT";
    }
}

static char toLower(char c) { return (c >= 'A' && c <= 'Z') ? static_cast<char>(c - 'A' + 'a') : c; }
static char toUpper(char c) { return (c >= 'a' && c <= 'z') ? static_cast<char>(c - 'a' + 'A') : c; }

static void lowercaseRun(Rng& rng, std::string& seq, int64_t minRun, int64_t maxRun)
{
    if (seq.empty())
    {
        return;
    }
    const int64_t start = static_cast<int64_t>(rng.next() % seq.size());
    const int64_t runLen = rng.integer(minRun, maxRun);
    for (int64_t i = start; i < static_cast<int64_t>(seq.size()) && i < start + runLen; ++i)
    {
        seq[i] = toLower(seq[i]);
    }
}

struct TestGraph
{
    int shape;
    std::vector<std::string> nodes;
    std::vector<std::pair<int, int>> edges;
};

static int64_t flankLen(Rng& rng)
{
    if (rng.percent(10))
    {
        return rng.integer(900, 1100);
    }
    return rng.integer(20, 400);
}

static std::string motif(Rng& rng, uint64_t iupac)
{
    const int64_t len = rng.integer(1, 6);
    std::string seq = makeSeq(rng, len, 0);
    // A degenerate base only in motifs of 3+ bases (like GCN): every kmer path is indexed under all its expansions
    if (iupac > 0 && rng.percent(10) && len >= 3)
    {
        const uint64_t pos = rng.next() % static_cast<uint64_t>(len);
        seq[pos] = kIupac[rng.next() % 11];
    }
    return seq;
}

static TestGraph genGraph(Rng& rng)
{
    TestGraph g;
    g.shape = static_cast<int>(rng.next() % 5);
    const uint64_t iupac = rng.percent(25) ? 5 : 0;
    const bool lowercase = rng.percent(15);
    if (g.shape == 0 || g.shape == 4)
    {
        std::string lf = makeSeq(rng, flankLen(rng), iupac);
        std::string r1 = motif(rng, iupac);
        std::string rf = makeSeq(rng, flankLen(rng), iupac);
        g.nodes = { lf, r1, rf };
        if (g.shape == 0)
        {
            g.edges = { { 0, 1 }, { 0, 2 }, { 1, 1 }, { 1, 2 } };
        }
        else
        {
            g.edges = { { 0, 1 }, { 1, 1 }, { 1, 2 } };
        }
    }
    else if (g.shape == 1)
    {
        std::string lf = makeSeq(rng, flankLen(rng), iupac);
        std::string r1 = motif(rng, iupac);
        std::string interruption = makeSeq(rng, rng.integer(1, 6), 0);
        std::string r2 = motif(rng, iupac);
        std::string rf = makeSeq(rng, flankLen(rng), iupac);
        g.nodes = { lf, r1, interruption, r2, rf };
        g.edges = { { 0, 1 }, { 0, 2 }, { 1, 1 }, { 1, 2 }, { 2, 3 }, { 2, 4 }, { 3, 3 }, { 3, 4 } };
    }
    else if (g.shape == 2)
    {
        std::string lf = makeSeq(rng, flankLen(rng), iupac);
        std::string r1 = motif(rng, iupac);
        std::string r2 = motif(rng, iupac);
        std::string rf = makeSeq(rng, flankLen(rng), iupac);
        g.nodes = { lf, r1, r2, rf };
        g.edges = { { 0, 1 }, { 0, 2 }, { 0, 3 }, { 1, 1 }, { 1, 2 }, { 1, 3 }, { 2, 2 }, { 2, 3 } };
    }
    else
    {
        std::string lf1 = makeSeq(rng, rng.integer(20, 200), iupac);
        std::string a = makeSeq(rng, rng.integer(1, 3), 0);
        std::string b = makeSeq(rng, rng.integer(1, 3), 0);
        std::string lf2 = makeSeq(rng, rng.integer(5, 50), iupac);
        std::string r1 = motif(rng, iupac);
        std::string rf = makeSeq(rng, flankLen(rng), iupac);
        g.nodes = { lf1, a, b, lf2, r1, rf };
        g.edges = { { 0, 1 }, { 0, 2 }, { 1, 3 }, { 2, 3 }, { 3, 4 }, { 3, 5 }, { 4, 4 }, { 4, 5 } };
    }
    if (lowercase)
    {
        const uint64_t node = rng.next() % g.nodes.size();
        lowercaseRun(rng, g.nodes[node], 5, 60);
    }
    return g;
}

static int64_t repeatUnits(Rng& rng, const std::string& motifSeq, int64_t minUnits)
{
    return rng.integer(minUnits, 300 / static_cast<int64_t>(motifSeq.size()));
}

static std::string genRead(Rng& rng, const TestGraph& g)
{
    std::vector<int> path;
    const auto addRepeat = [&](int node, int64_t minUnits) {
        const int64_t units = repeatUnits(rng, g.nodes[node], minUnits);
        for (int64_t i = 0; i < units; ++i)
        {
            path.push_back(node);
        }
    };
    path.push_back(0);
    if (g.shape == 0 || g.shape == 4)
    {
        addRepeat(1, g.shape == 4 ? 1 : 0);
        path.push_back(2);
    }
    else if (g.shape == 1)
    {
        addRepeat(1, 0);
        path.push_back(2);
        addRepeat(3, 0);
        path.push_back(4);
    }
    else if (g.shape == 2)
    {
        addRepeat(1, 0);
        addRepeat(2, 0);
        path.push_back(3);
    }
    else
    {
        path.push_back(rng.percent(50) ? 1 : 2);
        path.push_back(3);
        addRepeat(4, 0);
        path.push_back(5);
    }

    std::string hap;
    for (int node : path)
    {
        for (char c : g.nodes[node])
        {
            const std::string bases = expansion(toUpper(c));
            hap.push_back(bases[rng.next() % bases.size()]);
        }
    }

    const int64_t len = rng.integer(100, 250);
    std::string read;
    if (rng.percent(3))
    {
        read = makeSeq(rng, len, 0);
    }
    else
    {
        const int64_t hapLen = static_cast<int64_t>(hap.size());
        int64_t hi = hapLen - len + 30;
        if (hi < -30)
        {
            hi = -30;
        }
        int64_t pos = rng.integer(-30, hi);
        while (static_cast<int64_t>(read.size()) < len)
        {
            if (pos < 0 || pos >= hapLen)
            {
                read.push_back(randBase(rng));
                ++pos;
                continue;
            }
            const uint64_t event = rng.next() % 1000;
            if (event < 15)
            {
                read.push_back(randBase(rng));
                ++pos;
            }
            else if (event < 20)
            {
                const int64_t insLen = rng.integer(1, 4);
                for (int64_t i = 0; i < insLen; ++i)
                {
                    read.push_back(randBase(rng));
                }
            }
            else if (event < 25)
            {
                pos += rng.integer(1, 4);
            }
            else
            {
                read.push_back(hap[pos]);
                ++pos;
            }
        }
        read.resize(len);
        if (rng.percent(10))
        {
            const int64_t clipLen = rng.integer(5, 40);
            const bool atStart = rng.percent(50);
            for (int64_t i = 0; i < clipLen; ++i)
            {
                const int64_t index = atStart ? i : len - 1 - i;
                read[index] = randBase(rng);
            }
        }
    }
    for (char& c : read)
    {
        if (rng.next() % 1000 < 5)
        {
            c = 'N';
        }
    }
    if (rng.percent(20))
    {
        lowercaseRun(rng, read, 10, 50);
    }
    return read;
}

int main(int argc, char** argv)
{
    if (argc != 4)
    {
        std::cerr << "usage: gapped_aligner_diff_driver <seed> <num_graphs> <reads_per_graph>\n";
        return 2;
    }
    Rng rng{ std::strtoull(argv[1], nullptr, 10) };
    const int numGraphs = std::atoi(argv[2]);
    const int readsPerGraph = std::atoi(argv[3]);

    std::ios::sync_with_stdio(false);
    std::string out;
    double alignSeconds = 0;
    double indexSeconds = 0;
    long numReads = 0;
    long numAlignments = 0;
    AlignerSelector selector(AlignerType::DAG_ALIGNER);
    for (int graphIndex = 0; graphIndex != numGraphs; ++graphIndex)
    {
        const TestGraph testGraph = genGraph(rng);
        Graph graph(testGraph.nodes.size());
        std::string graphError;
        try
        {
            for (size_t node = 0; node != testGraph.nodes.size(); ++node)
            {
                graph.setNodeSeq(node, testGraph.nodes[node]);
            }
            for (const auto& edge : testGraph.edges)
            {
                graph.addEdge(edge.first, edge.second);
            }
        }
        catch (const std::exception& e)
        {
            graphError = e.what();
        }
        out += "G" + std::to_string(graphIndex) + " shape " + std::to_string(testGraph.shape);
        for (const auto& node : testGraph.nodes)
        {
            out += " " + node;
        }
        out += "\n";

        std::vector<std::string> reads;
        for (int readIndex = 0; readIndex != readsPerGraph; ++readIndex)
        {
            reads.push_back(genRead(rng, testGraph));
        }

        if (!graphError.empty())
        {
            out += "G" + std::to_string(graphIndex) + " GRAPH ERROR " + graphError + "\n";
            continue;
        }

        const auto indexStart = std::chrono::steady_clock::now();
        std::unique_ptr<GappedGraphAligner> aligner;
        try
        {
            aligner.reset(new GappedGraphAligner(&graph, 14, 10, 14));
        }
        catch (const std::exception& e)
        {
            out += "G" + std::to_string(graphIndex) + " ERROR " + e.what() + "\n";
            continue;
        }
        indexSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - indexStart).count();

        for (int readIndex = 0; readIndex != readsPerGraph; ++readIndex)
        {
            const std::string& read = reads[readIndex];
            out += "G" + std::to_string(graphIndex) + " R" + std::to_string(readIndex) + " " + read + "\n";
            ++numReads;
            try
            {
                const auto start = std::chrono::steady_clock::now();
                const std::list<GraphAlignment> alignments = aligner->align(read, selector);
                alignSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                if (alignments.empty())
                {
                    out += "  NONE\n";
                }
                for (const auto& alignment : alignments)
                {
                    ++numAlignments;
                    out += "  " + alignment.path().encode() + " " + alignment.generateCigar() + "\n";
                }
            }
            catch (const std::exception& e)
            {
                out += std::string("  ERROR ") + e.what() + "\n";
            }
        }
    }
    std::cout << out;
    std::fprintf(
        stderr, "graphs %d reads %ld alignments %ld index_seconds %.3f align_seconds %.3f\n", numGraphs, numReads,
        numAlignments, indexSeconds, alignSeconds);
    return 0;
}
