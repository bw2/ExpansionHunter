//
// ExpansionHunter
//
// Unit tests for the graph-tools DAG aligner: its 16-bit score limits, and agreement between the SIMD score matrix and
// the scalar one.
//

#include "graphalign/DagAlignerAffine.hh"
#include "graphalign/PinnedDagAligner.hh"

#include <algorithm>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "gtest/gtest.h"

using namespace graphalign::dagAligner;

namespace
{

// Aligns a query of queryLen bases to a linear target of targetLen bases, with the scores EH uses, and returns the
// best alignment score
template <typename AlignMatrixT> Score alignAllA(int queryLen, int targetLen)
{
    Aligner<AlignMatrixT, false> aligner(BaseMatchingPenaltyMatrix(5, -4), -8, -2);
    const std::string query(queryLen, 'A');
    const std::string target(targetLen, 'A');
    const EdgeMap edgeMap(std::vector<std::pair<int, int>>({ { targetLen, targetLen } }), std::vector<int>({ 0 }));
    aligner.align(query.begin(), query.end(), target.begin(), target.end(), edgeMap);
    std::vector<Cigar> cigars;
    Score secondBestScore = 0;
    return aligner.template backtrackAllPaths<false>(edgeMap, cigars, secondBestScore);
}

template <typename AlignMatrixT> void expectLongInputsThrow()
{
    // At the limit the scores are still exact: 3000 matches score 5 each
    EXPECT_EQ(15000, alignAllA<AlignMatrixT>(3000, 3000));
    EXPECT_THROW(alignAllA<AlignMatrixT>(3001, 10), std::length_error);
    EXPECT_THROW(alignAllA<AlignMatrixT>(10, 3001), std::length_error);
}

// Returns an integer in [lo, hi]. Uses rng() directly, because std::uniform_int_distribution's output differs between
// standard libraries and the test cases should be the same on every platform.
int randomInt(std::mt19937& rng, int lo, int hi) { return lo + static_cast<int>(rng() % (hi - lo + 1)); }

char randomBase(std::mt19937& rng) { return "ACGTACGTACGTACGTN"[rng() % 17]; }

// Fills target with a random DAG of 1-6 nodes of 1-40 bases and returns its edges. Each node after the first is entered
// from 1-3 of: the ends of earlier nodes and the graph entry (-1), so the target has rows with one predecessor (the
// fused SIMD path) and rows with several (the scalar join path).
EdgeMap makeRandomGraph(std::mt19937& rng, std::string& target)
{
    std::vector<std::pair<int, int>> edges;
    std::vector<int> nodeIds;
    std::vector<int> entryOffsets = { -1 };
    for (int node = 0, nodeCount = randomInt(rng, 1, 6); node != nodeCount; ++node)
    {
        if (node)
        {
            std::set<int> predecessors;
            const int predecessorCount = randomInt(rng, 1, std::min(3, static_cast<int>(entryOffsets.size())));
            while (static_cast<int>(predecessors.size()) < predecessorCount)
            {
                predecessors.insert(entryOffsets[randomInt(rng, 0, entryOffsets.size() - 1)]);
            }
            for (int predecessor : predecessors)
            {
                edges.emplace_back(predecessor, target.size());
            }
        }
        for (int i = randomInt(rng, 1, 40); i; --i)
        {
            target += randomBase(rng);
        }
        nodeIds.push_back(node);
        entryOffsets.push_back(target.size() - 1);
    }
    edges.emplace_back(target.size(), target.size());
    return EdgeMap(edges, nodeIds);
}

// Returns a query of 1-150 bases, so that the SIMD loops run with every lane remainder. A quarter of the queries are
// random; the rest copy the target from a random offset with ~4% each of substitutions, insertions and deletions.
std::string makeRandomQuery(std::mt19937& rng, const std::string& target)
{
    const int length = randomInt(rng, 1, 150);
    const bool copyTarget = rng() % 4;
    std::string query;
    for (std::size_t t = randomInt(rng, 0, target.size() - 1); static_cast<int>(query.size()) < length;
         t = (t + 1) % target.size())
    {
        const int event = randomInt(rng, 0, 99);
        if (!copyTarget || event < 4)
        {
            query += randomBase(rng);
        }
        else if (event < 8)
        {
            query += randomBase(rng);
            query += target[t];
        }
        else if (event >= 12)
        {
            query += target[t];
        }
    }
    query.resize(length);
    return query;
}

// Aligns query to the graph and returns the whole score matrix, the best and second-best scores, and the CIGARs of the
// best alignments, as text
template <typename AlignMatrixT>
std::string describeAlignment(
    const std::string& query, const std::string& target, const EdgeMap& edgeMap, Score match, Score mismatch,
    Score gapOpen, Score gapExt)
{
    Aligner<AlignMatrixT, false> aligner(BaseMatchingPenaltyMatrix(match, mismatch), gapOpen, gapExt);
    aligner.align(query.begin(), query.end(), target.begin(), target.end(), edgeMap);
    std::vector<Cigar> cigars;
    Score secondBestScore = 0;
    const Score bestScore = aligner.template backtrackAllPaths<false>(edgeMap, cigars, secondBestScore);
    std::ostringstream description;
    description << aligner << "\nbest score " << bestScore << ", second best " << secondBestScore;
    for (const Cigar& cigar : cigars)
    {
        description << "\n" << cigar;
    }
    return description.str();
}

} // namespace

// Regression: the int16 scores used to wrap silently from ~3276 bp on, returning garbage alignments
TEST(DagAligner, VectorizedMatrixThrowsInsteadOfOverflowingScores)
{
    expectLongInputsThrow<AffineAlignMatrixVectorized<BaseMatchingPenaltyMatrix, true>>();
}

TEST(DagAligner, ScalarMatrixThrowsInsteadOfOverflowingScores)
{
    expectLongInputsThrow<AffineAlignMatrix<BaseMatchingPenaltyMatrix, true>>();
}

// The SIMD (NEON or SSE2) score matrix must match the scalar one cell for cell, on random graphs, queries and scores.
// Uses penalizeMove = true, as EH's PinnedDagAligner does (graph-tools' backtracking fails on these graphs without it).
TEST(DagAligner, VectorizedMatrixMatchesScalarMatrixOnRandomGraphs)
{
    std::mt19937 rng(20261218);
    for (int iteration = 0; iteration != 300; ++iteration)
    {
        std::string target;
        const EdgeMap edgeMap = makeRandomGraph(rng, target);
        const std::string query = makeRandomQuery(rng, target);
        // EH's scores half of the time, otherwise random ones with gap open <= 0, which the SIMD path requires
        const bool ehScores = rng() % 2;
        const Score match = ehScores ? 5 : randomInt(rng, 1, 10);
        const Score mismatch = ehScores ? -4 : -randomInt(rng, 1, 10);
        const Score gapOpen = ehScores ? -8 : -randomInt(rng, 0, 15);
        const Score gapExt = ehScores ? -2 : -randomInt(rng, 1, 5);

        const std::string scalar = describeAlignment<AffineAlignMatrix<BaseMatchingPenaltyMatrix, true>>(
            query, target, edgeMap, match, mismatch, gapOpen, gapExt);
        const std::string vectorized = describeAlignment<AffineAlignMatrixVectorized<BaseMatchingPenaltyMatrix, true>>(
            query, target, edgeMap, match, mismatch, gapOpen, gapExt);
        ASSERT_TRUE(scalar == vectorized)
            << "iteration " << iteration << ": query " << query << ", target " << target << ", " << edgeMap
            << ", scores " << match << " " << mismatch << " " << gapOpen << " " << gapExt << "\nscalar:\n"
            << scalar << "\nvectorized:\n"
            << vectorized;
    }
}
