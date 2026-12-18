//
// ExpansionHunter
//
// Unit tests for the graph-tools DAG aligner's 16-bit score limits.
//

#include "graphalign/DagAlignerAffine.hh"
#include "graphalign/PinnedDagAligner.hh"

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
