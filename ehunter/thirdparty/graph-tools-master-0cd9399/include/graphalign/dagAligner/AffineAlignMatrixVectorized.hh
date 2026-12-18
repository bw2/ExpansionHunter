//
// GraphTools library
// Copyright 2017-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Roman Petrovski <RPetrovski@illumina.com>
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

#pragma once

#include <algorithm>
#include <iostream>

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#elif defined(__AVX2__)
#include <immintrin.h>
#elif defined(__SSE2__)
#include <emmintrin.h>
#endif

#include "Details.hh"

namespace graphalign
{

namespace dagAligner
{

    // the 2-d table of scores filled during the alignment
    template <typename PenaltyMatrixT, bool penalizeMove, int step = 16> class AffineAlignMatrixVectorized
    {
    public:
        typedef PenaltyMatrixT PenaltyMatrix;

    private:
        const PenaltyMatrix penaltyMatrix_;
        const Score gapOpen_;
        const Score gapExt_;

        PaddedAlignMatrix<step> v_;
        PaddedAlignMatrix<step> f_;
        PaddedAlignMatrix<step> e_;

        std::vector<typename PenaltyMatrix::QueryChar> query_;
        std::vector<typename PenaltyMatrix::TargetChar> target_;
        std::vector<Score> alignmentPenalties_[PenaltyMatrix::TARGET_CHAR_MAX_ + 1];

    public:
        AffineAlignMatrixVectorized(const PenaltyMatrix& penaltyMatrix, Score gapOpen, Score gapExt)
            : penaltyMatrix_(penaltyMatrix)
            , gapOpen_(gapOpen)
            , gapExt_(gapExt)
        {
        }

        template <typename QueryIt, typename TargetIt>
        void
        init(QueryIt queryBegin, QueryIt queryEnd, TargetIt targetBegin, TargetIt targetEnd, const EdgeMap& edgeMap)
        {
            if (queryEnd == queryBegin)
            {
                throw std::logic_error("Empty query is not allowed.");
            }

            if (targetEnd == targetBegin)
            {
                throw std::logic_error("Empty target is not allowed.");
            }

            // avoid "uninitialized read" complaints from valgrind
            query_.resize((std::distance(queryBegin, queryEnd) + step - 1) / step * step);
            query_.clear();
            penaltyMatrix_.translateQuery(queryBegin, queryEnd, std::back_inserter(query_));
            target_.clear();
            penaltyMatrix_.translateTarget(targetBegin, targetEnd, std::back_inserter(target_));

            reset(edgeMap);

            fill(edgeMap);
        }

        typedef AlignMatrix::const_iterator const_iterator;
        template <bool localAlign> const_iterator nextBestAlign(const_iterator start, Score& bestScore) const
        {
            return !localAlign ? v_.nextBestAlign(start, queryLen() - 1, bestScore)
                               : v_.nextBestAlign(start, bestScore);
        }
        const_iterator alignBegin() const { return v_.cellOneOne(); }
        const_iterator alignEnd() const { return v_.end(); }
        int targetOffset(const_iterator cell) const { return std::distance(v_.cellOneOne(), cell) / v_.paddedRowLen(); }
        int queryOffset(const_iterator cell) const { return std::distance(v_.cellOneOne(), cell) % v_.paddedRowLen(); }
        int queryLen() const { return query_.size(); }

        bool isInsertion(int q, int t) const
        {
            if (-1 == q)
            {
                return false;
            }

            const Score insExtScore = v_.at(q, t) - f_.at(q - 1, t);
            const Score insOpenScore = v_.at(q, t) - v_.at(q - 1, t);
            return gapExt_ == insExtScore || gapOpen_ + gapExt_ == insOpenScore;
        }

        bool isDeletion(int q, int t, int p) const
        {
            // q == -1 is ok here, just check the score match as usual
            const Score delExtScore = v_.at(q, t) - e_.at(q, p);
            const Score delOpenScore = v_.at(q, t) - v_.at(q, p);
            return gapExt_ == delExtScore || gapOpen_ + gapExt_ == delOpenScore;
        }

        bool isMatch(int q, int t, int p) const
        {
            if (-1 == q)
            {
                return false;
            }

            typename PenaltyMatrix::QueryChar queryChar = query_[q];
            typename PenaltyMatrix::TargetChar targetChar = target_[t];
            const Score alnScore = v_.at(q, t) - v_.at(q - 1, p);
            return penaltyMatrix_.isMatch(queryChar, targetChar) && penaltyMatrix_(queryChar, targetChar) == alnScore;
        }

        bool isMismatch(int q, int t, int p) const
        {
            if (-1 == q)
            {
                return false;
            }

            typename PenaltyMatrix::QueryChar queryChar = query_[q];
            typename PenaltyMatrix::TargetChar targetChar = target_[t];
            const Score alnScore = v_.at(q, t) - v_.at(q - 1, p);
            return !penaltyMatrix_.isMatch(queryChar, targetChar) && penaltyMatrix_(queryChar, targetChar) == alnScore;
        }

    private:
        // __attribute((noinline))
        void reset(const EdgeMap& edgeMap)
        {
            const int qLen = query_.size();
            const int tLen = target_.size();

            // fill() only ever reads alignmentPenalties_[target_[t]] — i.e. rows for target characters
            // that actually occur in target_. Computing penalty rows for absent characters (the matrix
            // has TARGET_CHAR_MAX_+1 = 16 possible codes but a typical DNA target uses ~4-5) is wasted
            // work on every alignment; restrict the computation to the present characters.
            bool targetCharPresent[PenaltyMatrix::TARGET_CHAR_MAX_ + 1] = { false };
            for (int t = 0; t < tLen; ++t)
            {
                targetCharPresent[target_[t]] = true;
            }

            for (typename PenaltyMatrix::TargetChar tc = 0; tc <= PenaltyMatrix::TARGET_CHAR_MAX_; ++tc)
            {
                if (!targetCharPresent[tc])
                {
                    continue;
                }
                alignmentPenalties_[tc].resize(qLen);
                for (int q = 0; q < qLen; ++q)
                {
                    alignmentPenalties_[tc][q] = penaltyMatrix_(query_[q], tc);
                }
            }

            v_.resizeNoFill(qLen, tLen);
            f_.resizeNoFill(qLen, tLen);
            e_.resizeNoFill(qLen, tLen);

            // Top-left sentinel must be 0.
            v_.at(-1, -1) = 0;
            f_.at(-1, -1) = 0;
            e_.at(-1, -1) = 0;

            // First column (q == -1) penalizes for deletion when penalizeMove is true.
            // e_.at(-1, t) must be SCORE_MIN for t >= 0 because isDeletion(-1, t, p) reads e_.at(-1, p).
            const Score gapOpenExt = static_cast<Score>(gapOpen_ + gapExt_);
            for (int t = 0; t < tLen; ++t)
            {
                e_.at(-1, t) = SCORE_MIN;
                if (penalizeMove)
                {
                    Score vt = SCORE_MIN;
                    Score ft = SCORE_MIN;
                    for (EdgeMap::OffsetEdges::const_iterator prevNodeIndexIt = edgeMap.prevNodesBegin(t);
                         prevNodeIndexIt != edgeMap.prevNodesEnd(t); ++prevNodeIndexIt)
                    {
                        const int p = *prevNodeIndexIt;
                        vt = std::max(vt, static_cast<Score>(v_.at(-1, p) + gapOpenExt));
                        ft = std::max(vt, static_cast<Score>(f_.at(-1, p) + gapOpenExt));
                    }
                    checkBoundaryScore(vt, qLen, tLen);
                    v_.at(-1, t) = vt;
                    f_.at(-1, t) = ft;
                }
                else
                {
                    v_.at(-1, t) = 0;
                    f_.at(-1, t) = 0;
                }
            }

            // First row (t == -1) penalizes for insertion.
            checkBoundaryScore(qLen * gapOpenExt, qLen, tLen); // its lowest score
            Score rowVal = 0;
            Score* vRowNeg1 = v_.row(0, -1);
            Score* eRowNeg1 = e_.row(0, -1);
            for (int q = 0; q < qLen; ++q)
            {
                rowVal = static_cast<Score>(rowVal + gapOpenExt);
                vRowNeg1[q] = rowVal;
                eRowNeg1[q] = rowVal;
            }
        }

        // __attribute((noinline))
        void fill(const EdgeMap& edgeMap)
        {
            const int qLen = static_cast<int>(query_.size());
            const int tLen = static_cast<int>(target_.size());
            const Score gapExt = gapExt_;
            const Score gapOpenExt = static_cast<Score>(gapOpen_ + gapExt_);
#if defined(__ARM_NEON) || defined(__aarch64__)
            const bool useSimdPrefixF = (gapOpen_ <= 0 && gapExt_ <= 0 && gapExt_ >= -4096 && gapOpen_ >= -4096);
            const int16x8_t vGapExt = vdupq_n_s16(gapExt);
            const int16x8_t vGapOpenExt = vdupq_n_s16(gapOpenExt);
            const int16x8_t vGapExt2 = vdupq_n_s16(static_cast<Score>(gapExt * 2));
            const int16x8_t vGapExt4 = vdupq_n_s16(static_cast<Score>(gapExt * 4));
            const int16x8_t vNegInf = vdupq_n_s16(SCORE_MIN);
#elif defined(__AVX2__)
            const bool useSimdPrefixF = (gapOpen_ <= 0 && gapExt_ <= 0 && gapExt_ >= -2048 && gapOpen_ >= -4096);
            const __m256i vGapExt = _mm256_set1_epi16(gapExt);
            const __m256i vGapOpenExt = _mm256_set1_epi16(gapOpenExt);
            const __m256i vGapExt2 = _mm256_set1_epi16(static_cast<Score>(gapExt * 2));
            const __m256i vGapExt4 = _mm256_set1_epi16(static_cast<Score>(gapExt * 4));
            const __m256i vGapExt8 = _mm256_set1_epi16(static_cast<Score>(gapExt * 8));
            const __m256i vNegInf = _mm256_set1_epi16(SCORE_MIN);
#elif defined(__SSE2__)
            const bool useSimdPrefixF = (gapOpen_ <= 0 && gapExt_ <= 0 && gapExt_ >= -4096 && gapOpen_ >= -4096);
            const __m128i vGapExt = _mm_set1_epi16(gapExt);
            const __m128i vGapOpenExt = _mm_set1_epi16(gapOpenExt);
            const __m128i vGapExt2 = _mm_set1_epi16(static_cast<Score>(gapExt * 2));
            const __m128i vGapExt4 = _mm_set1_epi16(static_cast<Score>(gapExt * 4));
            const __m128i vNegInf = _mm_set1_epi16(SCORE_MIN);
            const __m128i vNegInfMask1 = _mm_srli_si128(vNegInf, 14);
            const __m128i vNegInfMask2 = _mm_srli_si128(vNegInf, 12);
            const __m128i vNegInfMask4 = _mm_srli_si128(vNegInf, 8);
#endif

            for (int t = 0; t < tLen; ++t)
            {
                const typename PenaltyMatrix::TargetChar tc = target_[t];
                const Score* __restrict__ const penalties = alignmentPenalties_[tc].data();
                Score* __restrict__ const eDst = e_.row(0, t);
                Score* __restrict__ const vDst = v_.row(0, t);

                EdgeMap::OffsetEdges::const_iterator prevIt = edgeMap.prevNodesBegin(t);
                const EdgeMap::OffsetEdges::const_iterator prevEnd = edgeMap.prevNodesEnd(t);

                if (prevIt == prevEnd)
                {
                    for (int q = 0; q < qLen; ++q)
                    {
                        eDst[q] = SCORE_MIN;
                        vDst[q] = SCORE_MIN;
                    }
                    recomputeForInsertionScalar(qLen, t);
                    continue;
                }

                const int p0 = *prevIt;
                ++prevIt;

#if defined(__ARM_NEON) || defined(__aarch64__) || defined(__AVX2__) || defined(__SSE2__)
                if (prevIt == prevEnd && useSimdPrefixF)
                {
                    // Single-predecessor fused SIMD pass: computes E, G, V_in, Kogge-Stone prefix F, and V_out
                    // in one sequential pass with zero g_ matrix and zero V_in store-reload traffic.
                    const Score* __restrict__ const ep = e_.row(0, p0);
                    const Score* __restrict__ const vp = v_.row(0, p0);
                    const Score* __restrict__ const vpLeft = v_.row(-1, p0);
                    Score* __restrict__ const fDst = f_.row(0, t);

                    Score fPrev = f_.at(-1, t);
                    Score vPrevScalar = v_.at(-1, t);

                    int q = 0;
#if defined(__ARM_NEON) || defined(__aarch64__)
                    int16x8_t vPrevVec = vdupq_n_s16(vPrevScalar);
                    for (; q + 8 <= qLen; q += 8)
                    {
                        const int16x8_t epVec = vld1q_s16(ep + q);
                        const int16x8_t vpVec = vld1q_s16(vp + q);
                        const int16x8_t vpLeftVec = vld1q_s16(vpLeft + q);
                        const int16x8_t penVec = vld1q_s16(penalties + q);

                        const int16x8_t eVal = vmaxq_s16(vaddq_s16(epVec, vGapExt), vaddq_s16(vpVec, vGapOpenExt));
                        vst1q_s16(eDst + q, eVal);

                        const int16x8_t gVal = vaddq_s16(vpLeftVec, penVec);
                        const int16x8_t vIn = vmaxq_s16(gVal, eVal);

                        // Horizontal insertion recurrence (exact since gapOpen_ <= 0):
                        // f[k] = max(v_in[k-1] + gapOpenExt, f[k-1] + gapExt)
                        const int16x8_t vInLeft = vextq_s16(vPrevVec, vIn, 7);
                        int16x8_t fVec = vqaddq_s16(vInLeft, vGapOpenExt);
                        const Score carry0 = static_cast<Score>(fPrev + gapExt);
                        const Score lane0 = vgetq_lane_s16(fVec, 0);
                        if (carry0 > lane0)
                        {
                            fVec = vsetq_lane_s16(carry0, fVec, 0);
                        }

                        fVec = vmaxq_s16(fVec, vqaddq_s16(vextq_s16(vNegInf, fVec, 7), vGapExt));
                        fVec = vmaxq_s16(fVec, vqaddq_s16(vextq_s16(vNegInf, fVec, 6), vGapExt2));
                        fVec = vmaxq_s16(fVec, vqaddq_s16(vextq_s16(vNegInf, fVec, 4), vGapExt4));
                        vst1q_s16(fDst + q, fVec);

                        const int16x8_t vOut = vmaxq_s16(vIn, fVec);
                        vst1q_s16(vDst + q, vOut);

                        vPrevVec = vOut;
                        fPrev = vgetq_lane_s16(fVec, 7);
                    }
                    vPrevScalar = vgetq_lane_s16(vPrevVec, 7);
#elif defined(__AVX2__)
                    // 16 int16 lanes
                    __m256i vPrevVec = _mm256_set1_epi16(vPrevScalar);
                    for (; q + 16 <= qLen; q += 16)
                    {
                        const __m256i epVec = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ep + q));
                        const __m256i vpVec = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(vp + q));
                        const __m256i vpLeftVec = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(vpLeft + q));
                        const __m256i penVec = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(penalties + q));

                        const __m256i eVal
                            = _mm256_max_epi16(_mm256_add_epi16(epVec, vGapExt), _mm256_add_epi16(vpVec, vGapOpenExt));
                        _mm256_storeu_si256(reinterpret_cast<__m256i*>(eDst + q), eVal);

                        const __m256i gVal = _mm256_add_epi16(vpLeftVec, penVec);
                        const __m256i vIn = _mm256_max_epi16(gVal, eVal);

                        // Horizontal insertion recurrence: f[k] = max(v_in[k-1] + gapOpenExt, f[k-1] + gapExt)
                        const __m256i vInCross = _mm256_permute2x128_si256(vPrevVec, vIn, 0x21);
                        const __m256i vInLeft = _mm256_alignr_epi8(vIn, vInCross, 14);
                        __m256i fVec = _mm256_adds_epi16(vInLeft, vGapOpenExt);
                        const Score carry0 = static_cast<Score>(fPrev + gapExt);
                        const __m128i carry0Lo = _mm_insert_epi16(_mm256_castsi256_si128(vNegInf), carry0, 0);
                        fVec = _mm256_max_epi16(fVec, _mm256_inserti128_si256(vNegInf, carry0Lo, 0));

                        const __m256i fCross1 = _mm256_permute2x128_si256(vNegInf, fVec, 0x21);
                        fVec = _mm256_max_epi16(
                            fVec, _mm256_adds_epi16(_mm256_alignr_epi8(fVec, fCross1, 14), vGapExt));
                        const __m256i fCross2 = _mm256_permute2x128_si256(vNegInf, fVec, 0x21);
                        fVec = _mm256_max_epi16(
                            fVec, _mm256_adds_epi16(_mm256_alignr_epi8(fVec, fCross2, 12), vGapExt2));
                        const __m256i fCross4 = _mm256_permute2x128_si256(vNegInf, fVec, 0x21);
                        fVec = _mm256_max_epi16(
                            fVec, _mm256_adds_epi16(_mm256_alignr_epi8(fVec, fCross4, 8), vGapExt4));
                        const __m256i fShift8 = _mm256_permute2x128_si256(vNegInf, fVec, 0x21);
                        fVec = _mm256_max_epi16(fVec, _mm256_adds_epi16(fShift8, vGapExt8));
                        _mm256_storeu_si256(reinterpret_cast<__m256i*>(fDst + q), fVec);

                        const __m256i vOut = _mm256_max_epi16(vIn, fVec);
                        _mm256_storeu_si256(reinterpret_cast<__m256i*>(vDst + q), vOut);

                        vPrevVec = vOut;
                        fPrev = static_cast<Score>(_mm_extract_epi16(_mm256_extracti128_si256(fVec, 1), 7));
                    }
                    vPrevScalar = static_cast<Score>(_mm_extract_epi16(_mm256_extracti128_si256(vPrevVec, 1), 7));
#else
                    // SSE2: 8 int16 lanes (baseline x86_64)
                    __m128i vPrevVec = _mm_set1_epi16(vPrevScalar);
                    for (; q + 8 <= qLen; q += 8)
                    {
                        const __m128i epVec = _mm_loadu_si128(reinterpret_cast<const __m128i*>(ep + q));
                        const __m128i vpVec = _mm_loadu_si128(reinterpret_cast<const __m128i*>(vp + q));
                        const __m128i vpLeftVec = _mm_loadu_si128(reinterpret_cast<const __m128i*>(vpLeft + q));
                        const __m128i penVec = _mm_loadu_si128(reinterpret_cast<const __m128i*>(penalties + q));

                        const __m128i eVal
                            = _mm_max_epi16(_mm_add_epi16(epVec, vGapExt), _mm_add_epi16(vpVec, vGapOpenExt));
                        _mm_storeu_si128(reinterpret_cast<__m128i*>(eDst + q), eVal);

                        const __m128i gVal = _mm_add_epi16(vpLeftVec, penVec);
                        const __m128i vIn = _mm_max_epi16(gVal, eVal);

                        // Horizontal insertion recurrence: f[k] = max(v_in[k-1] + gapOpenExt, f[k-1] + gapExt)
                        const __m128i vInLeft
                            = _mm_or_si128(_mm_slli_si128(vIn, 2), _mm_srli_si128(vPrevVec, 14));
                        __m128i fVec = _mm_adds_epi16(vInLeft, vGapOpenExt);
                        const Score carry0 = static_cast<Score>(fPrev + gapExt);
                        fVec = _mm_max_epi16(fVec, _mm_insert_epi16(vNegInf, carry0, 0));

                        const __m128i fShift1 = _mm_or_si128(_mm_slli_si128(fVec, 2), vNegInfMask1);
                        fVec = _mm_max_epi16(fVec, _mm_adds_epi16(fShift1, vGapExt));
                        const __m128i fShift2 = _mm_or_si128(_mm_slli_si128(fVec, 4), vNegInfMask2);
                        fVec = _mm_max_epi16(fVec, _mm_adds_epi16(fShift2, vGapExt2));
                        const __m128i fShift4 = _mm_or_si128(_mm_slli_si128(fVec, 8), vNegInfMask4);
                        fVec = _mm_max_epi16(fVec, _mm_adds_epi16(fShift4, vGapExt4));
                        _mm_storeu_si128(reinterpret_cast<__m128i*>(fDst + q), fVec);

                        const __m128i vOut = _mm_max_epi16(vIn, fVec);
                        _mm_storeu_si128(reinterpret_cast<__m128i*>(vDst + q), vOut);

                        vPrevVec = vOut;
                        fPrev = static_cast<Score>(_mm_extract_epi16(fVec, 7));
                    }
                    vPrevScalar = static_cast<Score>(_mm_extract_epi16(vPrevVec, 7));
#endif

                    for (; q < qLen; ++q)
                    {
                        const Score eExt = static_cast<Score>(ep[q] + gapExt);
                        const Score eOpen = static_cast<Score>(vp[q] + gapOpenExt);
                        const Score eVal = eExt > eOpen ? eExt : eOpen;
                        eDst[q] = eVal;

                        const Score gVal = static_cast<Score>(vpLeft[q] + penalties[q]);
                        const Score vIn = gVal > eVal ? gVal : eVal;

                        const Score fExt = static_cast<Score>(fPrev + gapExt);
                        const Score fOpen = static_cast<Score>(vPrevScalar + gapOpenExt);
                        fPrev = fExt > fOpen ? fExt : fOpen;
                        fDst[q] = fPrev;

                        vPrevScalar = vIn > fPrev ? vIn : fPrev;
                        vDst[q] = vPrevScalar;
                    }
                    continue;
                }
#endif

                // First predecessor: direct write into eDst and vDst (no g_ matrix, no prior load).
                {
                    const Score* __restrict__ const ep = e_.row(0, p0);
                    const Score* __restrict__ const vp = v_.row(0, p0);
                    const Score* __restrict__ const vpLeft = v_.row(-1, p0);
                    for (int q = 0; q < qLen; ++q)
                    {
                        const Score eExt = static_cast<Score>(ep[q] + gapExt);
                        const Score eOpen = static_cast<Score>(vp[q] + gapOpenExt);
                        const Score eVal = eExt > eOpen ? eExt : eOpen;
                        eDst[q] = eVal;
                        const Score gVal = static_cast<Score>(vpLeft[q] + penalties[q]);
                        vDst[q] = gVal > eVal ? gVal : eVal;
                    }
                }

                // Additional predecessors (rare DAG join rows).
                for (; prevIt != prevEnd; ++prevIt)
                {
                    const int p = *prevIt;
                    const Score* __restrict__ const ep = e_.row(0, p);
                    const Score* __restrict__ const vp = v_.row(0, p);
                    const Score* __restrict__ const vpLeft = v_.row(-1, p);
                    for (int q = 0; q < qLen; ++q)
                    {
                        const Score eExt = static_cast<Score>(ep[q] + gapExt);
                        const Score eOpen = static_cast<Score>(vp[q] + gapOpenExt);
                        const Score eNew = eExt > eOpen ? eExt : eOpen;
                        const Score eBest = eNew > eDst[q] ? eNew : eDst[q];
                        eDst[q] = eBest;
                        const Score gNew = static_cast<Score>(vpLeft[q] + penalties[q]);
                        const Score vBest = gNew > eBest ? gNew : eBest;
                        if (vBest > vDst[q])
                        {
                            vDst[q] = vBest;
                        }
                    }
                }

                recomputeForInsertionScalar(qLen, t);
            }
        }

        // Register-carried scalar insertion recurrence (used on rows with zero or multiple predecessors, when the gap
        // penalties are outside the SIMD range, or on builds without NEON, SSE2 or AVX2).
        void recomputeForInsertionScalar(int qLen, int t)
        {
            Score* __restrict__ const v = v_.row(0, t);
            Score* __restrict__ const f = f_.row(0, t);
            const Score gapExt = gapExt_;
            const Score gapOpenExt = static_cast<Score>(gapOpen_ + gapExt_);
            Score fPrev = f_.at(-1, t);
            Score vPrev = v_.at(-1, t);

            for (int i = 0; i < qLen; ++i)
            {
                const Score fExt = static_cast<Score>(fPrev + gapExt);
                const Score fOpen = static_cast<Score>(vPrev + gapOpenExt);
                fPrev = fExt > fOpen ? fExt : fOpen;
                f[i] = fPrev;
                const Score vCur = v[i];
                vPrev = vCur > fPrev ? vCur : fPrev;
                v[i] = vPrev;
            }
        }

        friend std::ostream& operator<<(std::ostream& os, const AffineAlignMatrixVectorized& matrix)
        {
            return os << "AffineAlignMatrix(" << matrix.v_ << ")";
        }
    };

} // namespace dagAligner

} // namespace graphalign
