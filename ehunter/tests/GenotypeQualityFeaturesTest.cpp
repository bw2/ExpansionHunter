//
// ExpansionHunter
//
// Unit tests for the genotype-quality per-allele feature assembler.
//

#include "genotype_quality/GenotypeQualityFeatures.hh"

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "gmock/gmock.h"

using namespace ehunter;
using namespace ehunter::gq;

namespace
{

AlleleMetrics makeAqm()
{
    AlleleMetrics aqm;
    aqm.alleleNumber = 1;
    aqm.alleleSize = 20;
    aqm.depth = 30.5;
    aqm.qd = 4.0;
    aqm.meanInsertedBasesWithinRepeats = 0.3;
    aqm.meanDeletedBasesWithinRepeats = 0.1;
    aqm.readRepeatPurity = 0.97;
    aqm.strandBiasBinomialPhred = 1.2;
    aqm.leftFlankNormalizedDepth = 0.9;
    aqm.rightFlankNormalizedDepth = 1.1;
    aqm.highQualityUnambiguousReads = 12;
    aqm.confidenceIntervalDividedByAlleleSize = 0.285;
    return aqm;
}

} // namespace

TEST(GenotypeQualityFeatures, GenotypingRegimeRouting)
{
    EXPECT_EQ(genotypingRegimeOf(true, 0), GenotypingRegime::Quick);  // quick path -> Quick regardless of spanning
    EXPECT_EQ(genotypingRegimeOf(true, 5), GenotypingRegime::Quick);
    EXPECT_EQ(genotypingRegimeOf(false, 1), GenotypingRegime::FullSpanning);
    EXPECT_EQ(genotypingRegimeOf(false, 8), GenotypingRegime::FullSpanning);
    EXPECT_EQ(genotypingRegimeOf(false, 0), GenotypingRegime::FullNonspanning);
}

TEST(GenotypeQualityFeatures, FullGenotypingRegimeVectorMatchesFeaturesPyOrder)
{
    const CountTable spanning(std::map<int32_t, int32_t>{{20, 8}, {22, 1}});
    const CountTable flanking(std::map<int32_t, int32_t>{{18, 1}, {25, 2}});
    const CountTable hq(std::map<int32_t, int32_t>{{20, 5}});
    const CountTable inrepeat(std::map<int32_t, int32_t>{{33, 4}, {34, 1}});
    const LocusFeatureContext ctx{3, 30, spanning, flanking, hq, /*referenceRepeatPurity=*/0.92,
                                  /*coverage=*/41.5, /*numAlleles=*/2, /*numDistinctAlleles=*/2,
                                  /*inrepeatReads=*/&inrepeat, /*otherAlleleSize=*/26};

    const std::vector<double> f = assembleFeatures(ctx, /*rank=*/0, /*eh=*/20, /*ciStart=*/18,
                                                   /*ciEnd=*/24, makeAqm(), GenotypingRegime::FullSpanning);

    ASSERT_EQ(f.size(), 49u);
    EXPECT_DOUBLE_EQ(f[0], (3.0));             // motif_size
    EXPECT_DOUBLE_EQ(f[1], (10.0));            // num_repeats_in_reference = 30/3
    EXPECT_DOUBLE_EQ(f[2], (30.0));            // ref_size_bp
    EXPECT_DOUBLE_EQ(f[3], (20.0));            // eh
    EXPECT_DOUBLE_EQ(f[4], (10.0));            // eh_minus_ref = 20 - 10
    EXPECT_DOUBLE_EQ(f[5], (0.0));             // allele_rank
    EXPECT_DOUBLE_EQ(f[6], (2.0));             // n_alleles
    EXPECT_DOUBLE_EQ(f[7], (2.0));             // n_distinct_alleles (het)
    EXPECT_DOUBLE_EQ(f[8], (6.0));             // ci_width = 24 - 18
    EXPECT_DOUBLE_EQ(f[9], ((4.0 - 2.0) / 7.0)); // ci_asymmetry = ((24-20)-(20-18))/(6+1)
    EXPECT_DOUBLE_EQ(f[10], (6.0 / 21.0));     // ci_over_eh = 6/(20+1)
    EXPECT_DOUBLE_EQ(f[11], (9.0));            // spanning_total = 8 + 1
    EXPECT_DOUBLE_EQ(f[12], (3.0));            // flanking_total = 1 + 2
    EXPECT_DOUBLE_EQ(f[13], (8.0));            // spanning_at_called = count at 20
    EXPECT_DOUBLE_EQ(f[14], (1.0));            // spanning_above_called = count of 22
    EXPECT_DOUBLE_EQ(f[15], (2.0));            // flanking_above_called = count of 25
    EXPECT_DOUBLE_EQ(f[16], (8.0 / 9.0));      // support_frac
    EXPECT_DOUBLE_EQ(f[17], (3.0 / 12.0));     // flanking_frac = 3 / (3 flanking + 9 spanning)
    EXPECT_DOUBLE_EQ(f[18], (41.5));           // coverage
    EXPECT_DOUBLE_EQ(f[19], (30.5));           // depth
    EXPECT_DOUBLE_EQ(f[20], (12.0));           // hq_unambiguous_reads
    EXPECT_DOUBLE_EQ(f[21], (1.2));            // strand_bias_phred
    EXPECT_DOUBLE_EQ(f[22], (0.3));            // mean_inserted_bases
    EXPECT_DOUBLE_EQ(f[23], (0.1));            // mean_deleted_bases
    EXPECT_DOUBLE_EQ(f[24], (0.92));           // reference_repeat_purity
    EXPECT_DOUBLE_EQ(f[25], (0.97));           // read_repeat_purity
    EXPECT_DOUBLE_EQ(f[26], (-6.0));           // het_gap = 20 - 26
    EXPECT_DOUBLE_EQ(f[27], (-18.0));          // het_gap_bp = -6 * 3
    EXPECT_DOUBLE_EQ(f[28], (0.0));            // eh_minus_spanning_mode_naive = 20 - 20
    EXPECT_DOUBLE_EQ(f[29], (8.0));            // spanning_mode_naive_support = 8
    EXPECT_DOUBLE_EQ(f[30], (60.0));           // called_bp = 20 * 3
    EXPECT_DOUBLE_EQ(f[31], (30.0));           // eh_minus_ref_bp = 10 * 3
    EXPECT_DOUBLE_EQ(f[32], std::log(2.0));    // log_eh_over_ref = log(20/10)
    EXPECT_DOUBLE_EQ(f[33], (30.5 / 41.5));    // depth_over_cov
    EXPECT_DOUBLE_EQ(f[34], (9.0 / 41.5));     // spanning_over_cov
    EXPECT_DOUBLE_EQ(f[35], (3.0 / 41.5));     // flanking_over_cov
    EXPECT_DOUBLE_EQ(f[36], (12.0 / 41.5));    // hq_over_cov
    EXPECT_DOUBLE_EQ(f[37], (12.0 / 30.5));    // hq_over_depth
    EXPECT_DOUBLE_EQ(f[38], (0.0));            // spanning_below_called = 9 - 8 - 1
    EXPECT_DOUBLE_EQ(f[39], (1.0 / 9.0));      // spanning_above_frac
    EXPECT_DOUBLE_EQ(f[40], (2.0 / 3.0));      // flanking_above_frac
    EXPECT_DOUBLE_EQ(f[41], (5.0));            // hq_unamb_total (full-only)
    EXPECT_DOUBLE_EQ(f[42], (0.9));            // left_flank_norm_depth
    EXPECT_DOUBLE_EQ(f[43], (1.1));            // right_flank_norm_depth
    EXPECT_DOUBLE_EQ(f[44], (5.0));            // inrepeat_total = 4 + 1
    EXPECT_NEAR(f[45], (0.2), 1e-12);          // flank_norm_depth_diff = |0.9 - 1.1|
    EXPECT_DOUBLE_EQ(f[46], (0.9));            // min_flank_norm_depth
    EXPECT_DOUBLE_EQ(f[47], (5.0 / 41.5));     // inrepeat_over_cov
    EXPECT_DOUBLE_EQ(f[48], (5.0 / 17.0));     // inrepeat_frac = 5 / (9 + 3 + 5)
    EXPECT_TRUE(std::isnan(assembleFeatures(
        LocusFeatureContext{3, 30, spanning, flanking, hq}, 0, 20, 18, 24, makeAqm(),
        GenotypingRegime::FullSpanning)[44]));   // an unsupplied in-repeat table is NaN, not 0
}

TEST(GenotypeQualityFeatures, NumDistinctAllelesOfMatchesLenSetGenotype)
{
    // The (isHomozygous, numAlleles) pairs RepeatGenotype actually produces, against the training
    // side's len(set(genotype)) in eh_json.extract_variant_rows.
    EXPECT_EQ(numDistinctAllelesOf(/*isHomozygous=*/true, /*numAlleles=*/1), 1);   // "20"     -> {20}
    EXPECT_EQ(numDistinctAllelesOf(/*isHomozygous=*/true, /*numAlleles=*/2), 1);   // "20/20"  -> {20}
    EXPECT_EQ(numDistinctAllelesOf(/*isHomozygous=*/false, /*numAlleles=*/2), 2);  // "20/97"  -> {20,97}
}

TEST(GenotypeQualityFeatures, HomozygousAndHemizygousDistinctAlleleCounts)
{
    const CountTable spanning(std::map<int32_t, int32_t>{{20, 8}});
    const CountTable flanking;
    const CountTable hq(std::map<int32_t, int32_t>{{20, 5}});
    // Diploid hom call (20/20): two alleles, one distinct size.
    const LocusFeatureContext hom{3, 30, spanning, flanking, hq, 0.92, 41.5, 2, 1};
    const std::vector<double> fHom = assembleFeatures(hom, 0, 20, 18, 24, makeAqm(), GenotypingRegime::Quick);
    EXPECT_DOUBLE_EQ(fHom[6], 2.0);
    EXPECT_DOUBLE_EQ(fHom[7], 1.0);
    // Hemizygous call (20): one allele, one distinct size.
    const LocusFeatureContext hemi{3, 30, spanning, flanking, hq, 0.92, 41.5, 1, 1};
    const std::vector<double> fHemi = assembleFeatures(hemi, 0, 20, 18, 24, makeAqm(), GenotypingRegime::Quick);
    EXPECT_DOUBLE_EQ(fHemi[6], 1.0);
    EXPECT_DOUBLE_EQ(fHemi[7], 1.0);
}

TEST(GenotypeQualityFeatures, UnsetLocusContextFieldsMapToNaN)
{
    const CountTable spanning(std::map<int32_t, int32_t>{{20, 8}});
    const CountTable flanking;
    const CountTable hq(std::map<int32_t, int32_t>{{20, 5}});
    // Defaults: coverage NaN, numAlleles/numDistinctAlleles 0 (not set).
    const LocusFeatureContext ctx{3, 30, spanning, flanking, hq};

    const std::vector<double> f = assembleFeatures(ctx, 0, 20, 18, 24, makeAqm(), GenotypingRegime::Quick);
    EXPECT_TRUE(std::isnan(f[6]));  // n_alleles
    EXPECT_TRUE(std::isnan(f[7]));  // n_distinct_alleles
    EXPECT_TRUE(std::isnan(f[18])); // coverage
    EXPECT_TRUE(std::isnan(f[26])); // het_gap
}

TEST(GenotypeQualityFeatures, QuickGenotypingRegimeOmitsFlankDepths)
{
    const CountTable spanning(std::map<int32_t, int32_t>{{20, 8}});
    const CountTable flanking;
    const CountTable hq(std::map<int32_t, int32_t>{{20, 5}});
    const LocusFeatureContext ctx{3, 30, spanning, flanking, hq};

    const std::vector<double> f = assembleFeatures(ctx, 0, 20, 18, 24, makeAqm(), GenotypingRegime::Quick);
    EXPECT_EQ(f.size(), 41u); // QUICK_FEATURES omits full-only flank/inrepeat/hq_unamb_total features
}

TEST(GenotypeQualityFeatures, RepeatPuritySentinelMapsToNaN)
{
    const CountTable spanning(std::map<int32_t, int32_t>{{20, 8}});
    const CountTable flanking;
    const CountTable hq(std::map<int32_t, int32_t>{{20, 5}});
    // Default ctx.referenceRepeatPurity (-1.0, not computed) and an aqm with the default
    // (unset) readRepeatPurity (-1.0) should both map to NaN, not the raw sentinel.
    const LocusFeatureContext ctx{3, 30, spanning, flanking, hq};
    AlleleMetrics aqm = makeAqm();
    aqm.readRepeatPurity = -1.0;

    const std::vector<double> f = assembleFeatures(ctx, 0, 20, 18, 24, aqm, GenotypingRegime::Quick);
    EXPECT_TRUE(std::isnan(f[24])); // reference_repeat_purity
    EXPECT_TRUE(std::isnan(f[25])); // read_repeat_purity
}

TEST(GenotypeQualityFeatures, SupportFracIsNaNWhenNoSpanningReads)
{
    const CountTable spanning; // empty
    const CountTable flanking;
    const CountTable hq;
    const LocusFeatureContext ctx{3, 30, spanning, flanking, hq};

    const std::vector<double> f = assembleFeatures(ctx, 0, 20, 18, 24, makeAqm(), GenotypingRegime::Quick);
    EXPECT_TRUE(std::isnan(f[16])); // support_frac undefined with 0 spanning reads
    EXPECT_DOUBLE_EQ(f[11], 0.0);   // spanning_total
    EXPECT_DOUBLE_EQ(f[13], 0.0);   // spanning_at_called
    EXPECT_DOUBLE_EQ(f[12], 0.0);   // flanking_total
    EXPECT_DOUBLE_EQ(f[17], 0.0);   // flanking_frac is 0, not NaN, with no reads of either kind
    EXPECT_TRUE(std::isnan(f[28])); // eh_minus_spanning_mode_naive is NaN with 0 spanning reads
    EXPECT_DOUBLE_EQ(f[29], 0.0);   // spanning_mode_naive_support is 0
}

TEST(GenotypeQualityFeatures, ValuesKeepFullDoublePrecisionForTheModel)
{
    // The training side keeps float64 end to end, so inference must hand the model the full double.
    // An earlier pipeline downcast the training parquets to float32 and this assembler reproduced that
    // downcast; both are gone. 47.47 and 21/53 are not exactly representable in float32, so a
    // reinstated round-trip on this side alone shows up here.
    const CountTable spanning(std::map<int32_t, int32_t>{{20, 32}});
    const CountTable flanking(std::map<int32_t, int32_t>{{25, 21}});
    const CountTable hq(std::map<int32_t, int32_t>{{20, 5}});
    const LocusFeatureContext ctx{3, 30, spanning, flanking, hq, 0.92, /*coverage=*/47.47, 2, 2};

    const std::vector<double> f = assembleFeatures(ctx, 0, 20, 18, 24, makeAqm(), GenotypingRegime::Quick);
    EXPECT_DOUBLE_EQ(f[18], 47.47);          // coverage, not its float32 image
    EXPECT_DOUBLE_EQ(f[17], 21.0 / 53.0);    // flanking_frac, not its float32 image
    EXPECT_NE(f[18], static_cast<double>(static_cast<float>(47.47)));
    EXPECT_NE(f[17], static_cast<double>(static_cast<float>(21.0 / 53.0)));
    EXPECT_DOUBLE_EQ(f[12], 21.0);           // flanking_total: integral, identical either way
    EXPECT_TRUE(std::isnan(assembleFeatures(
        LocusFeatureContext{3, 30, spanning, flanking, hq}, 0, 20, 18, 24, makeAqm(),
        GenotypingRegime::Quick)[18]));      // an unsupplied coverage is still NaN
}

TEST(GenotypeQualityFeatures, AlleleMetricsAreRoundedTo3DecimalsLikeTheEmittedJson)
{
    // The training parquets are parsed from JsonWriter's output, where every AlleleQualityMetrics
    // field goes through round3. Inference must round the same way, or it feeds the model a value up
    // to 5e-4 away from the one training saw. makeAqm()'s values are already 3-decimal, so this test
    // supplies longer ones.
    const CountTable spanning(std::map<int32_t, int32_t>{{20, 8}});
    const CountTable flanking;
    const CountTable hq(std::map<int32_t, int32_t>{{20, 5}});
    const LocusFeatureContext ctx{3, 30, spanning, flanking, hq, /*referenceRepeatPurity=*/0.9166666, 41.5, 2, 2};
    AlleleMetrics aqm = makeAqm();
    aqm.depth = 22.3333333;
    aqm.strandBiasBinomialPhred = 5.4321987;
    aqm.readRepeatPurity = 0.9594999;
    aqm.leftFlankNormalizedDepth = 0.7776666;

    const std::vector<double> f = assembleFeatures(ctx, 0, 20, 18, 24, aqm, GenotypingRegime::FullSpanning);
    EXPECT_DOUBLE_EQ(f[19], (22.333));  // depth
    EXPECT_DOUBLE_EQ(f[21], (5.432));   // strand_bias_phred
    EXPECT_DOUBLE_EQ(f[24], (0.917));   // reference_repeat_purity
    EXPECT_DOUBLE_EQ(f[25], (0.959));   // read_repeat_purity
    EXPECT_DOUBLE_EQ(f[42], (0.778));   // left_flank_norm_depth (full-only)
    EXPECT_NE(f[19], (22.3333333));     // the unrounded value must NOT have reached the model
}

TEST(GenotypeQualityFeatures, CanonicalNamesMatchAssemblerOrder)
{
    const std::vector<std::string>& quick = featureNamesForGenotypingRegime(GenotypingRegime::Quick);
    const std::vector<std::string>& full = featureNamesForGenotypingRegime(GenotypingRegime::FullSpanning);
    ASSERT_EQ(quick.size(), 41u);
    ASSERT_EQ(full.size(), 49u);
    EXPECT_EQ(quick.front(), "motif_size");           // value index 0 in the asserts above
    EXPECT_EQ(quick[6], "n_alleles");                 // value index 6
    EXPECT_EQ(quick[7], "n_distinct_alleles");        // value index 7
    EXPECT_EQ(quick[12], "flanking_total");           // value index 12
    EXPECT_EQ(quick[17], "flanking_frac");            // value index 17
    EXPECT_EQ(quick[18], "coverage");                 // value index 18
    EXPECT_EQ(quick[19], "depth");                    // value index 19
    EXPECT_EQ(quick[23], "mean_deleted_bases");       // value index 23
    EXPECT_EQ(quick[24], "reference_repeat_purity");  // value index 24
    EXPECT_EQ(quick[25], "read_repeat_purity");       // value index 25
    EXPECT_EQ(quick[26], "het_gap");                  // value index 26
    EXPECT_EQ(quick.back(), "flanking_above_frac");   // value index 40
    EXPECT_EQ(full[41], "hq_unamb_total");            // full-only, value index 41
    EXPECT_EQ(full[42], "left_flank_norm_depth");     // full-only, value index 42
    EXPECT_EQ(full[43], "right_flank_norm_depth");    // full-only, value index 43
    EXPECT_EQ(full[44], "inrepeat_total");            // full-only, value index 44
    EXPECT_EQ(full.back(), "inrepeat_frac");          // full-only, value index 48
    EXPECT_TRUE(std::equal(quick.begin(), quick.end(), full.begin())); // full is quick + 8
    EXPECT_EQ(featureNamesForGenotypingRegime(GenotypingRegime::FullNonspanning), full); // both full genotyping_regimes share the list
}
