//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Egor Dolzhenko <edolzhenko@illumina.com>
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
//

#pragma once

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include <boost/optional.hpp>

#include "core/CountTable.hh"
#include "genotyping/AlleleChecker.hh"
#include "genotyping/RepeatGenotype.hh"
#include "genotyping/SmallVariantGenotype.hh"
#include "locus/AlleleQualityMetrics.hh"
#include "locus/FlankingVariants.hh"
#include "locus/LongestPureSegments.hh"
#include "locus/MotifComposition.hh"
#include "locus/RFC1Status.hh"

namespace ehunter
{

enum class GenotypeFilter : unsigned
{
    kLowDepth = 1
};

GenotypeFilter operator|(GenotypeFilter left, GenotypeFilter right);
GenotypeFilter operator&(GenotypeFilter left, GenotypeFilter right);

class VariantFindings;
class RepeatFindings;
class SmallVariantFindings;

struct VariantFindingsVisitor
{
    virtual void visit(const RepeatFindings* findingsPtr) = 0;
    virtual void visit(const SmallVariantFindings* findingsPtr) = 0;
};

class VariantFindings
{
public:
    virtual ~VariantFindings() = default;
    virtual void accept(VariantFindingsVisitor* visitorPtr) = 0;
};

class RepeatFindings : public VariantFindings
{
public:
    RepeatFindings(
        CountTable countsOfSpanningReads, CountTable countsOfFlankingReads, CountTable countsOfInrepeatReads,
        AlleleCount alleleCount, boost::optional<RepeatGenotype> optionalGenotype, GenotypeFilter genotypeFilter)
        : countsOfSpanningReads_(std::move(countsOfSpanningReads))
        , countsOfFlankingReads_(std::move(countsOfFlankingReads))
        , countsOfInrepeatReads_(std::move(countsOfInrepeatReads))
        , alleleCount_(alleleCount)
        , optionalGenotype_(std::move(optionalGenotype))
        , genotypeFilter_(genotypeFilter)
    {
    }

    ~RepeatFindings() override = default;
    void accept(VariantFindingsVisitor* visitorPtr) override { visitorPtr->visit(this); }

    const CountTable& countsOfSpanningReads() const { return countsOfSpanningReads_; }
    const CountTable& countsOfFlankingReads() const { return countsOfFlankingReads_; }
    const CountTable& countsOfInrepeatReads() const { return countsOfInrepeatReads_; }

    AlleleCount alleleCount() const { return alleleCount_; }
    const boost::optional<RepeatGenotype>& optionalGenotype() const { return optionalGenotype_; }
    GenotypeFilter genotypeFilter() const { return genotypeFilter_; }

    void setRFC1Status(const RFC1Status& rfc1Status) { rfc1Status_ = rfc1Status; }

    boost::optional<RFC1Status> getRFC1Status() const { return rfc1Status_; }

    void setAlleleQualityMetrics(const RepeatAlleleQualityMetrics& metrics) { alleleQualityMetrics_ = metrics; }

    boost::optional<RepeatAlleleQualityMetrics> alleleQualityMetrics() const { return alleleQualityMetrics_; }

    // Whether the genotype counts the in-repeat read pairs that did not align to the locus (off-target in-repeat read
    // pairs), which it does only when the locus has a long in-repeat read (strgt::addIrrPairsIfPossibleExpansion).
    // REViewer draws those pairs only then.
    void setOfftargetIrrPairsWereCounted(bool wereCounted) { offtargetIrrPairsWereCounted_ = wereCounted; }

    bool offtargetIrrPairsWereCounted() const { return offtargetIrrPairsWereCounted_; }

    // Off-target region discovery (see locus/OfftargetRegionDiscovery.hh), set only at loci where it ran: the number of
    // in-repeat read pairs found in the discovered regions, plus those placed at the locus whose reads didn't align to
    // it, and the genotype with those pairs added, which is unset when the regular genotype is (eg. at low depth). Emitted as CountOfOfftargetReadPairs, and as
    // GenotypeWithOfftargetReads with its confidence interval.
    void setCountOfDiscoveredOfftargetReadPairs(int count) { countOfDiscoveredOfftargetReadPairs_ = count; }
    const boost::optional<int>& countOfDiscoveredOfftargetReadPairs() const
    {
        return countOfDiscoveredOfftargetReadPairs_;
    }
    void setGenotypeWithOfftargetReads(RepeatGenotype genotype) { genotypeWithOfftargetReads_ = std::move(genotype); }
    const boost::optional<RepeatGenotype>& genotypeWithOfftargetReads() const { return genotypeWithOfftargetReads_; }

    void setConsensusSequences(const std::vector<std::string>& sequences) { consensusSequences_ = sequences; }

    const std::vector<std::string>& consensusSequences() const { return consensusSequences_; }

    void setConsensusReadSupport(const std::vector<std::string>& support) { consensusReadSupport_ = support; }

    const std::vector<std::string>& consensusReadSupport() const { return consensusReadSupport_; }

    // What each allele's consensus sequence leaves out, one entry per consensus sequence (see
    // locus/LongestPureSegments.hh). Set with the consensus sequences.
    void setPartsOfAllelesMissingFromConsensus(std::vector<PartsOfAlleleMissingFromConsensus> parts)
    {
        partsOfAllelesMissingFromConsensus_ = std::move(parts);
    }

    const std::vector<PartsOfAlleleMissingFromConsensus>& partsOfAllelesMissingFromConsensus() const
    {
        return partsOfAllelesMissingFromConsensus_;
    }

    // Each motif's longest pure segment in each allele, set where both the motif composition and the consensus
    // sequences are computed. Emitted as "LongestPureSegments".
    void setLongestPureSegments(std::vector<MotifLongestPureSegments> longestPureSegments)
    {
        longestPureSegments_ = std::move(longestPureSegments);
    }

    const std::vector<MotifLongestPureSegments>& longestPureSegments() const { return longestPureSegments_; }

    void setCountsOfHighQualityUnambiguousReads(const CountTable& counts) { countsOfHighQualityUnambiguousReads_ = counts; }

    const CountTable& countsOfHighQualityUnambiguousReads() const { return countsOfHighQualityUnambiguousReads_; }

    // True when this genotype came from the optimized-streaming fast path (processLocusFast) rather
    // than the full genotyper.
    void setQuickGenotype(bool quickGenotype) { quickGenotype_ = quickGenotype; }

    bool quickGenotype() const { return quickGenotype_; }

    // True when this locus's read set was reservoir-sampled because it exceeded the --max-depth cap
    // (see LocusCache in HtsLowMemStreamingHelpers.hh). Emitted as "ReservoirSampling": true.
    void setReservoirSampling(bool reservoirSampling) { reservoirSampling_ = reservoirSampling; }

    bool reservoirSampling() const { return reservoirSampling_; }

    // Thread-CPU time (milliseconds) spent genotyping this locus, recorded only under --output-genotype-timing
    // (on both the full-genotyper and optimized-streaming fast paths). Unset when the flag is off.
    // Emitted as "GenotypingTimeMillis".
    void setGenotypingTimeMillis(double genotypingTimeMillis) { genotypingTimeMillis_ = genotypingTimeMillis; }

    boost::optional<double> genotypingTimeMillis() const { return genotypingTimeMillis_; }

    // Counts of motifs and adjacent motif pairs in the reads' repeat sequence, set only under
    // --output-motif-composition (see locus/MotifComposition.hh). Emitted as "MotifComposition".
    void setMotifComposition(MotifComposition motifComposition) { motifComposition_ = std::move(motifComposition); }

    const boost::optional<MotifComposition>& motifComposition() const { return motifComposition_; }

    // Small variants in the locus flanks with their REF and ALT read counts for each allele, set only under
    // --output-flanking-variants (see locus/FlankingVariants.hh). Emitted as "FlankingVariants".
    void setFlankingVariants(std::vector<AlleleFlankingVariants> flankingVariants)
    {
        flankingVariants_ = std::move(flankingVariants);
    }

    const boost::optional<std::vector<AlleleFlankingVariants>>& flankingVariants() const { return flankingVariants_; }

    // Compares core findings only: read counts and genotype.
    // Deliberately excludes:
    // - alleleCount_: derived from sample sex and chromosome type, not from the findings themselves
    // - genotypeFilter_: metadata about genotyping confidence, not the findings
    // - rfc1Status_, alleleQualityMetrics_: post-hoc enrichment fields
    // - consensusSequences_, consensusReadSupport_: derived consensus annotations
    // - motifComposition_: derived motif counts
    // - partsOfAllelesMissingFromConsensus_, longestPureSegments_: derived from the consensus and motif counts
    // - flankingVariants_: derived flank variant counts
    // - countOfDiscoveredOfftargetReadPairs_, genotypeWithOfftargetReads_: a second genotype, beside the findings
    // These excluded fields are either metadata, derived from external context, or
    // post-hoc annotations that don't represent the fundamental repeat findings.
    bool operator==(const RepeatFindings& other) const
    {
        return countsOfSpanningReads_ == other.countsOfSpanningReads_
            && countsOfFlankingReads_ == other.countsOfFlankingReads_
            && countsOfInrepeatReads_ == other.countsOfInrepeatReads_
            && optionalGenotype_ == other.optionalGenotype_;
    }

private:
    CountTable countsOfSpanningReads_;
    CountTable countsOfFlankingReads_;
    CountTable countsOfInrepeatReads_;
    AlleleCount alleleCount_;
    boost::optional<RepeatGenotype> optionalGenotype_;
    GenotypeFilter genotypeFilter_;
    boost::optional<RFC1Status> rfc1Status_;
    boost::optional<RepeatAlleleQualityMetrics> alleleQualityMetrics_;
    bool offtargetIrrPairsWereCounted_ = false;
    boost::optional<int> countOfDiscoveredOfftargetReadPairs_;
    boost::optional<RepeatGenotype> genotypeWithOfftargetReads_;
    std::vector<std::string> consensusSequences_;   // One consensus sequence per allele
    std::vector<std::string> consensusReadSupport_; // Per-position read support as digit string, one per allele
    std::vector<PartsOfAlleleMissingFromConsensus> partsOfAllelesMissingFromConsensus_; // one per consensus sequence
    std::vector<MotifLongestPureSegments> longestPureSegments_; // empty unless computed
    CountTable countsOfHighQualityUnambiguousReads_; // Counts by allele size (repeat units)
    bool quickGenotype_ = false;                     // genotyped via the fast path (processLocusFast)
    bool reservoirSampling_ = false;                 // read set reservoir-sampled due to the --max-depth cap
    boost::optional<double> genotypingTimeMillis_;   // thread-CPU full-genotyping time (ms), --output-genotype-timing
    boost::optional<MotifComposition> motifComposition_; // --output-motif-composition
    boost::optional<std::vector<AlleleFlankingVariants>> flankingVariants_; // --output-flanking-variants
};

class SmallVariantFindings : public VariantFindings
{
public:
    SmallVariantFindings(
        int numRefReads, int numAltReads, AlleleCheckSummary refAlleleStatus, AlleleCheckSummary altAlleleStatus,
        AlleleCount alleleCount, boost::optional<SmallVariantGenotype> optionalGenotype, GenotypeFilter genotypeFilter)
        : numRefReads_(numRefReads)
        , numAltReads_(numAltReads)
        , refAlleleStatus_(refAlleleStatus)
        , altAlleleStatus_(altAlleleStatus)
        , alleleCount_(alleleCount)
        , optionalGenotype_(std::move(optionalGenotype))
        , genotypeFilter_(genotypeFilter)
    {
    }

    ~SmallVariantFindings() override = default;
    void accept(VariantFindingsVisitor* visitorPtr) override { visitorPtr->visit(this); }

    int numRefReads() const { return numRefReads_; }
    int numAltReads() const { return numAltReads_; }
    AlleleCount alleleCount() const { return alleleCount_; }
    const boost::optional<SmallVariantGenotype>& optionalGenotype() const { return optionalGenotype_; }
    GenotypeFilter genotypeFilter() const { return genotypeFilter_; }

    AlleleCheckSummary refAllelePresenceStatus() const { return refAlleleStatus_; }
    AlleleCheckSummary altAllelePresenceStatus() const { return altAlleleStatus_; }

private:
    int numRefReads_;
    int numAltReads_;
    AlleleCheckSummary refAlleleStatus_;
    AlleleCheckSummary altAlleleStatus_;
    AlleleCount alleleCount_;
    boost::optional<SmallVariantGenotype> optionalGenotype_;
    GenotypeFilter genotypeFilter_;
};

std::ostream& operator<<(std::ostream& out, const RepeatFindings& repeatFindings);

}
