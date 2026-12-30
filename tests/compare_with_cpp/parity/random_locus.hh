// The pieces of the pseudo-random loci and reads that alignment, reviewer and locus_dump.hh (locus and reviewer_locus)
// have in common: the features of a locus structure, haplotypes' repeats and the reads cut from them. How often each
// kind of feature and each kind of read comes up is up to the harness. The dumps of a seed depend on the order of the
// draws here.
#pragma once

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <string>
#include <vector>

#include "parity_common.hh"

// One feature of a random locus structure, with the sequences a haplotype can take through it
struct Feature
{
    std::string token; // in the LocusStructure
    std::vector<std::string> alleles; // of a flank, a sequence between variants (one), a swap or an indel (two)
    std::string motif; // of a repeat
    bool isRepeat = false;
    bool isSkippable = true;
    bool isInsertion = false; // for (S)? features: the reference lacks the sequence
    bool isFlank = false;
};

inline Feature repeatFeature(const std::string& motif, bool isSkippable)
{
    Feature feature;
    feature.token = "(" + motif + ")" + (isSkippable ? "*" : "+");
    feature.motif = motif;
    feature.isRepeat = true;
    feature.isSkippable = isSkippable;
    return feature;
}

inline Feature fixedFeature(const std::string& sequence)
{
    Feature feature;
    feature.token = sequence;
    feature.alleles = { sequence };
    return feature;
}

inline Feature swapFeature(Rng& rng)
{
    const std::string first(1, rng.base());
    std::string second(1, rng.base());
    while (second == first)
    {
        second = std::string(1, rng.base());
    }
    Feature feature;
    feature.token = "(" + first + "|" + second + ")";
    feature.alleles = { first, second };
    return feature;
}

inline Feature indelFeature(Rng& rng)
{
    const std::string inserted = rng.bases(rng.integer(1, 6));
    Feature feature;
    feature.token = "(" + inserted + ")?";
    feature.alleles = { inserted, "" };
    return feature;
}

// A flank, at times with a low-complexity stretch, which gives kmers with several paths, or with Ns, as in reference
// gaps (catalog loading allows up to 5 per flank)
inline std::string randomFlank(Rng& rng, int64_t length)
{
    std::string flank = rng.bases(length);
    if (rng.chance(0.15))
    {
        const int64_t runLength = rng.integer(10, 40);
        const int64_t start = rng.integer(0, std::max<int64_t>(0, length - runLength));
        const std::string unit = rng.bases(rng.integer(1, 3));
        for (int64_t index = 0; index < runLength && start + index < length; ++index)
        {
            flank[start + index] = unit[index % unit.size()];
        }
    }
    if (rng.chance(0.04))
    {
        const int64_t start = rng.integer(0, length - 1);
        const int64_t runLength = rng.integer(1, 5);
        for (int64_t index = 0; index < runLength && start + index < length; ++index)
        {
            flank[start + index] = 'N';
        }
    }
    return flank;
}

// Replaces the end of the left flank by three copies of the motif of the repeat next to it, as reference flanks often
// end, if the flank is longer than that
inline void endLeftFlankWithMotifCopies(Rng& rng, Feature& leftFlank, const std::string& motif)
{
    std::string copies;
    for (int copy = 0; copy != 3; ++copy)
    {
        copies += expandIupac(rng, motif);
    }
    std::string& sequence = leftFlank.alleles[0];
    if (copies.size() < sequence.size())
    {
        sequence.replace(sequence.size() - copies.size(), copies.size(), copies);
        leftFlank.token = sequence;
    }
}

// The most units a haplotype has of the repeat: two and a half read lengths of them, and at least 2
inline int64_t maxRepeatUnits(const Feature& repeat, int readLength)
{
    return std::max<int64_t>(2, (5 * readLength / 2) / static_cast<int64_t>(repeat.motif.size()));
}

// numUnits copies of the repeat's motif (at least one if the repeat cannot be skipped), 2% of them impure
inline std::string repeatTract(Rng& rng, const Feature& repeat, int64_t numUnits)
{
    if (!repeat.isSkippable)
    {
        numUnits = std::max<int64_t>(numUnits, 1);
    }
    std::string tract;
    for (int64_t unit = 0; unit < numUnits; ++unit)
    {
        std::string copy = expandIupac(rng, repeat.motif);
        if (rng.chance(0.02))
        {
            copy[rng.integer(0, copy.size() - 1)] = rng.base();
        }
        tract += copy;
    }
    return tract;
}

// A repeat tract of up to 12 units, or one of any length up to maxRepeatUnits
inline std::string randomRepeatTract(Rng& rng, const Feature& repeat, int readLength)
{
    const int64_t numUnits
        = rng.chance(0.5) ? rng.integer(0, 12) : rng.integer(0, maxRepeatUnits(repeat, readLength));
    return repeatTract(rng, repeat, numUnits);
}

// The haplotype's bases in [from, from + length), with random bases where the read runs past its ends
inline std::string haplotypePiece(Rng& rng, const std::string& haplotype, int64_t from, int64_t length)
{
    const int64_t clippedFrom = std::max<int64_t>(0, std::min<int64_t>(from, haplotype.size()));
    const int64_t clippedTo = std::max<int64_t>(clippedFrom, std::min<int64_t>(from + length, haplotype.size()));
    const int64_t numMissingLeft = std::max<int64_t>(0, std::min<int64_t>(-from, length));
    const std::string left = rng.bases(numMissingLeft) + haplotype.substr(clippedFrom, clippedTo - clippedFrom);
    return left + rng.bases(length - static_cast<int64_t>(left.size()));
}

// The read with errors: per base, a deletion or an insertion of 1-3 bases before it at indelRate, and a random base in
// its place at substitutionRate; "A" if no base is left
inline std::string addReadErrors(Rng& rng, const std::string& read, double substitutionRate, double indelRate)
{
    std::string mutated;
    for (const char base : read)
    {
        if (rng.chance(indelRate))
        {
            if (rng.chance(0.5))
            {
                continue;
            }
            mutated += rng.bases(rng.integer(1, 3));
        }
        mutated += rng.chance(substitutionRate) ? rng.base() : base;
    }
    return mutated.empty() ? "A" : mutated;
}

// Makes the last 5 to maxLength bases of the read low-quality ones, which are lowercase
inline void lowerCaseReadEnd(Rng& rng, std::string& read, int64_t maxLength)
{
    const int64_t runLength = std::min<int64_t>(rng.integer(5, maxLength), read.size());
    for (size_t index = read.size() - runLength; index != read.size(); ++index)
    {
        read[index] = std::tolower(read[index]);
    }
}

// The read as alignment and reviewer sequence it: with errors, at times Ns, a low-quality end and scattered low-quality
// bases
inline std::string sequenceRead(Rng& rng, const std::string& read)
{
    const double substitutionRate = std::vector<double> { 0.0, 0.005, 0.02, 0.05 }[rng.integer(0, 3)];
    const double indelRate = rng.chance(0.3) ? 0.003 : 0.0;
    std::string sequenced = addReadErrors(rng, read, substitutionRate, indelRate);
    if (rng.chance(0.03))
    {
        const int64_t numNs = rng.integer(1, 10);
        for (int64_t index = 0; index < numNs; ++index)
        {
            sequenced[rng.integer(0, sequenced.size() - 1)] = 'N';
        }
    }
    if (rng.chance(0.3))
    {
        lowerCaseReadEnd(rng, sequenced, 60);
    }
    if (rng.chance(0.2))
    {
        for (char& base : sequenced)
        {
            if (rng.chance(0.02))
            {
                base = std::tolower(base);
            }
        }
    }
    return sequenced;
}
