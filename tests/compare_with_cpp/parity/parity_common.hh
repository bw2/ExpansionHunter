// Code shared by the parity harnesses (parity/*/*.cpp), which are compiled with this directory on the include
// path (build_oracle_harness.sh). The Rust examples' Rng (crates/graphtools/src/test_support/rng.rs) mirrors the draws
// of Rng (splitmix64) draw for draw. Needs only the standard library; parity_dump.hh adds the dump-format helpers that
// need the oracle's headers.
#pragma once

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

// splitmix64
struct Rng
{
    uint64_t s;
    explicit Rng(uint64_t seed)
        : s(seed)
    {
    }
    uint64_t next()
    {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    // Uniform integer in [lo, hi]; an empty range is a harness bug
    int64_t integer(int64_t lo, int64_t hi)
    {
        if (hi < lo)
        {
            throw std::logic_error("empty range [" + std::to_string(lo) + ", " + std::to_string(hi) + "]");
        }
        return lo + static_cast<int64_t>(next() % static_cast<uint64_t>(hi - lo + 1));
    }
    int int32(int64_t lo, int64_t hi) { return static_cast<int>(integer(lo, hi)); }
    // Uniform in [0, 1), with 53 random bits
    double unif() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }
    bool chance(double probability) { return unif() < probability; }
    // True with probability percent / 100, drawn as an integer
    bool percent(int64_t percent) { return integer(1, 100) <= percent; }
    char pick(const std::string& alphabet) { return alphabet[integer(0, static_cast<int64_t>(alphabet.size()) - 1)]; }
    template <typename T> T pick(const std::vector<T>& values)
    {
        return values.at(static_cast<size_t>(integer(0, static_cast<int64_t>(values.size()) - 1)));
    }
    char base() { return "ACGT"[next() % 4]; }
    std::string bases(int64_t length)
    {
        std::string sequence;
        for (int64_t index = 0; index < length; ++index)
        {
            sequence += base();
        }
        return sequence;
    }
};

// The seed of case (or locus) number `index` of a run with seed `seed`
inline uint64_t caseSeed(uint64_t seed, uint64_t index) { return seed * 1000003ULL + index; }

// The sequence with each N, R and Y replaced by a random base it stands for
inline std::string expandIupac(Rng& rng, const std::string& sequence)
{
    std::string expanded = sequence;
    for (char& base : expanded)
    {
        if (base == 'N')
            base = rng.base();
        else if (base == 'R')
            base = rng.chance(0.5) ? 'A' : 'G';
        else if (base == 'Y')
            base = rng.chance(0.5) ? 'C' : 'T';
    }
    return expanded;
}

inline double powerOfTen(int64_t exponent) { return std::strtod(("1e" + std::to_string(exponent)).c_str(), nullptr); }

// The bits of a double as 16 hex digits, and back
inline std::string hexBits(double value)
{
    uint64_t bits;
    std::memcpy(&bits, &value, sizeof bits);
    char buffer[17];
    std::snprintf(buffer, sizeof buffer, "%016llx", static_cast<unsigned long long>(bits));
    return buffer;
}

inline double fromHexBits(const std::string& text)
{
    const uint64_t bits = std::stoull(text, nullptr, 16);
    double value;
    std::memcpy(&value, &bits, sizeof value);
    return value;
}

// The numbers (node ids, allele sizes, ...) separated by commas
template <typename T> std::string joinNumbers(const std::vector<T>& numbers)
{
    std::string encoding;
    for (size_t index = 0; index != numbers.size(); ++index)
    {
        encoding += (index ? "," : "") + std::to_string(numbers[index]);
    }
    return encoding;
}
