//
// ExpansionHunter
// Copyright 2016-2021 Illumina, Inc.
// All rights reserved.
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

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "graphcore/Path.hh"

#include "reviewer/Aligns.hh"
#include "reviewer/LanePlot.hh"

namespace ehunter
{
namespace reviewer
{

/// Current binary format version stored in the high nibble of the header byte.
constexpr uint8_t kCompressedReadVizVersion = 1;

/// Header flag bits (low nibble of byte 0).
constexpr uint8_t kCompressedReadVizFlagDeflated = 0x01;
constexpr uint8_t kCompressedReadVizFlagCollapsedIdenticalPaths = 0x02;
constexpr uint8_t kCompressedReadVizFlagHasStrand = 0x04;
constexpr uint8_t kCompressedReadVizFlagHasConsensusEdits = 0x08;

/// Residual per-read edit operation types (stored in bits 7..5 of the op tag byte).
constexpr uint8_t kCompressedReadVizOpMismatch = 0;
constexpr uint8_t kCompressedReadVizOpDeletion = 1;
constexpr uint8_t kCompressedReadVizOpInsertion = 2;
constexpr uint8_t kCompressedReadVizOpSoftclip = 3;
constexpr uint8_t kCompressedReadVizOpRevert = 4;

struct VizNode
{
    bool isLoop = false;
    std::string seq;
};

struct VizPathRun
{
    uint32_t nodeId = 0;
    uint32_t count = 0;
};

struct VizConsensusMismatch
{
    int pos = 0;
    char base = 'N';
};

struct VizReadOp
{
    uint8_t type = kCompressedReadVizOpMismatch;
    int relPos = 0;
    int length = 0;
    std::string bases;
};

struct VizRead
{
    int start = 0;
    int end = 0;
    bool isReversed = false;
    bool isAmbiguous = false;
    bool isOfftarget = false;  // Read of an off-target in-repeat read pair (drawn in kOfftargetReadColor)
    std::vector<VizReadOp> ops;
    /// Query bases for matched positions whose haplotype reference base is not in {A, T, C, G} (e.g. IUPAC motifs or N).
    std::string iupacMatchBases;
};

struct VizPanel
{
    std::vector<VizPathRun> runs;
    std::vector<VizConsensusMismatch> consensusMismatches;
    std::vector<VizRead> reads;
};

struct DecodedReadViz
{
    uint8_t version = kCompressedReadVizVersion;
    uint8_t flags = 0;
    std::vector<VizNode> nodes;
    std::vector<VizPanel> panels;

    bool isCollapsedIdenticalPaths() const { return (flags & kCompressedReadVizFlagCollapsedIdenticalPaths) != 0; }
    bool hasStrand() const { return (flags & kCompressedReadVizFlagHasStrand) != 0; }
    bool hasConsensusEdits() const { return (flags & kCompressedReadVizFlagHasConsensusEdits) != 0; }
};

/// Encode post-REViewer clipped alignments into a compact, lossless URL-safe Base64 string (v1 format).
/// Returns std::nullopt if no reads remain after filtering flank-only reads and clipping to +/-50 bp flanks.
std::optional<std::string> encodeCompressedReadViz(
    std::vector<graphtools::Path> paths,
    const FragById& fragById,
    const FragAssignment& fragAssignment,
    const FragPathAlignsById& fragPathAlignsById);

/// Decode a v1 CompressedReadViz URL-safe Base64 string into its structured representation.
/// Throws std::runtime_error if the payload is malformed or has an unsupported version/flags.
DecodedReadViz decodeCompressedReadViz(const std::string& encoded);

/// Decode a v1 CompressedReadViz string directly into REViewer LanePlot structures for rendering or parity testing.
std::vector<LanePlot> decodeCompressedReadVizToLanePlots(const std::string& encoded);

/// URL-safe Base64 encode (no '=' padding).
std::string base64UrlEncode(const std::vector<uint8_t>& bytes);

/// URL-safe Base64 decode (accepts with or without '=' padding). Throws std::runtime_error on invalid input.
std::vector<uint8_t> base64UrlDecode(const std::string& encoded);

}  // namespace reviewer
}  // namespace ehunter
