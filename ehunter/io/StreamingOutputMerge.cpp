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

#include "io/StreamingOutputMerge.hh"

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

extern "C"
{
#include "htslib/bgzf.h"
}

namespace ehunter
{

namespace
{

// Sink writing through one htslib BGZF handle: multi-threaded BGZF (RFC 1952 gzip-compatible) blocks when
// finalPath ends in "gz", and plain uncompressed bytes (mode "wu") otherwise.
class MergedOutputSink
{
public:
    MergedOutputSink(const std::string& finalPath, int compressionThreads)
        : finalPath_(finalPath)
    {
        const bool isGzip = finalPath.size() > 2 && finalPath.substr(finalPath.size() - 2) == "gz";
        bgzf_ = bgzf_open(finalPath.c_str(), isGzip ? "w" : "wu");
        if (!bgzf_)
        {
            throw std::runtime_error("Failed to open file: " + finalPath);
        }
        const int threads = std::min(std::max(1, compressionThreads), 12);
        if (isGzip && threads > 1 && bgzf_mt(bgzf_, threads, 256) != 0)
        {
            bgzf_close(bgzf_);
            bgzf_ = nullptr;
            throw std::runtime_error("Failed to initialize BGZF thread pool for: " + finalPath);
        }
    }

    ~MergedOutputSink()
    {
        if (bgzf_)
        {
            bgzf_close(bgzf_);
            bgzf_ = nullptr;
        }
    }

    void write(const char* data, std::size_t len)
    {
        if (len == 0)
        {
            return;
        }
        const ssize_t written = bgzf_write(bgzf_, data, len);
        if (written < 0 || static_cast<std::size_t>(written) != len)
        {
            throw std::runtime_error("Failed to write " + finalPath_ + " (" + std::strerror(errno) + ")");
        }
    }

    void write(const std::string& s) { write(s.data(), s.size()); }

    void close()
    {
        if (bgzf_)
        {
            const int rc = bgzf_close(bgzf_);
            bgzf_ = nullptr;
            if (rc != 0)
            {
                throw std::runtime_error("Failed to write " + finalPath_ + " (" + std::strerror(errno) + ")");
            }
        }
    }

private:
    std::string finalPath_;
    BGZF* bgzf_ = nullptr;
};

// Read the first `count` bytes of an already-open file, from its current position.
std::string readBytes(std::ifstream& inFile, std::size_t count)
{
    std::string buffer(count, '\0');
    inFile.read(&buffer[0], static_cast<std::streamsize>(count));
    buffer.resize(static_cast<std::size_t>(inFile.gcount()));
    inFile.clear();
    return buffer;
}

// Copy bytes [begin, end) of `inFile` (opened from `path`) to `sink` in bounded chunks, so a multi-gigabyte region
// file never has to be held in memory at once. Throws if the file can't be read to `end`, since the caller deletes the
// region files and the resume checkpoint once the merge returns.
void copyRange(
    std::ifstream& inFile, const std::string& path, std::streamoff begin, std::streamoff end, MergedOutputSink& sink)
{
    const std::size_t kChunkSize = 1 << 20;
    std::vector<char> chunk(kChunkSize);
    inFile.clear();
    inFile.seekg(begin);
    std::streamoff remaining = end - begin;
    while (remaining > 0)
    {
        const std::streamsize wanted
            = static_cast<std::streamsize>(std::min<std::streamoff>(remaining, static_cast<std::streamoff>(kChunkSize)));
        inFile.read(chunk.data(), wanted);
        const std::streamsize got = inFile.gcount();
        if (got <= 0)
        {
            throw std::runtime_error("Failed to read " + std::to_string(remaining) + " more bytes from " + path);
        }
        sink.write(chunk.data(), static_cast<std::size_t>(got));
        remaining -= got;
    }
}

}  // namespace

void mergeRegionVcfFiles(
    const std::string& finalPath, const std::vector<std::string>& regionTempPaths, int compressionThreads)
{
    MergedOutputSink sink(finalPath, compressionThreads);

    for (size_t fileIndex = 0; fileIndex != regionTempPaths.size(); ++fileIndex)
    {
        std::ifstream inFile(regionTempPaths[fileIndex], std::ios::in | std::ios::binary);
        if (!inFile)
        {
            throw std::runtime_error("Failed to open file: " + regionTempPaths[fileIndex]);
        }

        inFile.seekg(0, std::ios::end);
        const std::streamoff fileSize = inFile.tellg();
        inFile.seekg(0);

        if (fileIndex == 0)
        {
            // First file contributes its header and all data lines verbatim in 1 MB chunks.
            copyRange(inFile, regionTempPaths[fileIndex], 0, fileSize, sink);
            continue;
        }

        // Subsequent files: skip leading '#' header lines, then bulk-copy all data lines in 1 MB chunks.
        std::streamoff bodyStart = fileSize;
        std::string line;
        while (true)
        {
            const std::streamoff linePos = inFile.tellg();
            if (!std::getline(inFile, line))
            {
                break;
            }
            if (line.empty() || line.front() != '#')
            {
                bodyStart = linePos;
                break;
            }
        }
        if (bodyStart < fileSize)
        {
            copyRange(inFile, regionTempPaths[fileIndex], bodyStart, fileSize, sink);
        }
    }

    sink.close();
}

void mergeRegionJsonFiles(
    const std::string& finalPath, const std::vector<std::string>& regionTempPaths, const std::string& runInfoJson,
    const std::string& runStatsJson, int compressionThreads)
{
    // This merge depends on IterativeJsonWriter's exact wrapper format (single source of truth:
    // io/IterativeJsonWriter.cpp). Each region file (written without RunInfo) is:
    //     "{\n  \"SampleParameters\": <json>,\n  \"LocusResults\": {" + <body> + "\n  },\n  \"RunStats\": <json>\n}\n"
    // where <body> is the raw record text (records separated by ", "; empty for a region with no
    // records). We keep region 0's prefix (SampleParameters is identical across regions) with the
    // caller-supplied runInfoJson inserted before LocusResults, join the non-empty bodies with ", ", discard
    // every region's own RunStats (each reflects only that region worker's local start/finish time, not the
    // true run-wide completion), and append the caller-supplied runStatsJson instead.
    static const std::string kBodyStartMarker = "\"LocusResults\": {";
    static const std::string kBodyEndMarker = "\n  },\n  \"RunStats\"";

    MergedOutputSink sink(finalPath, compressionThreads);

    // The header and the footer sit at known ends of the file, so each region file is located by reading
    // only those two ends and then streamed through in chunks. A region file holds a whole contig's records,
    // which can run to gigabytes, so it must never be slurped into memory. The header (SampleParameters, whose
    // SampleId is at most 10,000 characters) and the footer (RunStats) are small, so one window at each end
    // holds them.
    const std::streamoff kMarkerWindow = 64 * 1024;

    bool wroteAnyBody = false;
    for (size_t fileIndex = 0; fileIndex != regionTempPaths.size(); ++fileIndex)
    {
        const std::string& path = regionTempPaths[fileIndex];
        std::ifstream inFile(path, std::ios::in | std::ios::binary);
        if (!inFile)
        {
            throw std::runtime_error("Failed to open file: " + path);
        }
        inFile.seekg(0, std::ios::end);
        const std::streamoff fileSize = inFile.tellg();
        inFile.seekg(0);

        const std::string header = readBytes(inFile, static_cast<std::size_t>(std::min(fileSize, kMarkerWindow)));
        const size_t markerPos = header.find(kBodyStartMarker);
        if (markerPos == std::string::npos)
        {
            throw std::runtime_error("Missing \"LocusResults\" marker in file: " + path);
        }
        const std::streamoff bodyStart = static_cast<std::streamoff>(markerPos + kBodyStartMarker.size());

        const std::streamoff footerStart = std::max(bodyStart, fileSize - kMarkerWindow);
        inFile.clear();
        inFile.seekg(footerStart);
        const std::string footer = readBytes(inFile, static_cast<std::size_t>(fileSize - footerStart));
        const size_t footerMarkerPos = footer.rfind(kBodyEndMarker);
        if (footerMarkerPos == std::string::npos)
        {
            throw std::runtime_error("Missing closing markers in file: " + path);
        }
        const std::streamoff bodyEnd = footerStart + static_cast<std::streamoff>(footerMarkerPos);

        // Region 0's prefix (everything before the body-start marker) is canonical; the run's RunInfo goes
        // between it and the marker.
        if (fileIndex == 0)
        {
            sink.write(header.data(), markerPos);
            sink.write("\"RunInfo\": ");
            sink.write(runInfoJson);
            sink.write(",\n  ");
            sink.write(kBodyStartMarker);
        }

        if (bodyEnd > bodyStart)
        {
            if (wroteAnyBody)
            {
                sink.write(", ");
            }
            copyRange(inFile, path, bodyStart, bodyEnd, sink);
            wroteAnyBody = true;
        }
    }

    sink.write("\n  },\n  \"RunStats\": ");
    sink.write(runStatsJson);
    sink.write("\n}\n");

    sink.close();
}

}
