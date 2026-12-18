//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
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

#include "core/HtsHelpers.hh"

#include <string>

#include <boost/filesystem.hpp>

#include "gtest/gtest.h"

using namespace ehunter;
namespace fs = boost::filesystem;

TEST(OpenHtsIndexTest, FindsACsiIndexUnderEitherName)
{
    const fs::path directory = fs::temp_directory_path() / fs::unique_path("HtsHelpersTest_%%%%%%%%");
    fs::create_directories(directory);
    const std::string bamPath = (directory / "reads.bam").string();
    fs::copy_file(fs::path(EH_TEST_DATA_DIR) / "parallel_processing_fixtures" / "reads.bam", bamPath);

    for (const std::string& indexPath : { bamPath + ".csi", (directory / "reads.csi").string() })
    {
        // A positive min_shift makes a CSI index
        ASSERT_EQ(sam_index_build2(bamPath.c_str(), indexPath.c_str(), 14), 0);
        htsFile* file = hts_open(bamPath.c_str(), "r");
        hts_idx_t* index = htshelpers::openHtsIndex(file, bamPath, "");

        ASSERT_NE(index, nullptr) << indexPath;
        EXPECT_EQ(hts_idx_fmt(index), HTS_FMT_CSI);
        hts_idx_destroy(index);
        hts_close(file);
        fs::remove(indexPath);
    }
    fs::remove_all(directory);
}
