//
// Expansion Hunter
// Copyright 2016-2019 Illumina, Inc.
// All rights reserved.
//
// Author: Egor Dolzhenko <edolzhenko@illumina.com>,
//         Mitch Bekritsky <mbekritsky@illumina.com>, Richard Shaw
// Concept: Michael Eberle <meberle@illumina.com>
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

#include <string>

namespace ehunter
{

// Release version, reported in the output JSON ("ProgramVersion") and in the startup line with the build's commit.
const std::string kVersionNumber = "6.0.0";
const std::string kProgramVersion
    = "ExpansionHunter-bw2 v" + kVersionNumber + " (" GIT_COMMIT_DATE ", " GIT_COMMIT_SHA ")";

// Source repository and short git commit SHA, reported in the output JSON ("Source"/"Version").
const std::string kSourceUrl = "github.com/bw2/ExpansionHunter";
const std::string kCommitSha = GIT_COMMIT_SHA;

}
