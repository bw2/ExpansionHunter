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

#include "gtest/gtest.h"

#include "io/CatalogLoading.hh"

using Json = nlohmann::json;

using namespace ehunter;


// Tests for decodePlotThresholdAppliedTo

TEST(DecodePlotThresholdAppliedTo, ShortAllele_ReturnsKShortAllele)
{
    EXPECT_EQ(PlotThresholdAppliedTo::kShortAllele, decodePlotThresholdAppliedTo("ShortAllele"));
}

TEST(DecodePlotThresholdAppliedTo, LongAllele_ReturnsKLongAllele)
{
    EXPECT_EQ(PlotThresholdAppliedTo::kLongAllele, decodePlotThresholdAppliedTo("LongAllele"));
}

TEST(DecodePlotThresholdAppliedTo, InvalidValue_Throws)
{
    EXPECT_THROW(decodePlotThresholdAppliedTo("InvalidAllele"), std::logic_error);
    EXPECT_THROW(decodePlotThresholdAppliedTo("shortallele"), std::logic_error);
    EXPECT_THROW(decodePlotThresholdAppliedTo(""), std::logic_error);
}


// Tests for decodePlotThresholdComparisonOp

TEST(DecodePlotThresholdComparisonOp, LessThan_ReturnsKLessThan)
{
    EXPECT_EQ(PlotThresholdComparisonOp::kLessThan, decodePlotThresholdComparisonOp("<"));
}

TEST(DecodePlotThresholdComparisonOp, LessThanOrEqual_ReturnsKLessThanOrEqual)
{
    EXPECT_EQ(PlotThresholdComparisonOp::kLessThanOrEqual, decodePlotThresholdComparisonOp("<="));
}

TEST(DecodePlotThresholdComparisonOp, Equal_ReturnsKEqual)
{
    EXPECT_EQ(PlotThresholdComparisonOp::kEqual, decodePlotThresholdComparisonOp("="));
    EXPECT_EQ(PlotThresholdComparisonOp::kEqual, decodePlotThresholdComparisonOp("=="));
}

TEST(DecodePlotThresholdComparisonOp, NotEqual_ReturnsKNotEqual)
{
    EXPECT_EQ(PlotThresholdComparisonOp::kNotEqual, decodePlotThresholdComparisonOp("!="));
    EXPECT_EQ(PlotThresholdComparisonOp::kNotEqual, decodePlotThresholdComparisonOp("<>"));
}

TEST(DecodePlotThresholdComparisonOp, GreaterThanOrEqual_ReturnsKGreaterThanOrEqual)
{
    EXPECT_EQ(PlotThresholdComparisonOp::kGreaterThanOrEqual, decodePlotThresholdComparisonOp(">="));
}

TEST(DecodePlotThresholdComparisonOp, GreaterThan_ReturnsKGreaterThan)
{
    EXPECT_EQ(PlotThresholdComparisonOp::kGreaterThan, decodePlotThresholdComparisonOp(">"));
}

TEST(DecodePlotThresholdComparisonOp, InvalidValue_Throws)
{
    EXPECT_THROW(decodePlotThresholdComparisonOp("invalid"), std::logic_error);
    EXPECT_THROW(decodePlotThresholdComparisonOp(""), std::logic_error);
    EXPECT_THROW(decodePlotThresholdComparisonOp("<<"), std::logic_error);
}


// Tests for decodePlotReadVisualization

TEST(DecodePlotReadVisualization, SingleCondition_ParsedCorrectly)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": [
            {"If": "LongAllele", "Is": ">=", "Threshold": 100}
        ]
    })");

    auto conditions = decodePlotReadVisualization(locusJson);

    ASSERT_EQ(1, conditions.size());
    EXPECT_EQ(PlotThresholdAppliedTo::kLongAllele, conditions[0].appliedTo);
    EXPECT_EQ(PlotThresholdComparisonOp::kGreaterThanOrEqual, conditions[0].op);
    EXPECT_EQ(100, conditions[0].threshold);
}

TEST(DecodePlotReadVisualization, MultipleConditions_ParsedCorrectly)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": [
            {"If": "ShortAllele", "Is": "<", "Threshold": 10},
            {"If": "LongAllele", "Is": ">", "Threshold": 50}
        ]
    })");

    auto conditions = decodePlotReadVisualization(locusJson);

    ASSERT_EQ(2, conditions.size());

    EXPECT_EQ(PlotThresholdAppliedTo::kShortAllele, conditions[0].appliedTo);
    EXPECT_EQ(PlotThresholdComparisonOp::kLessThan, conditions[0].op);
    EXPECT_EQ(10, conditions[0].threshold);

    EXPECT_EQ(PlotThresholdAppliedTo::kLongAllele, conditions[1].appliedTo);
    EXPECT_EQ(PlotThresholdComparisonOp::kGreaterThan, conditions[1].op);
    EXPECT_EQ(50, conditions[1].threshold);
}

TEST(DecodePlotReadVisualization, MissingIfField_Throws)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": [
            {"Is": ">=", "Threshold": 100}
        ]
    })");

    EXPECT_THROW(decodePlotReadVisualization(locusJson), std::logic_error);
}

TEST(DecodePlotReadVisualization, MissingIsField_Throws)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": [
            {"If": "LongAllele", "Threshold": 100}
        ]
    })");

    EXPECT_THROW(decodePlotReadVisualization(locusJson), std::logic_error);
}

TEST(DecodePlotReadVisualization, MissingThresholdField_Throws)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": [
            {"If": "LongAllele", "Is": ">="}
        ]
    })");

    EXPECT_THROW(decodePlotReadVisualization(locusJson), std::logic_error);
}

TEST(DecodePlotReadVisualization, NotAnArray_Throws)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": {"If": "LongAllele", "Is": ">=", "Threshold": 100}
    })");

    EXPECT_THROW(decodePlotReadVisualization(locusJson), std::logic_error);
}

TEST(DecodePlotReadVisualization, ArrayElementNotObject_Throws)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": [
            "not an object"
        ]
    })");

    EXPECT_THROW(decodePlotReadVisualization(locusJson), std::logic_error);
}

TEST(DecodePlotReadVisualization, NoPlotReadVisualizationField_ReturnsEmpty)
{
    Json locusJson = Json::parse(R"({
        "LocusId": "TestLocus"
    })");

    auto conditions = decodePlotReadVisualization(locusJson);

    EXPECT_TRUE(conditions.empty());
}

TEST(DecodePlotReadVisualization, EmptyArray_ReturnsEmpty)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": []
    })");

    auto conditions = decodePlotReadVisualization(locusJson);

    EXPECT_TRUE(conditions.empty());
}

TEST(DecodePlotReadVisualization, AllComparisonOperators_ParsedCorrectly)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": [
            {"If": "ShortAllele", "Is": "<", "Threshold": 1},
            {"If": "ShortAllele", "Is": "<=", "Threshold": 2},
            {"If": "ShortAllele", "Is": "=", "Threshold": 3},
            {"If": "ShortAllele", "Is": "==", "Threshold": 4},
            {"If": "ShortAllele", "Is": "!=", "Threshold": 5},
            {"If": "ShortAllele", "Is": "<>", "Threshold": 6},
            {"If": "ShortAllele", "Is": ">=", "Threshold": 7},
            {"If": "ShortAllele", "Is": ">", "Threshold": 8}
        ]
    })");

    auto conditions = decodePlotReadVisualization(locusJson);

    ASSERT_EQ(8, conditions.size());
    EXPECT_EQ(PlotThresholdComparisonOp::kLessThan, conditions[0].op);
    EXPECT_EQ(PlotThresholdComparisonOp::kLessThanOrEqual, conditions[1].op);
    EXPECT_EQ(PlotThresholdComparisonOp::kEqual, conditions[2].op);
    EXPECT_EQ(PlotThresholdComparisonOp::kEqual, conditions[3].op);
    EXPECT_EQ(PlotThresholdComparisonOp::kNotEqual, conditions[4].op);
    EXPECT_EQ(PlotThresholdComparisonOp::kNotEqual, conditions[5].op);
    EXPECT_EQ(PlotThresholdComparisonOp::kGreaterThanOrEqual, conditions[6].op);
    EXPECT_EQ(PlotThresholdComparisonOp::kGreaterThan, conditions[7].op);
}

TEST(DecodePlotReadVisualization, InvalidAppliedTo_Throws)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": [
            {"If": "InvalidAllele", "Is": ">=", "Threshold": 100}
        ]
    })");

    EXPECT_THROW(decodePlotReadVisualization(locusJson), std::logic_error);
}

TEST(DecodePlotReadVisualization, InvalidComparisonOp_Throws)
{
    Json locusJson = Json::parse(R"({
        "PlotReadVisualization": [
            {"If": "LongAllele", "Is": "invalid", "Threshold": 100}
        ]
    })");

    EXPECT_THROW(decodePlotReadVisualization(locusJson), std::logic_error);
}
