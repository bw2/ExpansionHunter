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

#include "io/StringUtils.hh"

#include "gtest/gtest.h"

TEST(AddCommasAtThousands, NonNegativeNumbers_GroupedByThousands)
{
    EXPECT_EQ("0", add_commas_at_thousands(0));
    EXPECT_EQ("999", add_commas_at_thousands(999));
    EXPECT_EQ("1,000", add_commas_at_thousands(1000));
    EXPECT_EQ("123,456", add_commas_at_thousands(123456L));
    EXPECT_EQ("1,234,567", add_commas_at_thousands(1234567UL));
}

TEST(AddCommasAtThousands, NegativeNumbers_NoCommaAfterMinusSign)
{
    EXPECT_EQ("-1", add_commas_at_thousands(-1));
    EXPECT_EQ("-100", add_commas_at_thousands(-100));
    EXPECT_EQ("-100,000", add_commas_at_thousands(-100000L));
    EXPECT_EQ("-1,234,567", add_commas_at_thousands(-1234567));
}
