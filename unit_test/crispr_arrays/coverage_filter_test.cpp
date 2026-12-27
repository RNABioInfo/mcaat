#include "crispr_arrays/coverage_filter.h"

#include <gtest/gtest.h>

namespace mcaat {

TEST(CoverageFilter, RejectsNeighborsBeyondTheRatio) {
    EXPECT_FALSE(IsTooRare(1000, 2));
    EXPECT_TRUE(IsTooRare(1002, 2));
}

// Multiplicity 0 occurs in low-abundance mode and must not divide by zero.
TEST(CoverageFilter, RejectsMultiplicityZero) {
    EXPECT_TRUE(IsTooRare(0, 0));
    EXPECT_TRUE(IsTooRare(10, 0));
}

TEST(CoverageFilter, AcceptsMoreFrequentNeighbors) {
    EXPECT_FALSE(IsTooRare(1, 100000));
}

}  // namespace mcaat
