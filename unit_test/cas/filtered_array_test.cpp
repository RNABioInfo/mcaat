#include "mcaat/cas/filtered_array.h"

#include <gtest/gtest.h>

TEST(FilteredArray, StartsEmpty) {
    const CRISPRPostProcessor::FilteredArray array;
    EXPECT_TRUE(array.repeat_sequence.empty());
    EXPECT_TRUE(array.repeat_path.empty());
    EXPECT_TRUE(array.spacer_node_paths.empty());
}
