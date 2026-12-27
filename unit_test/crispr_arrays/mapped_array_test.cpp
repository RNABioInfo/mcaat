#include "crispr_arrays/mapped_array.h"

#include <gtest/gtest.h>

namespace mcaat {

TEST(MappedArray, StartsEmpty) {
    const MappedArray array;
    EXPECT_TRUE(array.repeat_sequence.empty());
    EXPECT_TRUE(array.repeat_path.empty());
    EXPECT_TRUE(array.spacer_node_paths.empty());
}

}  // namespace mcaat
