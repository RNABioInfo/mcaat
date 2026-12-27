#include "crispr_arrays/crispr_array.h"

#include <gtest/gtest.h>

namespace mcaat {

TEST(CrisprArray, StartsEmpty) {
    const CrisprArray array;
    EXPECT_TRUE(array.consensus.empty());
    EXPECT_TRUE(array.observed_repeat.empty());
    EXPECT_TRUE(array.spacers.empty());
}

}  // namespace mcaat
