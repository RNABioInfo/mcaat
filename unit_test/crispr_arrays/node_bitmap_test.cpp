#include "crispr_arrays/node_bitmap.h"

#include <gtest/gtest.h>

namespace mcaat {

TEST(NodeBitmap, StoresNodesAcrossWords) {
    NodeBitmap bitmap(130);
    for (const uint64_t node : {0, 63, 64, 129}) {
        EXPECT_TRUE(bitmap.Insert(node)) << node;
    }
    EXPECT_FALSE(bitmap.Insert(64));
    EXPECT_TRUE(bitmap.Contains(129));
    EXPECT_FALSE(bitmap.Contains(1));
}

TEST(NodeBitmap, ClearRemovesAllNodes) {
    NodeBitmap bitmap(200);
    bitmap.Insert(5);
    bitmap.Insert(199);
    bitmap.Clear();
    EXPECT_FALSE(bitmap.Contains(5));
    EXPECT_FALSE(bitmap.Contains(199));
    EXPECT_TRUE(bitmap.Insert(5));
}

TEST(NodeBitmap, RoundsUpToWholeWords) {
    EXPECT_EQ(NodeBitmap::WordCount(0), 0u);
    EXPECT_EQ(NodeBitmap::WordCount(64), 1u);
    EXPECT_EQ(NodeBitmap::WordCount(65), 2u);
}

}  // namespace mcaat
