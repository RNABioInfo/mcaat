#include "crispr_arrays/disjoint_set.h"

#include <gtest/gtest.h>

namespace mcaat {

TEST(DisjointSet, StartsWithSingleElements) {
    DisjointSet sets(3);
    EXPECT_NE(sets.Find(0), sets.Find(1));
    EXPECT_NE(sets.Find(1), sets.Find(2));
}

TEST(DisjointSet, UnitesTransitively) {
    DisjointSet sets(5);
    sets.Unite(0, 1);
    sets.Unite(3, 4);
    sets.Unite(1, 3);
    EXPECT_EQ(sets.Find(0), sets.Find(4));
    EXPECT_NE(sets.Find(0), sets.Find(2));
}

TEST(DisjointSet, UnitingTwiceChangesNothing) {
    DisjointSet sets(2);
    EXPECT_TRUE(sets.Unite(0, 1));
    const int root = sets.Find(0);
    EXPECT_FALSE(sets.Unite(1, 0));
    EXPECT_EQ(sets.Find(0), root);
}

}  // namespace mcaat
