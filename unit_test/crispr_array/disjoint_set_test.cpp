#include "mcaat/crispr_array/disjoint_set.h"

#include <gtest/gtest.h>

TEST(DisjointSet, StartsWithSingleElements) {
    DisjointSet sets(3);
    EXPECT_NE(sets.find(0), sets.find(1));
    EXPECT_NE(sets.find(1), sets.find(2));
}

TEST(DisjointSet, UnitesTransitively) {
    DisjointSet sets(5);
    sets.unite(0, 1);
    sets.unite(3, 4);
    sets.unite(1, 3);
    EXPECT_EQ(sets.find(0), sets.find(4));
    EXPECT_NE(sets.find(0), sets.find(2));
}

TEST(DisjointSet, UnitingTwiceChangesNothing) {
    DisjointSet sets(2);
    sets.unite(0, 1);
    const int root = sets.find(0);
    sets.unite(1, 0);
    EXPECT_EQ(sets.find(0), root);
}
