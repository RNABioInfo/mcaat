#include "mcaat/config/system_info.h"

#include <gtest/gtest.h>

TEST(SystemInfo, MemoryIsPlausibleInGb) {
    const double gigabytes = get_total_system_ram();
    EXPECT_GT(gigabytes, 0.1);
    EXPECT_LT(gigabytes, 1024.0 * 1024.0);
}
