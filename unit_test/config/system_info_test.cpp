#include "config/system_info.h"

#include <gtest/gtest.h>

namespace mcaat {

TEST(SystemInfo, MemoryIsPlausibleInGb) {
    const double gigabytes = TotalSystemRamGb();
    EXPECT_GT(gigabytes, 0.1);
    EXPECT_LT(gigabytes, 1024.0 * 1024.0);
}

}  // namespace mcaat
