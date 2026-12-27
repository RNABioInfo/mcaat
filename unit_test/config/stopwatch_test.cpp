#include "config/stopwatch.h"

#include <gtest/gtest.h>
#include <sstream>

namespace mcaat {

TEST(Stopwatch, PrintsOneDecimal) {
    std::ostringstream text;
    text << Stopwatch();
    EXPECT_EQ(text.str(), "0.0");
}

TEST(Stopwatch, NeverRunsBackwards) {
    const Stopwatch stopwatch;
    const double first = stopwatch.Seconds();
    EXPECT_GE(first, 0.0);
    EXPECT_GE(stopwatch.Seconds(), first);
}

}  // namespace mcaat
