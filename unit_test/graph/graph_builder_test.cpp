#include "graph/graph_builder.h"

#include <cstdlib>
#include <gtest/gtest.h>
#include <string>
#include <vector>

#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(GraphBuilder, GraphContainsEveryKmerOfBothStrands) {
    const std::string genome = RandomDna(6, 500);
    TestGraph graph(TileReads(genome));
    EXPECT_EQ(graph.Graph().k(), 23u);
    // The last k-mer of a strand has no successor, so it is not an edge of the graph.
    const std::string inner = genome.substr(10, 460);
    EXPECT_EQ(SequenceToNodePath(inner, graph.Graph()).size(), inner.size() - (kKmerSize - 1));
    EXPECT_EQ(SequenceToNodePath(ReverseComplement(inner), graph.Graph()).size(),
              inner.size() - (kKmerSize - 1));
}

// F1: the graph itself must not depend on the thread count.
TEST(GraphBuilder, GraphIsTheSameForEveryThreadCount) {
    const std::vector<std::string> reads = TileReads(RandomDna(7, 1500));
    TestGraph one(reads, 1);
    TestGraph four(reads, 4);
    ASSERT_EQ(one.Graph().size(), four.Graph().size());
    for (uint64_t node = 0; node < one.Graph().size(); ++node) {
        ASSERT_EQ(one.Graph().EdgeMultiplicity(node), four.Graph().EdgeMultiplicity(node));
        ASSERT_EQ(one.Graph().GetW(node), four.Graph().GetW(node));
    }
}

TEST(GraphBuilder, ShowsTheMegahitLogOnRequest) {
    const std::vector<std::string> reads = TileReads(RandomDna(8, 300));
    const char* const previous = std::getenv("MCAAT_SHOW_MEGAHIT_LOG");
    const std::string saved = previous == nullptr ? "" : previous;

    unsetenv("MCAAT_SHOW_MEGAHIT_LOG");
    testing::internal::CaptureStderr();
    {
        const TestGraph graph(reads);
    }
    EXPECT_EQ(testing::internal::GetCapturedStderr(), "");

    setenv("MCAAT_SHOW_MEGAHIT_LOG", "1", 1);
    testing::internal::CaptureStderr();
    {
        const TestGraph graph(reads);
    }
    EXPECT_NE(testing::internal::GetCapturedStderr(), "");

    if (previous == nullptr) {
        unsetenv("MCAAT_SHOW_MEGAHIT_LOG");
    } else {
        setenv("MCAAT_SHOW_MEGAHIT_LOG", saved.c_str(), 1);
    }
}

// F9: MEGAHIT takes --host_mem in bytes, so it read "2.000000" as two bytes.
TEST(GraphBuilder, PassesMemoryLimitInBytes) {
    Settings settings = ValidSettings("out");
    settings.ram = 2.0;
    settings.threads = 3;
    const Read2SdbgOption options = MakeRead2SdbgOptions(settings);
    EXPECT_EQ(options.host_mem, 2147483648.0);
    EXPECT_EQ(options.n_threads, 3);
}

}  // namespace mcaat
