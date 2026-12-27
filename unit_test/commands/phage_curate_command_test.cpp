#include "commands/phage_curate_command.h"

#include <algorithm>
#include <gtest/gtest.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "graph/graph_types.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

int RunCommand(std::vector<std::string> arguments) {
    arguments.insert(arguments.begin(), "phage-curate");
    return RunQuietly(RunPhageCurate, std::move(arguments));
}

}  // namespace

TEST(PhageCurateCommand, RequiresItsInputs) {
    EXPECT_THROW(RunCommand({}), std::runtime_error);
    EXPECT_THROW(RunCommand({"--arrays", "unused"}), std::runtime_error);
    EXPECT_THROW(RunCommand({"--arrays", "unused", "--graph", "unused", "--beam-width", "5x"}),
                 std::runtime_error);
}

// F5 and F6 together: the command returned nothing, and with F5 alone wrong bases.
TEST(PhageCurateCommand, WritesRealPhageSequence) {
    const CrisprLocus locus(700, 6, 600);
    const std::string phage = RandomDna(801, 1500) + locus.spacers[2] + RandomDna(802, 1500);
    std::vector<std::string> reads = TileReads(locus.sequence);
    const std::vector<std::string> phage_reads = TileReads(phage);
    reads.insert(reads.end(), phage_reads.begin(), phage_reads.end());
    const TestGraph graph(reads);
    const TempDir dir;
    WriteFile(dir.Path("CRISPR_Arrays_1.txt"), ArrayFileText(locus.repeat, locus.spacers));

    ASSERT_EQ(RunCommand({"--arrays", dir.Path(), "--graph", graph.Folder(), "--output",
                          dir.Path("phage")}),
              0);
    const std::vector<std::string> genomes = {phage, ReverseComplement(phage), locus.sequence,
                                              ReverseComplement(locus.sequence)};
    std::istringstream fasta(ReadFile(dir.Path("phage/ContiguousPaths.fasta")));
    std::string line;
    int sequences = 0;
    while (std::getline(fasta, line)) {
        if (line.empty() || line[0] == '>') continue;
        ++sequences;
        EXPECT_GT(line.size(), 500u);
        // An excerpt may switch between phage and array inside the shared spacer, because
        // the graph cannot tell them apart there. Every k-mer must still be real.
        for (size_t i = 0; i + kKmerSize <= line.size(); ++i) {
            const std::string kmer = line.substr(i, kKmerSize);
            const bool real = std::any_of(
                genomes.begin(), genomes.end(),
                [&](const std::string& genome) { return genome.find(kmer) != std::string::npos; });
            ASSERT_TRUE(real) << "position " << i;
        }
        EXPECT_NE(line.find(locus.spacers[2]), std::string::npos);
    }
    EXPECT_GE(sequences, 1);
}

}  // namespace mcaat
