#include "mcaat/cli/phage_curate_command.h"

#include <algorithm>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace test_support;

namespace {

int run(std::vector<std::string> arguments) {
    arguments.insert(arguments.begin(), "phage-curate");
    std::vector<char*> argv;
    for (auto& argument : arguments) argv.push_back(argument.data());
    CapturedOutput quiet;
    return run_phage_curate(static_cast<int>(argv.size()), argv.data());
}

}  // namespace

TEST(PhageCurateCommand, RequiresItsInputs) {
    EXPECT_THROW(run({}), std::runtime_error);
    EXPECT_THROW(run({"--arrays", "unused"}), std::runtime_error);
    EXPECT_THROW(run({"--arrays", "unused", "--graph", "unused", "--beam-width", "5x"}), std::runtime_error);
}

// F5 and F6 together: the command returned nothing, and with F5 alone wrong bases.
TEST(PhageCurateCommand, WritesRealPhageSequence) {
    CrisprLocus locus(700, 6, 600);
    const std::string phage = random_dna(801, 1500) + locus.spacers[2] + random_dna(802, 1500);
    auto reads = tile_reads(locus.sequence);
    const auto phage_reads = tile_reads(phage);
    reads.insert(reads.end(), phage_reads.begin(), phage_reads.end());
    TestGraph graph(reads);
    TempDir dir;
    write_file(dir.path("CRISPR_Arrays_1.txt"), array_file_text(locus.repeat, locus.spacers));

    ASSERT_EQ(run({"--arrays", dir.path(), "--graph", graph.folder(), "--output", dir.path("phage")}), 0);
    const std::vector<std::string> genomes = {phage, reverse_complement(phage), locus.sequence,
                                              reverse_complement(locus.sequence)};
    std::istringstream fasta(read_file(dir.path("phage/ContiguousPaths.fasta")));
    std::string line;
    int sequences = 0;
    while (std::getline(fasta, line)) {
        if (line.empty() || line[0] == '>') continue;
        ++sequences;
        EXPECT_GT(line.size(), 500u);
        // An excerpt may switch between phage and array inside the shared spacer, because
        // the graph cannot tell them apart there. Every k-mer must still be real.
        for (size_t i = 0; i + 23 <= line.size(); ++i) {
            const std::string kmer = line.substr(i, 23);
            const bool real = std::any_of(genomes.begin(), genomes.end(), [&](const std::string& genome) {
                return genome.find(kmer) != std::string::npos;
            });
            ASSERT_TRUE(real) << "position " << i;
        }
        EXPECT_NE(line.find(locus.spacers[2]), std::string::npos);
    }
    EXPECT_GE(sequences, 1);
}
