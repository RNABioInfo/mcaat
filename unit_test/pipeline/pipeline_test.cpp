#include "mcaat/pipeline/pipeline.h"

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace test_support;

TEST(Pipeline, StepsTurnReadsIntoArrays) {
    CrisprLocus locus(400, 6);
    TempDir dir;
    write_fasta(dir.path("reads.fa"), tile_reads(locus.sequence));
    Settings settings = valid_settings(dir.path("out"));
    settings.input_files = dir.path("reads.fa");
    CapturedOutput quiet;
    RunArtifacts artifacts;
    SDBG sdbg;
    step_prepare_output(settings, artifacts);
    step_build_graph(settings);
    step_load_graph(settings, sdbg);
    EXPECT_EQ(settings.sdbg, &sdbg);
    step_find_cycles(settings);
    step_post_process(settings);
    EXPECT_FALSE(step_build_filtered_arrays(settings, sdbg).empty());
    step_cleanup(artifacts);
    EXPECT_TRUE(fs::exists(dir.path("out/CRISPR_Arrays_1.txt")));
    EXPECT_FALSE(fs::exists(dir.path("out/graph")));
    EXPECT_FALSE(fs::exists(dir.path("out/cycles.txt")));
}

// F3: with --graph no graph folder belongs to the run.
TEST(Pipeline, DoesNotRegisterAGraphGivenByTheUser) {
    TempDir dir;
    write_file(dir.path("out/graph/graph.sdbg_info"), "user data");
    Settings settings = valid_settings(dir.path("out"));
    settings.graph_input = dir.path("out/graph");
    CapturedOutput quiet;
    RunArtifacts artifacts;
    step_prepare_output(settings, artifacts);
    step_cleanup(artifacts);
    EXPECT_EQ(read_file(dir.path("out/graph/graph.sdbg_info")), "user data");
}
