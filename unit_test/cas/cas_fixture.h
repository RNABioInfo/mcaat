#ifndef MCAAT_UNIT_TEST_CAS_FIXTURE_H_
#define MCAAT_UNIT_TEST_CAS_FIXTURE_H_

#include <memory>
#include <vector>

#include <gtest/gtest.h>

#include "mcaat/cas/cas_workflow.h"
#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

/// Runs the detection once and shares the result between the tests of all Cas files.
struct CasDetection {
    static const CasDetection& instance() {
        static const CasDetection detection;
        return detection;
    }
    CasCassette upstream;
    CasCassette downstream;
    size_t profile_count = 0;

private:
    CasDetection() {
        auto& locus = test_support::CasLocus::instance();
        test_support::CapturedOutput quiet;
        CasWorkflow workflow(locus.graph->graph(), locus.profiles_dir(), locus.rules_csv());
        profile_count = workflow.GetProfiles().size();
        // The array finder reports an array on both strands. A gene on the reverse strand is
        // found from the reverse complement of the array.
        const auto make_array = [&](bool reverse) {
            const auto orient = [&](const std::string& s) { return reverse ? test_support::reverse_complement(s) : s; };
            CRISPRPostProcessor::FilteredArray array;
            array.repeat_sequence = orient(locus.repeat);
            array.repeat_path = SequenceToNodePath(array.repeat_sequence, locus.graph->graph());
            for (const auto& spacer : locus.spacers)
                array.spacer_node_paths.push_back(SequenceToNodePath(orient(spacer), locus.graph->graph()));
            return array;
        };
        for (const auto& result : workflow.DetectAllCassettesFromFiltered({make_array(false), make_array(true)}))
            for (const auto& cassette : result.second)
                if (!cassette.genes.empty()) (result.first == locus.repeat ? downstream : upstream) = cassette;
    }
};

#endif  // MCAAT_UNIT_TEST_CAS_FIXTURE_H_
