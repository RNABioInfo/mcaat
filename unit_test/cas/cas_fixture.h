#ifndef MCAAT_CAS_CAS_FIXTURE_H_
#define MCAAT_CAS_CAS_FIXTURE_H_

#include <cstddef>
#include <string>
#include <vector>

#include "cas/cas_types.h"
#include "cas/cas_workflow.h"
#include "cas/gene_finder.h"
#include "cas/profile_library.h"
#include "cas/type_classifier.h"
#include "crispr_arrays/mapped_array.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

/// Runs the detection once and shares the result between the tests of all Cas files.
struct CasDetection {
    /// The result that all tests share.
    static const CasDetection& Instance() {
        static const CasDetection kDetection;
        return kDetection;
    }

    CasCassette upstream;      ///< the cassette in front of the array
    CasCassette downstream;    ///< the cassette behind the array
    size_t profile_count = 0;  ///< profiles that the workflow found

  private:
    CasDetection() {
        const test_support::CasLocus& locus = test_support::CasLocus::Instance();
        const test_support::CapturedOutput quiet;
        CasWorkflow workflow(locus.graph->Graph(), locus.ProfilesDir(), locus.RulesCsv());
        profile_count = workflow.ProfileSizes().size();
        // The array finder reports an array on both strands. A gene on the reverse strand is
        // found from the reverse complement of the array.
        for (const auto& [repeat, cassettes] :
             workflow.DetectAllCassettes({MapArray(false), MapArray(true)})) {
            for (const CasCassette& cassette : cassettes) {
                if (cassette.genes.empty()) continue;
                (repeat == locus.repeat ? downstream : upstream) = cassette;
            }
        }
    }

    /// The array of the locus, read on the forward or on the reverse strand.
    static MappedArray MapArray(bool reverse) {
        const test_support::CasLocus& locus = test_support::CasLocus::Instance();
        const auto orient = [&](const std::string& sequence) {
            return reverse ? test_support::ReverseComplement(sequence) : sequence;
        };
        MappedArray array;
        array.repeat_sequence = orient(locus.repeat);
        array.repeat_path = SequenceToNodePath(array.repeat_sequence, locus.graph->Graph());
        for (const std::string& spacer : locus.spacers) {
            array.spacer_node_paths.push_back(
                SequenceToNodePath(orient(spacer), locus.graph->Graph()));
        }
        return array;
    }
};

/// The parts of a search in the locus with the default parameters and limits.
struct CasSearchParts {
    /// References the parts, which must outlive it.
    CasSearchContext Context() const {
        return {test_support::CasLocus::Instance().graph->Graph(),
                library,
                classifier,
                options,
                search_options,
                nothing_blocked};
    }

    /// Profiles of the locus.
    const ProfileLibrary library{test_support::CasLocus::Instance().ProfilesDir()};

    /// Rules of the locus.
    const TypeClassifier classifier{library, test_support::CasLocus::Instance().RulesCsv()};

    const CasWorkflowOptions options;         ///< defaults
    const CasSearchOptions search_options;    ///< defaults
    const std::vector<bool> nothing_blocked;  ///< empty: every node may be used
};

}  // namespace mcaat

#endif  // MCAAT_CAS_CAS_FIXTURE_H_
