#ifndef MCAAT_CAS_CAS_WORKFLOW_H_
#define MCAAT_CAS_CAS_WORKFLOW_H_

#include <cstdint>
#include <string>
#include <vector>

#include "sdbg/sdbg.h"

#include "cas/cas_types.h"
#include "cas/cassette_finder.h"
#include "cas/profile_library.h"
#include "cas/profile_sizes.h"
#include "cas/type_classifier.h"
#include "crispr_arrays/mapped_array.h"
#include "graph/graph_types.h"

namespace mcaat {

/// Cas gene detection for the arrays of a run. Owns the profiles, rules and limits
/// and starts a CassetteFinder on both sides of each array.
class CasWorkflow {
  public:
    /// Loads all profiles and the rules. The graph must outlive the workflow.
    CasWorkflow(const SDBG& sdbg, const std::string& profiles_dir,
                const std::string& rules_csv_path);
    CasWorkflow(const CasWorkflow&) = delete;             ///< members refer to each other
    CasWorkflow& operator=(const CasWorkflow&) = delete;  ///< members refer to each other

    /// Sets the parameters and limits to the preset values of the sensitivity mode. Switching it
    /// off restores the limits, but not the parameters.
    void ApplySensitivityMode(bool enabled = true);

    /// Cassettes around the repeats of the arrays, upstream first. Cassettes without genes and
    /// arrays without cassettes are left out.
    ArrayCassettes DetectAllCassettes(const std::vector<MappedArray>& arrays);

    /// Replaces the search parameters. The limits stay as they are.
    void SetOptions(const CasWorkflowOptions& options) { options_ = options; }

    /// Current search parameters.
    const CasWorkflowOptions& Options() const { return options_; }

    /// Sizes of all profiles, shortest first.
    const std::vector<ProfileSize>& ProfileSizes() const { return library_.Sizes(); }

  private:
    void ResetBlockedNodes() { blocked_nodes_.assign(sdbg_.size(), false); }
    void BlockNodes(const NodePath& nodes);
    std::vector<CasCassette> DetectAround(uint64_t first_node, uint64_t last_node);

    const SDBG& sdbg_;
    CasWorkflowOptions options_;
    CasSearchOptions search_options_;
    std::vector<bool> blocked_nodes_;  ///< repeat and spacer nodes, skipped by StartCodonFinder
    ProfileLibrary library_;
    TypeClassifier classifier_;
    CassetteFinder cassette_finder_;
};

}  // namespace mcaat

#endif  // MCAAT_CAS_CAS_WORKFLOW_H_
