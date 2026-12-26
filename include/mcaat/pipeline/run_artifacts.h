#ifndef MCAAT_PIPELINE_RUN_ARTIFACTS_H_
#define MCAAT_PIPELINE_RUN_ARTIFACTS_H_

#include <filesystem>
#include <set>
#include <vector>

/**
 * Intermediate files and folders of one run.
 *
 * Register a path before creating it. remove_created() then deletes only what did
 * not exist at that moment, so data from the user or from an earlier run is safe.
 */
class RunArtifacts {
public:
    /// Create a folder for intermediate files. In a folder that already exists, only
    /// entries added later belong to the run.
    void create_directory(const std::filesystem::path& directory);

    /// Announce a file the run will write. A file that already exists is not registered.
    void track_file(const std::filesystem::path& file);

    /// Delete everything this run created. Prints a warning for a path that cannot be deleted.
    void remove_created();

private:
    struct SharedDirectory {
        std::filesystem::path path;
        std::set<std::filesystem::path> existing_entries;
    };
    std::vector<std::filesystem::path> created_;
    std::vector<SharedDirectory> shared_;
};

#endif  // MCAAT_PIPELINE_RUN_ARTIFACTS_H_
