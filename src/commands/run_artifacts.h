#ifndef MCAAT_COMMANDS_RUN_ARTIFACTS_H_
#define MCAAT_COMMANDS_RUN_ARTIFACTS_H_

#include <filesystem>
#include <set>
#include <vector>

namespace mcaat {

/// Intermediate files and folders of one run. Register a path before creating it. RemoveCreated()
/// then deletes only what did not exist at that moment, so data from the user or from an earlier
/// run is safe.
class RunArtifacts {
  public:
    /// Creates a folder for intermediate files. In a folder that already exists, only
    /// entries added later belong to the run.
    void CreateDirectory(const std::filesystem::path& directory);

    /// Announces a file the run will write. A file that already exists is not registered.
    void TrackFile(const std::filesystem::path& file);

    /// Deletes everything this run created. Prints a warning for a path that cannot be deleted.
    void RemoveCreated();

  private:
    /// A folder that existed before the run, with the entries it had then.
    struct SharedDirectory {
        std::filesystem::path path;
        std::set<std::filesystem::path> existing_entries;
    };

    static void RemoveAddedEntries(const SharedDirectory& shared);

    std::vector<std::filesystem::path> created_;
    std::vector<SharedDirectory> shared_;
};

}  // namespace mcaat

#endif  // MCAAT_COMMANDS_RUN_ARTIFACTS_H_
