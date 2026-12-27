#include "commands/run_artifacts.h"

#include <filesystem>
#include <iostream>
#include <system_error>
#include <utility>

namespace mcaat {

namespace fs = std::filesystem;

namespace {

void RemovePath(const fs::path& path) {
    std::error_code error;
    fs::remove_all(path, error);
    if (error) {
        std::cerr << "  Warning: could not remove " << path << ": " << error.message() << "\n";
    }
}

}  // namespace

void RunArtifacts::CreateDirectory(const fs::path& directory) {
    if (fs::exists(directory)) {
        SharedDirectory shared{directory, {}};
        for (const fs::directory_entry& entry : fs::directory_iterator(directory)) {
            shared.existing_entries.insert(entry.path());
        }
        shared_.push_back(std::move(shared));
        return;
    }
    fs::create_directories(directory);
    created_.push_back(directory);
}

void RunArtifacts::TrackFile(const fs::path& file) {
    if (!fs::exists(file)) created_.push_back(file);
}

void RunArtifacts::RemoveCreated() {
    for (const fs::path& path : created_) {
        RemovePath(path);
    }
    for (const SharedDirectory& shared : shared_) {
        RemoveAddedEntries(shared);
    }
    created_.clear();
    shared_.clear();
}

void RunArtifacts::RemoveAddedEntries(const SharedDirectory& shared) {
    // Ignoring an unreadable folder is safe: it only leaves files behind.
    std::error_code ignored;
    std::vector<fs::path> added;
    for (const fs::directory_entry& entry : fs::directory_iterator(shared.path, ignored)) {
        if (shared.existing_entries.count(entry.path()) == 0) added.push_back(entry.path());
    }
    for (const fs::path& path : added) {
        RemovePath(path);
    }
}

}  // namespace mcaat
