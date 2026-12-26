#include "mcaat/pipeline/run_artifacts.h"

#include <iostream>
#include <system_error>

namespace fs = std::filesystem;

namespace {

void remove_path(const fs::path& path) {
    std::error_code ec;
    fs::remove_all(path, ec);
    if (ec) std::cerr << "  Warning: could not remove " << path << ": " << ec.message() << std::endl;
}

}  // namespace

void RunArtifacts::create_directory(const fs::path& directory) {
    if (fs::exists(directory)) {
        SharedDirectory shared{directory, {}};
        for (const auto& entry : fs::directory_iterator(directory))
            shared.existing_entries.insert(entry.path());
        shared_.push_back(std::move(shared));
        return;
    }
    fs::create_directories(directory);
    created_.push_back(directory);
}

void RunArtifacts::track_file(const fs::path& file) {
    if (!fs::exists(file)) created_.push_back(file);
}

void RunArtifacts::remove_created() {
    for (const auto& path : created_) remove_path(path);

    for (const auto& shared : shared_) {
        std::error_code ec;
        std::vector<fs::path> added;
        for (const auto& entry : fs::directory_iterator(shared.path, ec))
            if (shared.existing_entries.count(entry.path()) == 0) added.push_back(entry.path());
        for (const auto& path : added) remove_path(path);
    }
    created_.clear();
    shared_.clear();
}
