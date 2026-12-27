#include "cas/profile_sizes.h"

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <string_view>

#include "cas/cas_types.h"
#include "config/text.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

// Gene lengths that a profile accepts, as parts of its own length.
constexpr double kShortestGeneRatio = 0.85;
constexpr double kLongestGeneRatio = 1.25;

bool HasHmmExtension(const std::string& filename) {
    const std::string_view extension = kHmmExtension;
    return filename.size() >= extension.size() &&
           filename.compare(filename.size() - extension.size(), extension.size(), extension) == 0;
}

/// The LENG value of a profile file, or 0. Does not read the states.
int ReadProfileLength(const fs::path& path) {
    std::ifstream in(path);
    if (!in) return 0;
    std::string line;
    while (std::getline(in, line)) {
        if (!StartsWith(line, "LENG")) continue;
        const size_t number = line.find_first_of("0123456789");
        if (number != std::string::npos) return std::stoi(line.substr(number));
    }
    return 0;
}

ProfileSize MakeProfileSize(const std::string& filename, int length) {
    ProfileSize size;
    size.filename = filename;
    size.length = length;
    size.min_aa = static_cast<int>(length * kShortestGeneRatio);
    size.max_aa = static_cast<int>(length * kLongestGeneRatio);
    size.min_bp = size.min_aa * static_cast<int>(kCodonLength);
    size.max_bp = size.max_aa * static_cast<int>(kCodonLength);
    return size;
}

}  // namespace

std::vector<ProfileSize> LoadProfileSizes(const std::string& profiles_dir) {
    if (!fs::is_directory(profiles_dir)) return {};
    std::vector<ProfileSize> profiles;
    for (const fs::directory_entry& entry : fs::directory_iterator(profiles_dir)) {
        const std::string filename = entry.path().filename().string();
        if (!entry.is_regular_file() || !HasHmmExtension(filename)) continue;
        const int length = ReadProfileLength(entry.path());
        if (length > 0) profiles.push_back(MakeProfileSize(filename, length));
    }
    std::sort(profiles.begin(), profiles.end(),
              [](const ProfileSize& a, const ProfileSize& b) { return a.length < b.length; });
    return profiles;
}

}  // namespace mcaat
