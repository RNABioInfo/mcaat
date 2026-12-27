#include "config/text.h"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <ctime>
#include <iomanip>
#include <iterator>
#include <numeric>
#include <sstream>
#include <utility>

namespace mcaat {

bool StartsWith(std::string_view text, std::string_view prefix) {
    return text.substr(0, prefix.size()) == prefix;
}

std::string ToLower(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return text;
}

std::string Trim(const std::string& text, const std::string& whitespace) {
    const size_t first = text.find_first_not_of(whitespace);
    if (first == std::string::npos) return "";
    return text.substr(first, text.find_last_not_of(whitespace) - first + 1);
}

std::vector<std::string> SplitWords(const std::string& text) {
    std::istringstream words(text);
    return {std::istream_iterator<std::string>(words), std::istream_iterator<std::string>()};
}

std::vector<std::string> Split(const std::string& text, char separator) {
    std::istringstream input(text);
    std::vector<std::string> parts;
    std::string part;
    while (std::getline(input, part, separator)) {
        parts.push_back(part);
    }
    return parts;
}

int EditDistance(const std::string& first, const std::string& second) {
    std::vector<int> previous(second.size() + 1);
    std::iota(previous.begin(), previous.end(), 0);
    std::vector<int> current(second.size() + 1);
    for (size_t i = 1; i <= first.size(); ++i) {
        current[0] = static_cast<int>(i);
        for (size_t j = 1; j <= second.size(); ++j) {
            const int substitution = previous[j - 1] + (first[i - 1] == second[j - 1] ? 0 : 1);
            current[j] = std::min({substitution, previous[j] + 1, current[j - 1] + 1});
        }
        std::swap(previous, current);
    }
    return previous.back();
}

std::string FormatLocalTime(const char* format) {
    const std::time_t now = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
    std::ostringstream text;
    text << std::put_time(std::localtime(&now), format);
    return text.str();
}

}  // namespace mcaat
