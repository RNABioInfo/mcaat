#include "config/value_parser.h"

#include <algorithm>
#include <cctype>
#include <istream>
#include <limits>
#include <stdexcept>

#include "config/text.h"

namespace mcaat {

namespace {

constexpr double kMegabytesPerGb = 1024.0;
constexpr double kKilobytesPerGb = 1024.0 * kMegabytesPerGb;

constexpr char kSmallerNumber[] = "a smaller number";

[[noreturn]] void Fail(const std::string& option, const std::string& text,
                       const std::string& expected) {
    throw std::runtime_error("Invalid value for " + option + ": '" + text + "' (expected " +
                             expected + ")");
}

}  // namespace

uint64_t ParseCount(const std::string& option, const std::string& text, uint64_t min_value) {
    const std::string expected = "a whole number of at least " + std::to_string(min_value);
    const bool digits_only =
        !text.empty() &&
        std::all_of(text.begin(), text.end(), [](unsigned char c) { return std::isdigit(c) != 0; });
    if (!digits_only) Fail(option, text, expected);
    uint64_t value = 0;
    try {
        value = std::stoull(text);
    } catch (const std::out_of_range&) {
        Fail(option, text, kSmallerNumber);
    }
    if (value < min_value) Fail(option, text, expected);
    return value;
}

int ParseLength(const std::string& option, const std::string& text) {
    const uint64_t value = ParseCount(option, text);
    if (value > static_cast<uint64_t>(std::numeric_limits<int>::max())) {
        Fail(option, text, kSmallerNumber);
    }
    return static_cast<int>(value);
}

bool ParseBool(const std::string& option, const std::string& text) {
    const std::string value = ToLower(text);
    if (value == "true" || value == "1" || value == "yes" || value == "on") return true;
    if (value == "false" || value == "0" || value == "no" || value == "off") return false;
    Fail(option, text, "true or false");
}

double ParseMemoryGb(const std::string& option, const std::string& text) {
    const std::string expected = "a number with an optional unit B, K, M or G, for example 8G";
    const size_t unit_pos = std::min(text.find_first_not_of("0123456789."), text.size());
    const std::string number = text.substr(0, unit_pos);
    const std::string unit = text.substr(unit_pos);
    if (number.empty() || number == "." || unit.size() > 1 ||
        std::count(number.begin(), number.end(), '.') > 1) {
        Fail(option, text, expected);
    }

    double value = 0.0;
    try {
        value = std::stod(number);
    } catch (const std::exception&) {
        Fail(option, text, expected);
    }
    switch (unit.empty() ? 'G' : std::toupper(static_cast<unsigned char>(unit[0]))) {
        case 'B':
            return value / kBytesPerGb;
        case 'K':
            return value / kKilobytesPerGb;
        case 'M':
            return value / kMegabytesPerGb;
        case 'G':
            return value;
        default:
            Fail(option, text, expected);
    }
}

uint64_t GbToBytes(double gigabytes) {
    return gigabytes <= 0.0 ? 0 : static_cast<uint64_t>(gigabytes * kBytesPerGb);
}

std::vector<KeyValue> ReadKeyValues(std::istream& in, const KeyValueSyntax& syntax) {
    std::vector<KeyValue> entries;
    std::string line;
    while (std::getline(in, line)) {
        for (const std::string& marker : syntax.comment_markers) {
            line = line.substr(0, line.find(marker));
        }
        const size_t separator = line.find('=');
        if (separator == std::string::npos) continue;
        std::string key = Trim(line.substr(0, separator), syntax.whitespace);
        std::replace(key.begin(), key.end(), '_', '-');
        entries.push_back({key, Trim(line.substr(separator + 1), syntax.whitespace)});
    }
    return entries;
}

}  // namespace mcaat
