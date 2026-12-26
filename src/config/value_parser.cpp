#include "mcaat/config/value_parser.h"

#include <algorithm>
#include <cctype>
#include <limits>
#include <stdexcept>

namespace value_parser {

namespace {

[[noreturn]] void fail(const std::string& option, const std::string& text,
                       const std::string& expected) {
    throw std::runtime_error("Invalid value for " + option + ": '" + text + "' (expected " +
                             expected + ")");
}

}  // namespace

uint64_t parse_count(const std::string& option, const std::string& text, uint64_t min_value) {
    const std::string expected = "a whole number of at least " + std::to_string(min_value);
    const bool digits_only = !text.empty() && std::all_of(text.begin(), text.end(), [](unsigned char c) {
        return std::isdigit(c) != 0;
    });
    if (!digits_only) fail(option, text, expected);
    uint64_t value = 0;
    try {
        value = std::stoull(text);
    } catch (const std::out_of_range&) {
        fail(option, text, "a smaller number");
    }
    if (value < min_value) fail(option, text, expected);
    return value;
}

int parse_length(const std::string& option, const std::string& text) {
    const uint64_t value = parse_count(option, text);
    if (value > static_cast<uint64_t>(std::numeric_limits<int>::max()))
        fail(option, text, "a smaller number");
    return static_cast<int>(value);
}

bool parse_bool(const std::string& option, const std::string& text) {
    std::string value = text;
    std::transform(value.begin(), value.end(), value.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (value == "true" || value == "1" || value == "yes" || value == "on") return true;
    if (value == "false" || value == "0" || value == "no" || value == "off") return false;
    fail(option, text, "true or false");
}

double parse_memory_gb(const std::string& option, const std::string& text) {
    const std::string expected = "a number with an optional unit B, K, M or G, for example 8G";
    const size_t unit_pos = std::min(text.find_first_not_of("0123456789."), text.size());
    const std::string number = text.substr(0, unit_pos);
    const std::string unit = text.substr(unit_pos);
    if (number.empty() || number == "." || unit.size() > 1 ||
        std::count(number.begin(), number.end(), '.') > 1)
        fail(option, text, expected);

    double value = 0.0;
    try {
        value = std::stod(number);
    } catch (const std::exception&) {
        fail(option, text, expected);
    }
    switch (unit.empty() ? 'G' : std::toupper(static_cast<unsigned char>(unit[0]))) {
        case 'B': return value / (1024.0 * 1024.0 * 1024.0);
        case 'K': return value / (1024.0 * 1024.0);
        case 'M': return value / 1024.0;
        case 'G': return value;
        default: fail(option, text, expected);
    }
}

uint64_t gb_to_bytes(double gigabytes) {
    return gigabytes <= 0.0 ? 0 : static_cast<uint64_t>(gigabytes * 1024.0 * 1024.0 * 1024.0);
}

}  // namespace value_parser
