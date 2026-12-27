#ifndef MCAAT_CONFIG_VALUE_PARSER_H_
#define MCAAT_CONFIG_VALUE_PARSER_H_

#include <cstdint>
#include <iosfwd>
#include <string>
#include <vector>

namespace mcaat {

/// GB are binary: 2^30 bytes.
constexpr double kBytesPerGb = 1024.0 * 1024.0 * 1024.0;

/// One line of a key=value file.
struct KeyValue {
    std::string key;    ///< with dashes instead of underscores
    std::string value;  ///< text behind the first '='
};

/// How a key=value file marks comments and which characters are trimmed.
struct KeyValueSyntax {
    std::vector<std::string> comment_markers;  ///< the rest of a line behind a marker is ignored
    std::string whitespace;                    ///< characters to trim
};

// The command line and the settings file share these functions, so a value means the same in
// both. The whole text must be valid: "4x", "-1" for a count and an empty text are errors.
// Every Parse function throws std::runtime_error that names the option.

/// A whole number of at least min_value.
uint64_t ParseCount(const std::string& option, const std::string& text, uint64_t min_value = 0);

/// A whole number of at least 0 that fits into int.
int ParseLength(const std::string& option, const std::string& text);

/// true/1/yes/on or false/0/no/off, upper or lower case.
bool ParseBool(const std::string& option, const std::string& text);

/// Memory in GB. Accepts the suffix B, K, M or G; no suffix means GB.
double ParseMemoryGb(const std::string& option, const std::string& text);

/// GB to bytes, for libraries that expect bytes.
uint64_t GbToBytes(double gigabytes);

/// Reads the key=value lines of a file in order. Underscores in keys become dashes. Comments and
/// lines without '=' are skipped.
std::vector<KeyValue> ReadKeyValues(std::istream& in, const KeyValueSyntax& syntax);

}  // namespace mcaat

#endif  // MCAAT_CONFIG_VALUE_PARSER_H_
