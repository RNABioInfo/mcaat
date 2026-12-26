#ifndef MCAAT_CONFIG_VALUE_PARSER_H_
#define MCAAT_CONFIG_VALUE_PARSER_H_

#include <cstdint>
#include <string>

/// Strict conversion of option values. The command line and the settings file
/// share these functions, so a value means the same in both.
///
/// The whole text must be valid; "4x", "-1" for a count or an empty text are
/// errors. All functions throw std::runtime_error that names the option.
namespace value_parser {

/// A whole number of at least min_value.
uint64_t parse_count(const std::string& option, const std::string& text, uint64_t min_value = 0);

/// A whole number of at least 0 that fits into int.
int parse_length(const std::string& option, const std::string& text);

/// true/1/yes/on or false/0/no/off, upper or lower case.
bool parse_bool(const std::string& option, const std::string& text);

/// Memory in GB. Accepts the suffix B, K, M or G; no suffix means GB.
double parse_memory_gb(const std::string& option, const std::string& text);

/// GB to bytes, for libraries that expect bytes.
uint64_t gb_to_bytes(double gigabytes);

}  // namespace value_parser

#endif  // MCAAT_CONFIG_VALUE_PARSER_H_
