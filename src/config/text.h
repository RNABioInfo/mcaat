#ifndef MCAAT_CONFIG_TEXT_H_
#define MCAAT_CONFIG_TEXT_H_

#include <string>
#include <string_view>
#include <vector>

namespace mcaat {

/// Format for FormatLocalTime() in reports: "2026-01-31 14:05:09".
constexpr char kReadableTimeFormat[] = "%Y-%m-%d %H:%M:%S";

/// Format for FormatLocalTime() in file names: "2026-01-31_14-05-09".
constexpr char kFileNameTimeFormat[] = "%Y-%m-%d_%H-%M-%S";

/// Blanks, tabs and line ends, for example for Trim().
constexpr char kWhitespace[] = " \t\r\n";

/// True when the text begins with the prefix.
bool StartsWith(std::string_view text, std::string_view prefix);

/// The text in lower case. Only ASCII letters change.
std::string ToLower(std::string text);

/// The text without leading and trailing characters of the given whitespace.
std::string Trim(const std::string& text, const std::string& whitespace);

/// The words of a text that are separated by any white space.
std::vector<std::string> SplitWords(const std::string& text);

/// The parts between the separators. An empty part at the end is left out.
std::vector<std::string> Split(const std::string& text, char separator);

/// Levenshtein distance: insertions, deletions and substitutions cost 1.
int EditDistance(const std::string& first, const std::string& second);

/// The current local time in a std::put_time format.
std::string FormatLocalTime(const char* format);

}  // namespace mcaat

#endif  // MCAAT_CONFIG_TEXT_H_
