#include "cas/cas_types.h"

#include <algorithm>
#include <cctype>
#include <string_view>

#include "config/text.h"

namespace mcaat {

namespace {

/// Start of the numbered family names, such as "cas8b".
constexpr std::string_view kCasPrefix = "cas";

std::string RemoveHmmExtension(const std::string& name) {
    return name.substr(0, name.rfind(kHmmExtension));
}

/// True for a Roman number, a dash and one capital letter, such as "III-D".
bool IsSubtypeTag(const std::string& token) {
    const size_t dash = token.find('-');
    if (dash == std::string::npos || dash == 0 || dash + 2 != token.size()) return false;
    return token.find_first_not_of("IVX") == dash && token.back() >= 'A' && token.back() <= 'Z';
}

int CountMatchedSlots(const std::vector<CasTypeRule::FamilySlot>& slots,
                      const std::set<std::string>& families) {
    return static_cast<int>(
        std::count_if(slots.begin(), slots.end(), [&](const CasTypeRule::FamilySlot& slot) {
            return std::any_of(slot.begin(), slot.end(), [&](const std::string& family) {
                return families.count(family) > 0;
            });
        }));
}

}  // namespace

std::set<std::string> CasTypeRule::AllFamilies() const {
    std::set<std::string> families;
    for (const std::vector<FamilySlot>* slots : {&mandatory_families, &accessory_families}) {
        for (const FamilySlot& slot : *slots) {
            families.insert(slot.begin(), slot.end());
        }
    }
    return families;
}

bool CasTypeRule::MatchesFamily(const std::string& family) const {
    return CountMatchedTotal({family}) > 0;
}

int CasTypeRule::CountMatchedMandatory(const std::set<std::string>& detected_families) const {
    return CountMatchedSlots(mandatory_families, detected_families);
}

int CasTypeRule::CountMatchedTotal(const std::set<std::string>& detected_families) const {
    return CountMatchedMandatory(detected_families) +
           CountMatchedSlots(accessory_families, detected_families);
}

std::string ExtractGeneFamily(const std::string& profile_name) {
    const std::string name = ToLower(RemoveHmmExtension(profile_name));
    const std::string base = name.substr(0, name.find('_'));

    // Profiles of single domains belong to the family of the whole protein.
    if (StartsWith(base, "cas3hd")) return "cas3";
    if (StartsWith(base, "cas10hd")) return "cas10";
    if (StartsWith(base, "cas10-like")) return "cas10-like";
    if (!StartsWith(base, kCasPrefix)) return base;

    // The family is "cas", a number, and optionally a letter with a number: cas8b12.
    const auto skip_digits = [&base](size_t i) {
        while (i < base.size() && std::isdigit(static_cast<unsigned char>(base[i]))) {
            ++i;
        }
        return i;
    };
    size_t end = skip_digits(kCasPrefix.size());
    const bool has_letter =
        end < base.size() && std::islower(static_cast<unsigned char>(base[end]));
    if (has_letter) end = skip_digits(end + 1);
    return base.substr(0, end);
}

std::set<std::string> ExtractSubtypeTags(const std::string& profile_name) {
    std::set<std::string> tags;
    for (const std::string& token : Split(RemoveHmmExtension(profile_name), '_')) {
        if (IsSubtypeTag(token)) tags.insert(token);
    }
    return tags;
}

}  // namespace mcaat
