#include "mcaat/cas/cas_types.h"

#include <cctype>

std::string ExtractGeneFamily(const std::string& profile_name) {
    // Remove .hmm extension if present
    std::string name = profile_name;
    size_t ext_pos = name.rfind(".hmm");
    if (ext_pos != std::string::npos) {
        name = name.substr(0, ext_pos);
    }
    
    // Normalize to lowercase for consistency
    std::string lower_name;
    lower_name.reserve(name.size());
    for (char c : name) {
        lower_name += std::tolower(c);
    }
    
    // Extract first part before '_'
    size_t underscore = lower_name.find('_');
    std::string base = (underscore != std::string::npos) ? lower_name.substr(0, underscore) : lower_name;
    
    // Handle domain profiles before the generic CAS parser.
    if (base.rfind("cas3hd", 0) == 0) {
        return "cas3";
    }
    if (base.rfind("cas10hd", 0) == 0) {
        return "cas10";
    }
    if (base.rfind("cas10-like", 0) == 0) {
        return "cas10-like";
    }

    // Keep cas prefix + digits + optional letter suffix (a/b/c/d), strip other domain suffixes
    if (base.size() >= 3 && base.substr(0, 3) == "cas") {
        size_t i = 3;
        // Include digits
        while (i < base.size() && std::isdigit(base[i])) {
            ++i;
        }
        // Check for letter suffixes like 'a', 'b', 'c', 'd' (e.g., cas8a, cas8b)
        if (i < base.size() && std::isalpha(base[i]) && std::islower(base[i])) {
            ++i;  // include the lowercase letter
            // Include trailing digit if present (e.g., cas8a1, cas8b12)
            while (i < base.size() && std::isdigit(base[i])) {
                ++i;
            }
        }
        return base.substr(0, i);
    }
    
    // For non-Cas genes (csa5, csax, csm3, etc.), extract up to first underscore
    return base;
}

std::set<std::string> ExtractSubtypeTags(const std::string& profile_name) {
    std::set<std::string> tags;
    std::string name = profile_name;
    size_t ext_pos = name.rfind(".hmm");
    if (ext_pos != std::string::npos) name = name.substr(0, ext_pos);

    size_t pos = 0;
    while (pos < name.size()) {
        size_t next = name.find('_', pos);
        std::string tok = (next == std::string::npos)
                              ? name.substr(pos)
                              : name.substr(pos, next - pos);
        size_t dash = tok.find('-');
        if (dash != std::string::npos && dash > 0 && dash + 1 < tok.size()) {
            bool prefix_ok = true;
            for (size_t i = 0; i < dash; ++i) {
                char c = tok[i];
                if (c != 'I' && c != 'V' && c != 'X') { prefix_ok = false; break; }
            }
            bool suffix_ok = (dash + 1 == tok.size() - 1)
                          && tok[dash + 1] >= 'A' && tok[dash + 1] <= 'Z';
            if (prefix_ok && suffix_ok) tags.insert(tok);
        }
        if (next == std::string::npos) break;
        pos = next + 1;
    }
    return tags;
}
