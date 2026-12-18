#pragma once

#include <nlohmann/json.hpp>
#include <set>
#include <stdexcept>
#include <string>

namespace unidex {

struct AlignmentTagRetention {
    bool all = false;
    std::set<std::string> tags;

    bool enabled() const noexcept { return all || !tags.empty(); }
    bool includes(const std::string& tag) const { return all || tags.contains(tag); }
    bool non_rg_enabled() const {
        return all || tags.size() > (tags.contains("RG") ? 1u : 0u);
    }

    void merge(const AlignmentTagRetention& other) {
        all |= other.all;
        tags.insert(other.tags.begin(), other.tags.end());
    }
};

inline bool valid_inherited_tag_name(const std::string& tag) {
    auto alpha = [](char c) { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z'); };
    return tag.size() == 2 && alpha(tag[0])
        && (alpha(tag[1]) || (tag[1] >= '0' && tag[1] <= '9'));
}

inline AlignmentTagRetention parse_alignment_tag_retention(const nlohmann::json& output) {
    const auto selection = output.value("retain_input_tags", nlohmann::json("none"));
    AlignmentTagRetention result;
    if (selection == "none") return result;
    if (selection == "all") { result.all = true; return result; }
    if (!selection.is_array())
        throw std::invalid_argument("output.retain_input_tags must be none, all, or an array of SAM tags");
    for (const auto& item : selection) {
        const auto tag = item.get<std::string>();
        if (!valid_inherited_tag_name(tag) || !result.tags.insert(tag).second)
            throw std::invalid_argument("Invalid or duplicate retained SAM tag: " + tag);
    }
    return result;
}

} // namespace unidex
