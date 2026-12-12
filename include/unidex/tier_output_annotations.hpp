#pragma once

#include "unidex/resolved_configuration.hpp"

#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace unidex {

struct TierOutputAnnotations {
    std::vector<std::string> roles;
    std::string separator;
};

// Shared validation for --resolve-config/--validate and output compilation.
// Physical Ultima labels are validated from their definitions, not just the
// observed-RG lookup (which is populated only after input discovery).
inline TierOutputAnnotations compile_tier_output_annotations(const ResolvedMode& mode)
{
    using Json = nlohmann::json;
    const auto names = mode.configuration.value("read_names", Json::object());
    const auto order = names.value("annotation_order", std::vector<std::string>{});
    TierOutputAnnotations result;
    result.separator = names.value("annotation_separator", std::string(":"));
    if (result.separator.size() != 1 ||
        std::string(":_|-.").find(result.separator) == std::string::npos) {
        throw std::invalid_argument("Invalid read_names.annotation_separator: use :, _, |, - or .");
    }
    std::set<std::string> unique;
    for (const auto& field : order) {
        if (!unique.insert(field).second)
            throw std::invalid_argument("Duplicate values in read_names.annotation_order");
        if (!field.starts_with("sample.") || !mode.tier_annotations.contains(field.substr(7)))
            throw std::invalid_argument("Unknown or disabled read-name annotation tier: " + field);
        const auto role = field.substr(7);
        const auto& definitions = mode.configuration.at("annotations").at("tiers").at(role);
        for (const auto& [sample, selectors] : definitions.items()) {
            (void)selectors;
            if (sample.find(result.separator) != std::string::npos)
                throw std::invalid_argument("Read-name annotation separator occurs in sample ID: " + sample);
        }
        result.roles.push_back(role);
    }
    const auto output = mode.configuration.value("output", Json::object());
    const auto tags = output.value("alignment_tags", Json::object());
    const auto alpha = [](char c) { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z'); };
    for (const auto& [tag, definition] : tags.items()) {
        // The existing assembler owns legacy tag validation.
        if (!definition.is_object() || !definition.contains("source") || !definition.at("source").is_string()) continue;
        const auto source = definition.at("source").get<std::string>();
        if (!source.starts_with("sample.")) continue;
        if (tag.size() != 2 || !alpha(tag[0]) || !(alpha(tag[1]) || (tag[1] >= '0' && tag[1] <= '9')) ||
            tag == "RG" || !mode.tier_annotations.contains(source.substr(7)))
            throw std::invalid_argument("Invalid tier sample alignment tag: " + tag + "/" + source);
        for (const auto& [key, value] : definition.items()) {
            (void)value;
            if (key != "source" && !key.starts_with("_comment"))
                throw std::invalid_argument("Tier sample alignment tag has incompatible fields: " + tag);
        }
    }
    return result;
}

} // namespace unidex
