#pragma once

#include "unidex/barcode_combination.hpp"

#include <algorithm>
#include <fstream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace unidex {

class SampleAnnotation {

public:

    using Json = nlohmann::json;

    struct Rule {

        std::string sample;

        std::map<
            std::string,
            std::set<std::string>
        > barcodes;
    };

    static void validate_sample(
        const std::string& sample
    )
    {
        if (
            sample.empty()
            || sample == "."
            || sample == ".."
            || sample == "unassigned"
        ) {
            throw std::invalid_argument(
                "Invalid or reserved sample ID: "
                + sample
            );
        }

        for (unsigned char c : sample) {

            if (
                c <= 32
                || c >= 127
                || c == '/'
                || c == '\\'
            ) {
                throw std::invalid_argument(
                    "Unsafe sample ID: " + sample
                );
            }
        }
    }

    explicit SampleAnnotation(
        const ResolvedMode& mode
    )
        : resolver_(mode)
    {
        const auto settings =
            mode.configuration.value(
                "annotations",
                Json::object()
            );

        enabled_ = settings.value(
            "enabled", false
        );

        // Tier-specific labels are resolved independently of legacy rules.
        // The resolver rejects mixing the two annotation styles.
        if (!mode.tier_annotations.empty()) enabled_ = false;
        if (!enabled_) {
            return;
        }

        if (
            settings.value(
                "unassigned_sample_name",
                std::string("unassigned")
            ) != "unassigned"
        ) {
            throw std::invalid_argument(
                "Unassigned sample identity must be unassigned"
            );
        }

        order_ = mode.configuration
            .at("read_names")
            .at("barcode_order")
            .get<std::vector<std::string>>();

        for (const auto& [role, barcode] : mode.barcodes) {

            if (role == "sample") {
                throw std::invalid_argument(
                    "sample is a reserved annotation role"
                );
            }

            if (barcode.whitelist) {

                for (
                    const auto& entry
                    : barcode.whitelist->entries
                ) {

                    expected_[role].insert(
                        entry.canonical_sequence
                    );
                }
            }
        }

        if (settings.contains("rules")) {

            for (const auto& entry : settings.at("rules")) {

                Rule rule;

                rule.sample =
                    entry.at("sample_id")
                        .get<std::string>();

                validate_sample(rule.sample);

                for (
                    const auto& [role, values]
                    : entry.at("barcodes").items()
                ) {

                    if (!resolver_.has_role(role)) {

                        throw std::invalid_argument(
                            "Unknown annotation role: "
                            + role
                        );
                    }

                    auto selected = values.get<
                        std::set<std::string>
                    >();

                    if (selected.empty()) {

                        throw std::invalid_argument(
                            "Empty sample barcode selection"
                        );
                    }

                    if (expected_.contains(role)) {

                        for (const auto& value : selected) {

                            if (
                                !expected_.at(role)
                                    .contains(value)
                            ) {

                                throw std::invalid_argument(
                                    "Annotation barcode outside "
                                    "molecular whitelist: "
                                    + role + "/" + value
                                );
                            }
                        }
                    }

                    rule.barcodes.emplace(
                        role, std::move(selected)
                    );
                }

                rules_.push_back(
                    std::move(rule)
                );
            }
        }

        if (
            settings.contains("legacy_assignments")
            && !settings.at("legacy_assignments").empty()
        ) {

            for (
                const auto& [key, value]
                : settings.at("legacy_assignments").items()
            ) {

                add_legacy(
                    key,
                    value.get<std::string>()
                );
            }

        } else if (
            settings.contains("file")
            && !settings.at("file").is_null()
        ) {

            load_legacy(
                settings.at("file")
                    .get<std::string>()
            );
        }

        if (
            settings.contains("samples")
            && !settings.at("samples").empty()
        ) {

            throw std::invalid_argument(
                "Sample index selections must be compiled "
                "before annotation execution"
            );
        }

        if (
            !legacy_.empty()
            && !rules_.empty()
        ) {

            throw std::invalid_argument(
                "Cannot mix legacy keys and subset rules "
                "within one annotation definition"
            );
        }

        if (rules_.empty() && legacy_.empty()) {

            throw std::invalid_argument(
                "Annotations enabled without sample definitions"
            );
        }

        if (!legacy_.empty()) {

            for (const auto& role : order_) {

                if (
                    resolver_.default_representation(role)
                    == BarcodeRepresentation::ObservedSequence
                ) {

                    throw std::invalid_argument(
                        "Legacy annotations cannot depend "
                        "on observed barcode errors"
                    );
                }
            }
        }

        for (std::size_t i = 0; i < rules_.size(); ++i) {

            for (
                std::size_t j = i + 1;
                j < rules_.size();
                ++j
            ) {

                if (
                    rules_[i].sample != rules_[j].sample
                    && overlap(rules_[i], rules_[j])
                ) {

                    throw std::invalid_argument(
                        "Overlapping sample definitions: "
                        + rules_[i].sample + " / "
                        + rules_[j].sample
                    );
                }
            }
        }
    }

    bool enabled() const noexcept
    {
        return enabled_;
    }

    std::string assign(
        const AssayResult& result
    ) const
    {
        if (!enabled_) {
            return "";
        }

        if (!result.assigned()) {

            throw std::invalid_argument(
                "Sample assignment requires molecular assignment"
            );
        }

        if (!legacy_.empty()) {

            const auto key =
                format_barcode_combination(
                    result,
                    resolver_,
                    order_,
                    ""
                );

            const auto found = legacy_.find(key);

            return found == legacy_.end()
                ? "unassigned"
                : found->second;
        }

        std::map<std::string, std::string>
            identities;

        for (
            const auto& [role, barcode]
            : result.barcodes
        ) {

            identities.emplace(
                role,
                resolver_.identity(barcode)
            );
        }

        std::string sample;

        for (const auto& rule : rules_) {

            bool matched = true;

            for (
                const auto& [role, values]
                : rule.barcodes
            ) {

                const auto found =
                    identities.find(role);

                if (
                    found == identities.end()
                    || !values.contains(found->second)
                ) {

                    matched = false;
                    break;
                }
            }

            if (matched) {

                if (
                    !sample.empty()
                    && sample != rule.sample
                ) {

                    throw std::logic_error(
                        "Ambiguous sample assignment"
                    );
                }

                sample = rule.sample;
            }
        }

        return sample.empty()
            ? "unassigned"
            : sample;
    }

    Json summary() const
    {
        Json rules = Json::array();

        for (const auto& rule : rules_) {

            rules.push_back({
                {"sample_id", rule.sample},
                {"barcodes", rule.barcodes}
            });
        }

        return {
            {"enabled", enabled_},
            {"rules", rules},
            {"legacy_assignments", legacy_},
            {"unassigned_sample_name", "unassigned"}
        };
    }

private:

    void add_legacy(
        const std::string& key,
        const std::string& sample
    )
    {
        validate_sample(sample);

        if (key.empty()) {

            throw std::invalid_argument(
                "Empty legacy annotation key"
            );
        }

        auto [position, inserted] =
            legacy_.emplace(key, sample);

        if (
            !inserted
            && position->second != sample
        ) {

            throw std::invalid_argument(
                "Conflicting legacy annotation: " + key
            );
        }
    }

    void load_legacy(
        const std::string& path
    )
    {
        std::ifstream input(path);

        if (!input) {

            throw std::runtime_error(
                "Cannot read annotation file: " + path
            );
        }

        std::string line;

        while (std::getline(input, line)) {

            if (
                !line.empty()
                && line.back() == '\r'
            ) {
                line.pop_back();
            }

            if (line.empty()) {
                continue;
            }

            const auto tab = line.find('\t');

            if (
                tab == std::string::npos
                || line.find('\t', tab + 1)
                    != std::string::npos
            ) {

                throw std::invalid_argument(
                    "Legacy annotation requires exactly "
                    "two tab-separated columns"
                );
            }

            add_legacy(
                line.substr(0, tab),
                line.substr(tab + 1)
            );
        }
    }

    static bool overlap(
        const Rule& first,
        const Rule& second
    )
    {
        // Two rules cannot overlap if at least one
        // shared barcode constraint is disjoint.

        for (
            const auto& [role, values]
            : first.barcodes
        ) {

            const auto found =
                second.barcodes.find(role);

            if (found == second.barcodes.end()) {
                continue;
            }

            bool intersection = false;

            for (const auto& value : values) {

                if (found->second.contains(value)) {

                    intersection = true;
                    break;
                }
            }

            if (!intersection) {
                return false;
            }
        }

        return true;
    }

    BarcodeRepresentationResolver resolver_;

    bool enabled_ = false;

    std::vector<std::string> order_;

    std::vector<Rule> rules_;

    std::map<
        std::string,
        std::set<std::string>
    > expected_;

    std::map<std::string, std::string> legacy_;
};

} // namespace unidex
