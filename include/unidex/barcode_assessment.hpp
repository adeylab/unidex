#pragma once

#include "unidex/resolved_configuration.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace unidex {

inline std::size_t assessment_hamming(
    const std::string& a,
    const std::string& b
)
{
    std::size_t distance = 0;

    for (std::size_t i = 0; i < a.size(); ++i) {

        distance += a[i] != b[i];
    }

    return distance;
}


inline std::size_t assessment_edit(
    const std::string& a,
    const std::string& b
)
{
    std::vector<std::size_t> row(b.size() + 1);

    std::iota(row.begin(), row.end(), 0);

    for (std::size_t i = 1; i <= a.size(); ++i) {

        auto diagonal = row[0];

        row[0] = i;

        for (std::size_t j = 1; j <= b.size(); ++j) {

            const auto previous = row[j];

            row[j] = std::min({

                row[j] + 1,

                row[j - 1] + 1,

                diagonal + (a[i - 1] != b[j - 1])
            });

            diagonal = previous;
        }
    }

    return row.back();
}


inline nlohmann::json assess_run_barcodes(
    const ResolvedRun& run
)
{
    using Json = nlohmann::json;

    Json report = {

        {"schema_version", 1},

        {"scope", "selected_run_wide_barcode_populations"},

        {"modes", Json::object()},

        {"warnings", Json::array()}
    };

    // Bound startup cost for very large custom
    // barcode registries. Never report an
    // unexamined population as fully assessed.

    constexpr std::uint64_t maximum_pairs = 2000000;

    for (const auto& mode : run.modes) {

        Json roles = Json::object();

        for (const auto& [role, barcode] : mode.barcodes) {

            if (!barcode.whitelist) {

                roles[role] = {

                    {"source", barcode.source_type},

                    {"matching", "exact"},

                    {"assessment_status", "metadata"}
                };

                continue;
            }

            std::set<std::string> unique;

            for (const auto& entry : barcode.whitelist->entries) {

                unique.insert(entry.matching_sequence);
            }

            const std::vector<std::string> sequences(
                unique.begin(), unique.end()
            );

            const auto& matching =
                barcode.configuration.at("matching");

            const auto metric =
                matching.at("distance_metric")
                    .get<std::string>();

            const auto radius =
                matching.at("max_distance")
                    .get<std::size_t>();

            const auto n =
                std::uint64_t(sequences.size());

            const auto pairs =
                n < 2 ? 0 : n * (n - 1) / 2;

            Json detail = {

                {"source", "sequence"},

                {"barcode_count", n},

                {"configured_matching", matching},

                {"total_possible_pairs", pairs},

                {"assessment_metric",
                    metric == "edit"
                    ? "edit" : "hamming"}
            };

            if (pairs > maximum_pairs) {

                detail["assessment_status"] =
                    "skipped_pair_limit";

                detail["minimum_distance"] = nullptr;

                detail["guaranteed_unique_correction_radius"] =
                    nullptr;

                report["warnings"].push_back(

                    mode.name + "/" + role
                    + ": barcode population exceeds "
                      "startup pairwise assessment limit; "
                      "perform full mode qualification"
                );

                roles[role] = detail;

                continue;
            }

            std::optional<std::size_t> minimum;

            std::map<std::string, std::uint64_t> histogram;

            std::uint64_t evaluated = 0;

            std::uint64_t incomparable = 0;

            for (std::size_t i = 0; i < sequences.size(); ++i) {

                for (
                    std::size_t j = i + 1;
                    j < sequences.size();
                    ++j
                ) {

                    const auto& a = sequences[i];

                    const auto& b = sequences[j];

                    if (
                        metric != "edit"
                        && a.size() != b.size()
                    ) {

                        ++incomparable;

                        continue;
                    }

                    const auto distance =
                        metric == "edit"
                        ? assessment_edit(a, b)
                        : assessment_hamming(a, b);

                    ++histogram[std::to_string(distance)];

                    ++evaluated;

                    minimum =
                        minimum.has_value()
                        ? std::min(*minimum, distance)
                        : distance;
                }
            }

            detail["assessment_status"] = "complete";

            detail["pairs_evaluated"] = evaluated;

            detail["incomparable_pairs"] = incomparable;

            detail["distance_histogram"] = histogram;

            detail["minimum_distance"] =
                minimum
                ? Json(*minimum)
                : Json(nullptr);

            detail["guaranteed_unique_correction_radius"] =
                minimum
                ? Json(
                    *minimum > 0
                    ? (*minimum - 1) / 2
                    : 0
                )
                : Json(nullptr);

            const bool risk =
                minimum.has_value()
                && radius >
                    (*minimum > 0
                    ? (*minimum - 1) / 2
                    : 0);

            detail["correction_beyond_guaranteed_radius"] =
                risk;

            if (risk) {

                report["warnings"].push_back(

                    mode.name + "/" + role
                    + ": configured correction radius "
                    + std::to_string(radius)
                    + " exceeds guaranteed unique "
                      "correction radius; minimum distance "
                    + std::to_string(*minimum)
                );
            }

            roles[role] = std::move(detail);
        }

        report["modes"][mode.name] =
            std::move(roles);
    }

    return report;
}

} // namespace unidex
