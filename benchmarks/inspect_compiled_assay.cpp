#include "unidex/profiling.hpp"
#include "unidex/assay_compiler.hpp"
#include "unidex/alignment_reader.hpp"
#include "unidex/configuration.hpp"
#include "unidex/configuration_validation.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

namespace fs = std::filesystem;

using namespace unidex;

using Json = nlohmann::json;

using Clock = std::chrono::steady_clock;


using Counts =
    std::map<std::string, std::uint64_t>;


using Histogram =
    std::map<std::size_t, std::uint64_t>;


Json histogram_json(
    const Histogram& histogram
)
{
    Json result = Json::object();

    for (const auto& [value, count] : histogram) {

        result[std::to_string(value)] = count;
    }

    return result;
}


Json histogram_summary(
    const Histogram& histogram
)
{
    std::uint64_t count = 0;

    long double sum = 0;

    for (const auto& [value, n] : histogram) {

        count += n;

        sum += static_cast<long double>(value) * n;
    }

    if (count == 0) {

        return {{"count", 0}};
    }

    auto quantile = [&](double q) {

        const auto rank =
            static_cast<std::uint64_t>(
                q * (count - 1)
            );

        std::uint64_t cumulative = 0;

        for (const auto& [value, n] : histogram) {

            cumulative += n;

            if (cumulative > rank) {
                return value;
            }
        }

        return histogram.rbegin()->first;
    };

    return {

        {"count", count},

        {"minimum", histogram.begin()->first},

        {"p10", quantile(0.10)},

        {"median", quantile(0.50)},

        {"p90", quantile(0.90)},

        {"maximum", histogram.rbegin()->first},

        {"mean",
            static_cast<double>(sum / count)}
    };
}


int main(int argc, char** argv)
{
    if (argc < 6) {

        std::cerr
            << "Usage: inspect_compiled_assay "
            << "ROOT RUN.json INPUT.cram "
            << "MAX_READS RG [RG ...]\n";

        return 1;
    }

    try {

        const fs::path root =
            fs::absolute(argv[1]);

        const fs::path run_file =
            fs::absolute(argv[2]);

        const fs::path input_file =
            fs::absolute(argv[3]);

        const auto limit =
            std::stoull(argv[4]);

        if (!limit) {

            throw std::invalid_argument(
                "Pilot requires a positive read limit"
            );
        }

        AssayCompilerOptions compiler_options;

        for (int i = 5; i < argc; ++i) {

            compiler_options.allowed_read_groups.insert(
                argv[i]
            );
        }

        const auto initialization_start =
            Clock::now();

        ConfigurationPaths paths;

        paths.installation_root = root;

        paths.global_config =
            root / "unidex.json";

        paths.modes_directory =
            root / "modes";

        ConfigurationResolver resolver(paths);

        const auto merged =
            resolver.merge_run(run_file);

        const auto resolved =
            resolve_configuration(merged);

        const auto validation =
            validate_configuration(resolved);

        if (!validation.passed()) {

            throw std::runtime_error(
                validation.summary().dump(2)
            );
        }

        if (resolved.modes.size() != 1) {

            throw std::runtime_error(
                "Initial pilot supports one mode"
            );
        }

        const auto& mode =
            resolved.modes.front();

        const auto& input =
            mode.configuration.at("input");

        if (
            input.at("format") != "cram"
            || input.at("layout") != "single_end"
            || input.at("required_streams")
                != Json::array({"R1"})
        ) {

            throw std::runtime_error(
                "Initial pilot requires "
                "single-end CRAM input"
            );
        }

        const auto alignment =
            input.at("alignment");

        if (
            alignment.value("include_secondary", false)
            || alignment.value("include_supplementary", false)
            || !alignment.value("require_unaligned", true)
        ) {

            throw std::runtime_error(
                "Unsupported alignment eligibility "
                "policy for initial pilot"
            );
        }

        auto definition =
            compile_assay(
                mode,
                compiler_options
            );

        Json compiled =
            describe_compiled_assay(definition);

        ExecutableAssay assay(
            std::move(definition)
        );

        AlignmentReaderOptions reader_options;

        reader_options.threads = 1;

        if (
            alignment.contains("reference")
            && !alignment.at("reference").is_null()
        ) {

            reader_options.reference =
                alignment.at("reference")
                    .get<std::string>();

            if (reader_options.reference.is_relative()) {

                reader_options.reference =
                    root / reader_options.reference;
            }
        }

        AlignmentReader reader(
            input_file,
            reader_options
        );

        const double initialization_seconds =
            std::chrono::duration<double>(
                Clock::now() - initialization_start
            ).count();

        std::ofstream trace;

        if (const char* path =
                std::getenv("UNIDEX_PILOT_TRACE")) {

            trace.open(path);

            if (!trace) {

                throw std::runtime_error(
                    "Cannot open pilot trace"
                );
            }
        }

        Counts exact_fast_path_streams;

        Counts input_status;

        Counts assay_status;

        Counts failure_locations;

        Counts trim_status;

        Counts trim_event_counts;

        Counts trim_bases_removed;

        Counts read_groups;

        std::map<std::string, Counts>
            barcode_counts;

        std::map<std::string, Histogram>
            barcode_distances;

        std::map<std::string, Histogram>
            barcode_observed_lengths;

        std::map<std::string, Histogram>
            component_lengths;

        std::map<std::string, Histogram>
            component_distances;

        std::map<std::string, Histogram>
            retained_lengths;

        Histogram raw_lengths;

        Histogram architecture_scores;

        Histogram candidate_extensions;

        Histogram active_states;

        Counts barcode_observations_with_N;

        Counts combinations;

        std::map<std::string, std::size_t>
            example_counts;

        Json examples = Json::array();

        std::uint64_t physical_records = 0;

        std::uint64_t attempted = 0;

        std::uint64_t assigned = 0;

        std::uint64_t retained_bases = 0;

        double reading_seconds = 0;

        double assay_seconds = 0;

        double aggregation_seconds = 0;

        reset_profile_counters();

        const auto processing_start =
            Clock::now();

        SequencingRecord record;

        while (physical_records < limit) {

            const auto read_start =
                Clock::now();

            const bool available =
                reader.next(record);

            reading_seconds +=
                std::chrono::duration<double>(
                    Clock::now() - read_start
                ).count();

            if (!available) {
                break;
            }

            ++physical_records;

            const auto flags =
                record.alignment_flags;

            // Secondary or supplementary records
            // are excluded rather than demultiplexed.

            if (flags & (0x100 | 0x800)) {

                ++input_status["excluded_alignment"];

                continue;
            }

            if (!(flags & 0x4)) {

                throw std::runtime_error(
                    "Mapped record in required "
                    "unaligned input"
                );
            }

            if (flags & 0x1) {

                throw std::runtime_error(
                    "Paired record in single-end pilot"
                );
            }

            if (flags & 0x10) {

                throw std::runtime_error(
                    "Reverse-flagged record requires "
                    "explicit orientation handling"
                );
            }

            if (record.sequence.empty()) {

                ++input_status["empty_sequence"];

                continue;
            }

            // Explicit pilot policy for missing
            // qualities. Do not invent quality scores.

            if (!record.qualities) {

                ++input_status["missing_qualities"];

                continue;
            }

            ++input_status["attempted"];

            ++attempted;

            ++raw_lengths[record.sequence.size()];

            ++read_groups[
                record.read_group.value_or("<missing>")
            ];

            SequencingBundle bundle;

            bundle.ordinal = physical_records;

            bundle.identity = record.name;

            bundle.streams.emplace(
                "R1",
                record
            );

            const auto assay_start =
                Clock::now();

            const auto result =
                assay.process(bundle);

            assay_seconds +=
                std::chrono::duration<double>(
                    Clock::now() - assay_start
                ).count();

            const auto aggregation_start =
                Clock::now();

            const std::string status =
                assay_status_name(result.status);

            ++assay_status[status];

            if (trace.is_open()) {

                Json row = {

                    {"ordinal", physical_records},

                    {"status", status},

                    {"failed_stream",
                        result.failed_stream},

                    {"failed_component",
                        result.failed_component},

                    {"barcodes", Json::object()},

                    {"retained", Json::object()},

                    {"architecture_score", nullptr}
                };

                for (
                    const auto& [role, barcode]
                    : result.barcodes
                ) {

                    row["barcodes"][role] =
                        barcode.matching_sequence;
                }

                for (
                    const auto& [name, trimmed]
                    : result.trim_results
                ) {

                    row["retained"][name] = {

                        {"begin", trimmed.retained.begin},

                        {"end", trimmed.retained.end},

                        {"status",
                            trim_status_name(trimmed.status)}
                    };
                }

                const auto parsed =
                    result.stream_results.find("R1");

                if (
                    parsed != result.stream_results.end()
                    && parsed->second.total_distance
                ) {

                    row["architecture_score"] =
                        *parsed->second.total_distance;
                }

                trace << row.dump();
                trace.put(static_cast<char>(10));

                if (!trace) {

                    throw std::runtime_error(
                        "Pilot trace write failure"
                    );
                }
            }

            for (
                const auto& [stream, parsed]
                : result.stream_results
            ) {

                if (parsed.used_exact_fast_path) {

                    ++exact_fast_path_streams[stream];
                }

                ++candidate_extensions[
                    parsed.candidate_extensions
                ];

                ++active_states[
                    parsed.maximum_active_states
                ];

                if (parsed.total_distance) {

                    ++architecture_scores[
                        *parsed.total_distance
                    ];
                }

                // Include complete parsed
                // architectures even when trimming
                // subsequently fails.

                for (
                    const auto& component
                    : parsed.components
                ) {

                    const auto key =
                        stream + "." + component.id;

                    ++component_lengths[key][
                        component.length()
                    ];

                    ++component_distances[key][
                        component.distance
                    ];
                }
            }

            for (
                const auto& [name, trimmed]
                : result.trim_results
            ) {

                ++trim_status[
                    name + "."
                    + trim_status_name(trimmed.status)
                ];

                for (const auto& event : trimmed.events) {

                    const auto key =
                        name + "." + event.operation;

                    ++trim_event_counts[key];

                    trim_bases_removed[key] +=
                        event.bases_removed();
                }
            }

            if (!result.assigned()) {

                ++failure_locations[
                    status
                    + ":" + result.failed_stream
                    + ":" + result.failed_component
                ];

            } else {

                ++assigned;

                Json combination =
                    Json::array();

                // Use explicit role/value pairs to
                // avoid concatenation collisions.

                for (
                    const auto& [role, barcode]
                    : result.barcodes
                ) {

                    ++barcode_counts[role][
                        barcode.matching_sequence
                    ];

                    ++barcode_distances[role][
                        barcode.distance
                    ];

                    ++barcode_observed_lengths[role][
                        barcode.observed_sequence.size()
                    ];

                    if (
                        !barcode.metadata
                        && barcode.observed_sequence.find('N')
                            != std::string::npos
                    ) {

                        ++barcode_observations_with_N[
                            role
                        ];
                    }

                    combination.push_back({

                        role,

                        barcode.matching_sequence
                    });
                }

                ++combinations[
                    combination.dump()
                ];

                for (
                    const auto& [name, output]
                    : result.output_reads
                ) {

                    ++retained_lengths[name][
                        output.sequence.size()
                    ];

                    retained_bases +=
                        output.sequence.size();

                    if (
                        !output.qualities
                        || output.qualities->size()
                            != output.sequence.size()
                    ) {

                        throw std::runtime_error(
                            "Retained sequence/quality "
                            "correspondence failure"
                        );
                    }
                }
            }

            // Bounded diagnostic examples.

            if (example_counts[status] < 3) {

                ++example_counts[status];

                Json example = {

                    {"ordinal", physical_records},

                    {"name", record.name},

                    {"status", status},

                    {"read_group",
                        record.read_group.value_or("")},

                    {"input_sequence", record.sequence},

                    {"failed_stream", result.failed_stream},

                    {"failed_component",
                        result.failed_component},

                    {"components", Json::array()},

                    {"barcodes", Json::object()},

                    {"outputs", Json::object()}
                };

                for (
                    const auto& [stream, parsed]
                    : result.stream_results
                ) {

                    for (
                        const auto& component
                        : parsed.components
                    ) {

                        example["components"].push_back({

                            {"stream", stream},

                            {"id", component.id},

                            {"begin", component.begin},

                            {"end", component.end},

                            {"distance", component.distance}
                        });
                    }
                }

                for (
                    const auto& [role, barcode]
                    : result.barcodes
                ) {

                    example["barcodes"][role] = {

                        {"observed",
                            barcode.observed_sequence},

                        {"corrected",
                            barcode.matching_sequence},

                        {"distance", barcode.distance}
                    };
                }

                for (
                    const auto& [name, output]
                    : result.output_reads
                ) {

                    example["outputs"][name] = {

                        {"sequence", output.sequence},

                        {"length", output.sequence.size()}
                    };
                }

                examples.push_back(
                    std::move(example)
                );
            }

            aggregation_seconds +=
                std::chrono::duration<double>(
                    Clock::now() - aggregation_start
                ).count();

            if (physical_records % 10000 == 0) {

                std::cerr
                    << "Processed: "
                    << physical_records

                    << " | Assigned: "
                    << assigned

                    << " | Fraction: "
                    << static_cast<double>(assigned)
                        / physical_records

                    << '\n';
            }
        }

        const double total_seconds =
            std::chrono::duration<double>(
                Clock::now() - processing_start
            ).count();

        Json report = {

            {"mode", mode.name},

            {"input_file", input_file.string()},

            {"compiled_assay", compiled},

            {"physical_records", physical_records},

            {"attempted", attempted},

            {"assigned", assigned},

            {"retained_bases", retained_bases},

            {"input_status", input_status},

            {"exact_fast_path_streams",
                exact_fast_path_streams},


            {"assay_status", assay_status},

            {"failure_locations", failure_locations},

            {"trim_status", trim_status},

            {"trim_event_counts", trim_event_counts},

            {"trim_bases_removed", trim_bases_removed},

            {"read_groups", read_groups},

            {"barcode_observations_with_N",
                barcode_observations_with_N},

            {"observed_barcode_combinations",
                combinations.size()},

            {"raw_lengths",
                histogram_summary(raw_lengths)},

            {"architecture_scores",
                histogram_json(architecture_scores)},

            {"candidate_extensions",
                histogram_summary(candidate_extensions)},

            {"active_states",
                histogram_summary(active_states)},

            {"examples", examples},

            {"timing", {

                {"initialization_seconds",
                    initialization_seconds},

                {"processing_seconds",
                    total_seconds},

                {"reading_seconds",
                    reading_seconds},

                {"assay_seconds",
                    assay_seconds},

                {"aggregation_seconds",
                    aggregation_seconds},

                {"physical_records_per_second",
                    physical_records / total_seconds}
            }}
        };

        report["profiling"] = profile_summary();

        report["assigned_fraction_physical"] =
            physical_records
            ? static_cast<double>(assigned)
                / physical_records
            : 0.0;

        report["assigned_fraction_attempted"] =
            attempted
            ? static_cast<double>(assigned)
                / attempted
            : 0.0;

        for (
            const auto& [role, counts]
            : barcode_counts
        ) {

            report["barcodes"][role] = {

                {"observed_unique_barcodes",
                    counts.size()},

                {"distances",
                    histogram_json(
                        barcode_distances.at(role)
                    )},

                {"observed_lengths",
                    histogram_json(
                        barcode_observed_lengths.at(role)
                    )},

                {"counts", counts}
            };
        }

        for (
            const auto& [component, histogram]
            : component_lengths
        ) {

            report["component_lengths"][component] =
                histogram_json(histogram);
        }

        for (
            const auto& [component, histogram]
            : component_distances
        ) {

            report["component_distances"][component] =
                histogram_json(histogram);
        }

        for (
            const auto& [name, histogram]
            : retained_lengths
        ) {

            report["retained_lengths"][name] =
                histogram_summary(histogram);
        }

        std::cout
            << report.dump(4)
            << '\n';

        return 0;

    } catch (const std::exception& error) {

        std::cerr
            << "ERROR: "
            << error.what()
            << '\n';

        return 1;
    }
}
