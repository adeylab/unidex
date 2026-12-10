#pragma once

#include "unidex/assay_compiler.hpp"
#include "unidex/executable_assay.hpp"
#include "unidex/resolved_configuration.hpp"

#include <algorithm>
#include <cstdint>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>

namespace unidex {

inline nlohmann::json qualify_molecules(
    const ResolvedMode& mode,
    std::size_t samples = 256
)
{
    using Json = nlohmann::json;

    const auto& config = mode.configuration;

    AssayCompilerOptions options;

    // Qualification has no physical input manifest.
    // Synthetic RG identities exercise the metadata path,
    // not actual manifest membership.

    const std::string synthetic_rg = "QUALIFICATION_RG";

    options.allowed_read_groups.insert(synthetic_rg);

    const auto definition =
        compile_assay(mode, options);

    ExecutableAssay assay(definition);

    const auto& structure =
        config.at("read_structure");

    const auto& adapters =
        config.at("adapters");

    const auto trimming =
        config.value("trimming", Json::object());

    std::mt19937_64 random(20261210);

    auto random_dna = [&](std::size_t length)
    {
        static const std::string alphabet = "ACGT";

        std::string sequence;

        sequence.reserve(length);

        for (std::size_t i = 0; i < length; ++i) {

            sequence.push_back(
                alphabet[random() % 4]
            );
        }

        return sequence;
    };

    Json results = Json::object();

    Json examples = Json::array();

    for (const std::string scenario : {

        "exact_structure",

        "single_barcode_substitution",

        "distal_adapter_present"

    }) {

        std::uint64_t tested = 0;

        std::uint64_t correct = 0;

        std::uint64_t rejected = 0;

        std::uint64_t incorrect_barcode = 0;

        std::uint64_t incorrect_insert = 0;

        std::map<std::string, std::uint64_t> outcomes;

        for (std::size_t trial = 0; trial < samples; ++trial) {

            SequencingBundle bundle;

            bundle.ordinal = trial + 1;

            bundle.identity =
                "qualification_" + std::to_string(trial + 1);

            std::map<std::string, std::string>
                expected_barcodes;

            std::map<std::string, std::string>
                expected_outputs;

            bool mutated = false;

            bool distal_present = false;

            std::vector<std::string> sequence_roles;

            for (const auto& [role, barcode] : mode.barcodes) {

                if (barcode.whitelist) {

                    sequence_roles.push_back(role);

                } else {

                    expected_barcodes[role] = synthetic_rg;
                }
            }

            const auto mutation_role =
                sequence_roles.empty()
                ? std::string("")
                : sequence_roles[
                    trial % sequence_roles.size()
                ];

            for (const auto& stream :
                config.at("input").at("required_streams")
            ) {

                const auto name = stream.get<std::string>();

                SequencingRecord record;

                record.ordinal = bundle.ordinal;

                record.name = bundle.identity;

                record.read_group = synthetic_rg;

                std::string sequence;

                for (const auto& component :
                    structure.at(name)
                ) {

                    const auto type =
                        component.at("type")
                            .get<std::string>();

                    const auto id =
                        component.at("id")
                            .get<std::string>();

                    if (type == "barcode") {

                        const auto role =
                            component.value("barcode", id);

                        const auto& entries =
                            mode.barcodes.at(role)
                                .whitelist->entries;

                        const auto& entry =
                            entries[random() % entries.size()];

                        auto observed =
                            entry.matching_sequence;

                        expected_barcodes[role] =
                            entry.matching_sequence;

                        if (
                            scenario == "single_barcode_substitution"
                            && role == mutation_role
                        ) {

                            const auto position =
                                random() % observed.size();

                            const auto current =
                                observed[position];

                            char replacement = current;

                            while (replacement == current) {

                                replacement =
                                    "ACGT"[random() % 4];
                            }

                            observed[position] = replacement;

                            mutated = true;
                        }

                        sequence += observed;

                    } else if (type == "adapter") {

                        const auto adapter =
                            component.value("adapter", id);

                        const auto& sequences =
                            adapters.at(adapter).at("sequences");

                        sequence += sequences.at(
                            random() % sequences.size()
                        ).get<std::string>();

                    } else if (
                        type == "umi"
                        || type == "discard"
                    ) {

                        sequence += random_dna(
                            component.at("length")
                                .get<std::size_t>()
                        );

                    } else if (type == "insert") {

                        std::string output_name;

                        for (
                            const auto& [read, settings]
                            : config.at("output_reads").items()
                        ) {

                            const auto& members =
                                settings.at("components");

                            if (
                                members.size() == 1
                                && members.at(0) == id
                            ) {

                                output_name = read;

                                break;
                            }
                        }

                        if (output_name.empty()) {

                            throw std::runtime_error(
                                "Qualification cannot identify "
                                "output insert: " + id
                            );
                        }

                        const auto settings =
                            trimming.value(
                                output_name,
                                Json::object()
                            );

                        const auto left =
                            settings.value(
                                "trim_5prime",
                                std::size_t{0}
                            );

                        const auto right =
                            settings.value(
                                "trim_3prime",
                                std::size_t{0}
                            );

                        const auto minimum =
                            std::max<std::size_t>(
                                1,
                                settings.value(
                                    "minimum_length",
                                    std::size_t{0}
                                )
                            );

                        auto retained_length =
                            std::max<std::size_t>(
                                minimum + 10, 50
                            );

                        if (
                            settings.contains("maximum_length")
                            && !settings.at("maximum_length").is_null()
                        ) {

                            retained_length =
                                std::min(
                                    retained_length,
                                    settings.at("maximum_length")
                                        .get<std::size_t>()
                                );
                        }

                        auto insert = random_dna(
                            retained_length + left + right
                        );

                        expected_outputs[output_name] =
                            insert.substr(left, retained_length);

                        sequence += insert;

                        if (
                            scenario == "distal_adapter_present"
                            && component.contains("end")
                        ) {

                            const auto& end =
                                component.at("end");

                            if (
                                end.value(
                                    "method", std::string("")
                                ) == "adapter_or_read_end"
                            ) {

                                const auto adapter =
                                    end.at("adapter")
                                        .get<std::string>();

                                sequence += adapters.at(adapter)
                                    .at("sequences")
                                    .at(0)
                                    .get<std::string>();

                                distal_present = true;
                            }
                        }
                    }
                }

                record.sequence = sequence;

                record.qualities =
                    std::vector<std::uint8_t>(
                        sequence.size(), 40
                    );

                bundle.streams.emplace(
                    name, std::move(record)
                );
            }

            if (
                scenario == "single_barcode_substitution"
                && !mutated
            ) {

                continue;
            }

            if (
                scenario == "distal_adapter_present"
                && !distal_present
            ) {

                continue;
            }

            ++tested;

            const auto result =
                assay.process(bundle);

            auto diagnostic = [&](
                const std::string& reason
            ) {

                Json detail = {

                    {"scenario", scenario},

                    {"trial", trial},

                    {"reason", reason},

                    {"status",
                        assay_status_name(result.status)},

                    {"expected_barcodes",
                        expected_barcodes},

                    {"expected_outputs",
                        expected_outputs},

                    {"actual_outputs",
                        Json::object()},

                    {"input_sequences",
                        Json::object()},

                    {"actual_barcodes",
                        Json::object()},

                    {"parsed_components",
                        Json::object()},

                    {"trimming",
                        Json::object()}
                };

                for (
                    const auto& [name, record]
                    : bundle.streams
                ) {

                    detail["input_sequences"][name] =
                        record.sequence;
                }

                for (
                    const auto& [name, record]
                    : result.output_reads
                ) {

                    detail["actual_outputs"][name] =
                        record.sequence;
                }

                for (
                    const auto& [role, barcode]
                    : result.barcodes
                ) {

                    detail["actual_barcodes"][role] = {

                        {"matching_sequence",
                            barcode.matching_sequence},

                        {"observed_sequence",
                            barcode.observed_sequence},

                        {"distance",
                            barcode.distance}
                    };
                }

                for (
                    const auto& [stream, parsed]
                    : result.stream_results
                ) {

                    auto components = Json::array();

                    for (
                        const auto& component
                        : parsed.components
                    ) {

                        components.push_back({

                            {"id", component.id},

                            {"begin", component.begin},

                            {"end", component.end},

                            {"distance", component.distance}
                        });
                    }

                    detail["parsed_components"][stream] =
                        std::move(components);
                }

                for (
                    const auto& [name, trimmed]
                    : result.trim_results
                ) {

                    auto events = Json::array();

                    for (
                        const auto& event
                        : trimmed.events
                    ) {

                        events.push_back({

                            {"bases_removed",
                                event.bases_removed()}
                        });
                    }

                    detail["trimming"][name] = {

                        {"status",
                            trim_status_name(trimmed.status)},

                        {"total_bases_removed",
                            trimmed.bases_removed()},

                        {"events", events}
                    };
                }

                return detail;
            };

            ++outcomes[assay_status_name(result.status)];

            if (!result.assigned()) {

                ++rejected;

                if (examples.size() < 100) {

                    examples.push_back(
                        diagnostic("molecule rejected")
                    );
                }

                continue;
            }

            bool barcodes_correct = true;

            for (const auto& [role, expected] : expected_barcodes) {

                const auto found = result.barcodes.find(role);

                if (
                    found == result.barcodes.end()
                    || found->second.matching_sequence != expected
                ) {

                    barcodes_correct = false;
                }
            }

            if (!barcodes_correct) {

                ++incorrect_barcode;

                if (examples.size() < 100) {

                    examples.push_back(
                        diagnostic(
                            "incorrect barcode identity"
                        )
                    );
                }

                continue;
            }

            bool inserts_correct = true;

            for (const auto& [read, expected] : expected_outputs) {

                const auto found = result.output_reads.find(read);

                if (
                    found == result.output_reads.end()
                    || found->second.sequence != expected
                ) {

                    inserts_correct = false;
                }
            }

            if (!inserts_correct) {

                ++incorrect_insert;

                if (examples.size() < 100) {

                    examples.push_back(
                        diagnostic(
                            "unexpected retained insert"
                        )
                    );
                }

                continue;
            }

            ++correct;
        }

        results[scenario] = {

            {"tested", tested},

            {"correct", correct},

            {"rejected", rejected},

            {"incorrect_barcode", incorrect_barcode},

            {"incorrect_insert", incorrect_insert},

            {"outcomes", outcomes},

            {"correct_fraction",
                tested
                ? Json(double(correct) / tested)
                : Json(nullptr)}
        };
    }

    const auto& exact =
        results.at("exact_structure");

    const bool passed =

        exact.at("tested").get<std::uint64_t>() > 0

        && exact.at("correct_fraction").get<double>() >= 0.95

        && exact.at("incorrect_barcode") == 0

        && results.at("single_barcode_substitution")
            .at("incorrect_barcode") == 0;

    return {

        {"schema_version", 1},

        {"mode", mode.name},

        {"scope", "native_synthetic_molecular_assay"},

        {"samples_per_scenario", samples},

        {"passed", passed},

        {"scenarios", results},

        {"diagnostic_examples", examples},

        {"metadata_scope",
            "synthetic identities; no physical manifest"}
    };
}

} // namespace unidex
