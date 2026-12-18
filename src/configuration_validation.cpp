#include "unidex/configuration_validation.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <regex>
#include <set>

namespace unidex {

namespace {

using Json = nlohmann::json;


// Return a field without modifying the input object.

Json field(
    const Json& object,
    const std::string& key
)
{
    if (!object.is_object()
        || !object.contains(key)) {

        return nullptr;
    }

    return object.at(key);
}


bool nonnegative_integer(const Json& value)
{
    if (value.is_number_unsigned()) {
        return true;
    }

    return value.is_number_integer()
        && value.get<long long>() >= 0;
}


bool positive_integer(const Json& value)
{
    return nonnegative_integer(value)
        && value.get<double>() > 0;
}


bool nonempty_string(const Json& value)
{
    return value.is_string()
        && !value.get<std::string>().empty();
}


// Validate exact, Hamming and edit-distance settings.

void validate_matching(
    const Json& matching,
    std::size_t shortest_sequence,
    const std::string& mode,
    const std::string& path,
    ValidationReport& report
)
{
    if (!matching.is_object()) {

        report.error(
            mode,
            path,
            "Matching settings must be an object"
        );

        return;
    }

    const auto metric =
        field(matching, "distance_metric");

    const auto distance =
        field(matching, "max_distance");

    if (
        metric != "exact"
        && metric != "hamming"
        && metric != "edit"
    ) {

        report.error(
            mode,
            path + ".distance_metric",
            "Expected exact, hamming or edit"
        );
    }

    if (!nonnegative_integer(distance)) {

        report.error(
            mode,
            path + ".max_distance",
            "Expected a nonnegative integer"
        );

        return;
    }

    if (metric == "exact" && distance != 0) {

        report.error(
            mode,
            path + ".max_distance",
            "Exact matching requires distance zero"
        );
    }

    if (
        shortest_sequence > 0
        && distance.get<double>()
            >= static_cast<double>(shortest_sequence)
    ) {

        report.error(
            mode,
            path + ".max_distance",
            "Matching distance must be smaller than "
            "the shortest target sequence"
        );
    }
}


// Barcode validation.

void validate_barcodes(
    const ResolvedMode& mode,
    ValidationReport& report
)
{
    for (
        const auto& [role, barcode]
        : mode.barcodes
    ) {

        const auto path =
            "barcodes." + role;

        const auto matching =
            field(
                barcode.configuration,
                "matching"
            );

        if (barcode.source_type == "sequence") {

            if (
                !barcode.whitelist
                || barcode.whitelist->entries.empty()
                || barcode.whitelist->length_counts.empty()
            ) {

                report.error(
                    mode.name,
                    path,
                    "Sequence barcode has no whitelist"
                );

                continue;
            }

            const auto shortest =
                barcode.whitelist
                    ->length_counts.begin()->first;

            validate_matching(
                matching,
                shortest,
                mode.name,
                path + ".matching",
                report
            );

        } else {

            validate_matching(
                matching,
                0,
                mode.name,
                path + ".matching",
                report
            );

            if (
                field(matching, "distance_metric")
                    != "exact"
                || field(matching, "max_distance") != 0
            ) {

                report.error(
                    mode.name,
                    path + ".matching",
                    "Metadata barcodes require exact matching"
                );
            }

            if (
                barcode.source_type
                == "alignment_tag"
            ) {

                const auto source =
                    field(
                        barcode.configuration,
                        "source"
                    );

                const auto tag =
                    field(source, "tag");

                static const std::regex tag_pattern(
                    "^[A-Za-z][A-Za-z0-9]$"
                );

                if (
                    !tag.is_string()
                    || !std::regex_match(
                        tag.get<std::string>(),
                        tag_pattern
                    )
                ) {

                    report.error(
                        mode.name,
                        path + ".source.tag",
                        "Invalid SAM/BAM/CRAM tag name"
                    );
                }
            }
        }
    }
}


// Adapter validation.

void validate_adapters(
    const ResolvedMode& mode,
    ValidationReport& report
)
{
    const auto adapters =
        field(mode.configuration, "adapters");

    if (adapters.is_null()) {
        return;
    }

    if (!adapters.is_object()) {

        report.error(
            mode.name,
            "adapters",
            "Expected named adapter definitions"
        );

        return;
    }

    for (
        const auto& [name, adapter]
        : adapters.items()
    ) {

        const auto path =
            "adapters." + name;

        auto sequences =
            field(adapter, "sequences");

        // Also allow a single sequence declaration.

        if (
            sequences.is_null()
            && nonempty_string(
                field(adapter, "sequence")
            )
        ) {

            sequences = Json::array({
                adapter.at("sequence")
            });
        }

        if (
            !sequences.is_array()
            || sequences.empty()
        ) {

            report.error(
                mode.name,
                path + ".sequences",
                "Adapter requires at least one sequence"
            );

            continue;
        }

        std::size_t shortest =
            std::numeric_limits<std::size_t>::max();

        for (const auto& sequence : sequences) {

            try {

                const auto normalized =
                    normalize_sequence(
                        sequence.get<std::string>()
                    );

                shortest = std::min(
                    shortest,
                    normalized.size()
                );

            } catch (const std::exception& error) {

                report.error(
                    mode.name,
                    path + ".sequences",
                    error.what()
                );
            }
        }

        if (
            shortest
            == std::numeric_limits<std::size_t>::max()
        ) {
            continue;
        }

        const auto matching =
            field(adapter, "matching");

        validate_matching(
            matching,
            shortest,
            mode.name,
            path + ".matching",
            report
        );

        const auto overlap =
            field(matching, "minimum_overlap");

        if (
            !positive_integer(overlap)
            || overlap.get<double>()
                > static_cast<double>(shortest)
        ) {

            report.error(
                mode.name,
                path + ".matching.minimum_overlap",
                "Overlap must be positive and no greater "
                "than the shortest adapter sequence"
            );
        }
    }
}


// Basic architecture and output reference validation.

void validate_architecture(
    const ResolvedMode& mode,
    ValidationReport& report
)
{
    const auto structure =
        field(mode.configuration, "read_structure");

    if (
        !structure.is_object()
        || structure.empty()
    ) {

        report.error(
            mode.name,
            "read_structure",
            "Expected at least one read stream"
        );

        return;
    }

    std::map<std::string, std::size_t> component_counts;

    for (
        const auto& [stream, components]
        : structure.items()
    ) {

        const auto path =
            "read_structure." + stream;

        if (
            !components.is_array()
            || components.empty()
        ) {

            report.error(
                mode.name,
                path,
                "Read stream requires components"
            );

            continue;
        }

        std::set<std::string> stream_ids;

        for (
            std::size_t i = 0;
            i < components.size();
            ++i
        ) {

            const auto& component = components[i];

            const auto component_path =
                path + "." + std::to_string(i);

            if (!component.is_object()) {

                report.error(
                    mode.name,
                    component_path,
                    "Expected a component object"
                );

                continue;
            }

            const auto type =
                field(component, "type");

            if (!nonempty_string(type)) {

                report.error(
                    mode.name,
                    component_path + ".type",
                    "Missing component type"
                );
            }

            if (component.contains("id")) {

                const auto id =
                    field(component, "id");

                if (!nonempty_string(id)) {

                    report.error(
                        mode.name,
                        component_path + ".id",
                        "Invalid component identifier"
                    );

                    continue;
                }

                const auto name =
                    id.get<std::string>();

                if (!stream_ids.insert(name).second) {

                    report.error(
                        mode.name,
                        component_path + ".id",
                        "Repeated component ID: " + name
                    );
                }

                ++component_counts[name];
            }
        }
    }

    const auto outputs =
        field(mode.configuration, "output_reads");

    if (
        !outputs.is_object()
        || outputs.empty()
    ) {

        report.error(
            mode.name,
            "output_reads",
            "Expected named output-read definitions"
        );

        return;
    }

    for (
        const auto& [read, definition]
        : outputs.items()
    ) {

        const auto path =
            "output_reads." + read;

        const auto components =
            field(definition, "components");

        if (
            !components.is_array()
            || components.empty()
        ) {

            report.error(
                mode.name,
                path + ".components",
                "Output read requires component references"
            );

            continue;
        }

        for (const auto& component : components) {

            if (!nonempty_string(component)) {

                report.error(
                    mode.name,
                    path + ".components",
                    "Invalid component reference"
                );

                continue;
            }

            const auto id =
                component.get<std::string>();

            const auto count =
                component_counts[id];

            if (count != 1) {

                report.error(
                    mode.name,
                    path + ".components",
                    count == 0
                        ? "Unknown component: " + id
                        : "Ambiguous component: " + id
                );
            }
        }
    }
}


// Additional architecture consistency checks.

void validate_architecture_consistency(
    const ResolvedMode& mode,
    ValidationReport& report
)
{
    const auto structure =
        field(mode.configuration, "read_structure");

    const std::set<std::string> supported_types = {
        "barcode",
        "adapter",
        "insert",
        "discard",
        "umi",
        "metadata"
    };

    if (structure.is_object()) {

        for (
            const auto& [stream, components]
            : structure.items()
        ) {

            if (!components.is_array()) {
                continue;
            }

            std::set<std::string> closed_groups;

            std::string active_group;

            for (
                std::size_t i = 0;
                i < components.size();
                ++i
            ) {

                const auto& component =
                    components.at(i);

                if (!component.is_object()) {
                    continue;
                }

                const auto path =
                    "read_structure."
                    + stream
                    + "."
                    + std::to_string(i);

                const auto type =
                    field(component, "type");

                if (
                    type.is_string()
                    && !supported_types.contains(
                        type.get<std::string>()
                    )
                ) {

                    report.error(
                        mode.name,
                        path + ".type",
                        "Unsupported component type: "
                        + type.get<std::string>()
                    );
                }

                const auto group_value =
                    field(component, "joint_group");

                std::string group;

                if (!group_value.is_null()) {

                    if (!nonempty_string(group_value)) {

                        report.error(
                            mode.name,
                            path + ".joint_group",
                            "Invalid joint recognition group"
                        );

                    } else {

                        group =
                            group_value.get<std::string>();
                    }
                }

                if (group != active_group) {

                    if (!active_group.empty()) {

                        closed_groups.insert(
                            active_group
                        );
                    }

                    if (
                        !group.empty()
                        && closed_groups.contains(group)
                    ) {

                        report.error(
                            mode.name,
                            path + ".joint_group",
                            "Noncontiguous joint recognition "
                            "group: " + group
                        );
                    }

                    active_group = group;
                }
            }
        }
    }

    const auto outputs =
        field(mode.configuration, "output_reads");

    const auto trimming =
        field(mode.configuration, "trimming");

    if (
        outputs.is_object()
        && trimming.is_object()
    ) {

        for (
            const auto& [read, definition]
            : trimming.items()
        ) {

            if (!outputs.contains(read)) {

                report.error(
                    mode.name,
                    "trimming." + read,
                    "Trimming refers to an undefined "
                    "output read"
                );
            }
        }
    }
}


// Validate references to named barcode and adapter definitions.

void validate_architecture_references(
    const ResolvedMode& mode,
    ValidationReport& report
)
{
    const auto& cfg = mode.configuration;

    const auto structure =
        field(cfg, "read_structure");

    const auto adapters =
        field(cfg, "adapters");

    auto check_adapter =
        [&](const Json& id, const std::string& path) {

            if (!nonempty_string(id)) {

                report.error(
                    mode.name,
                    path,
                    "Missing or invalid adapter identifier"
                );

                return;
            }

            const auto name = id.get<std::string>();

            if (
                !adapters.is_object()
                || !adapters.contains(name)
            ) {

                report.error(
                    mode.name,
                    path,
                    "Unknown adapter definition: " + name
                );
            }
        };

    if (structure.is_object()) {

        for (
            const auto& [stream, components]
            : structure.items()
        ) {

            if (!components.is_array()) {
                continue;
            }

            for (
                std::size_t i = 0;
                i < components.size();
                ++i
            ) {

                const auto& component =
                    components.at(i);

                if (!component.is_object()) {
                    continue;
                }

                const auto path =
                    "read_structure."
                    + stream
                    + "."
                    + std::to_string(i);

                const auto type =
                    field(component, "type");

                const auto id =
                    field(component, "id");

                if (type == "barcode") {

                    if (!nonempty_string(id)) {

                        report.error(
                            mode.name,
                            path + ".id",
                            "Barcode component requires an ID"
                        );

                    } else {

                        const auto name =
                            id.get<std::string>();

                        const auto it =
                            mode.barcodes.find(name);

                        if (it == mode.barcodes.end()) {

                            report.error(
                                mode.name,
                                path + ".id",
                                "Unknown barcode definition: "
                                + name
                            );

                        } else if (
                            it->second.source_type
                            != "sequence"
                        ) {

                            report.error(
                                mode.name,
                                path + ".id",
                                "Read barcode component must "
                                "reference a sequence-derived role"
                            );
                        }
                    }
                }

                if (type == "adapter") {

                    check_adapter(
                        id,
                        path + ".id"
                    );
                }

                const auto end =
                    field(component, "end");

                if (end.is_object()) {

                    const auto method =
                        field(end, "method");

                    if (
                        method == "adapter_or_read_end"
                        || end.contains("adapter")
                    ) {

                        check_adapter(
                            field(end, "adapter"),
                            path + ".end.adapter"
                        );
                    }
                }

                if (
                    type == "discard"
                    || type == "umi"
                    || type == "metadata"
                ) {

                    const auto length =
                        field(component, "length");

                    if (!positive_integer(length)) {

                        report.error(
                            mode.name,
                            path + ".length",
                            "Expected a positive fixed length"
                        );
                    }
                }
            }
        }
    }

    const auto trimming =
        field(cfg, "trimming");

    if (trimming.is_object()) {

        for (const auto& [read, trim] : trimming.items()) {

            if (!trim.is_object()) {
                continue;
            }

            const auto cleanup =
                field(trim, "internal_adapter_cleanup");

            if (
                cleanup.is_object()
                && field(cleanup, "enabled") == true
            ) {

                const auto references =
                    field(cleanup, "adapters");

                const auto path =
                    "trimming."
                    + read
                    + ".internal_adapter_cleanup.adapters";

                if (
                    !references.is_array()
                    || references.empty()
                ) {

                    report.error(
                        mode.name,
                        path,
                        "Enabled cleanup requires adapter references"
                    );

                } else {

                    for (const auto& reference : references) {

                        check_adapter(
                            reference,
                            path
                        );
                    }
                }
            }
        }
    }
}


// Trimming validation.

void validate_trimming(
    const ResolvedMode& mode,
    ValidationReport& report
)
{
    const auto trimming =
        field(mode.configuration, "trimming");

    if (!trimming.is_object()) {

        report.error(
            mode.name,
            "trimming",
            "Expected materialized trimming definitions"
        );

        return;
    }

    for (
        const auto& [read, trim]
        : trimming.items()
    ) {

        const auto path =
            "trimming." + read;

        for (
            const auto* key
            : {
                "minimum_length",
                "trim_5prime",
                "trim_3prime"
            }
        ) {

            if (
                !nonnegative_integer(
                    field(trim, key)
                )
            ) {

                report.error(
                    mode.name,
                    path + "." + key,
                    "Expected a nonnegative integer"
                );
            }
        }

        const auto minimum =
            field(trim, "minimum_length");

        const auto maximum =
            field(trim, "maximum_length");

        if (
            !maximum.is_null()
            && !nonnegative_integer(maximum)
        ) {

            report.error(
                mode.name,
                path + ".maximum_length",
                "Expected null or a nonnegative integer"
            );

        } else if (
            nonnegative_integer(minimum)
            && nonnegative_integer(maximum)
            && maximum.get<double>()
                < minimum.get<double>()
        ) {

            report.error(
                mode.name,
                path + ".maximum_length",
                "Maximum length is smaller than minimum"
            );
        }

        const auto quality =
            field(trim, "quality_trimming");

        if (!quality.is_null()) {

            if (
                !field(quality, "enabled")
                    .is_boolean()
            ) {

                report.error(
                    mode.name,
                    path + ".quality_trimming.enabled",
                    "Expected a Boolean"
                );

            } else if (quality.at("enabled") == true) {

                if (
                    !nonnegative_integer(
                        field(
                            quality,
                            "minimum_quality"
                        )
                    )
                ) {

                    report.error(
                        mode.name,
                        path + ".quality_trimming",
                        "Invalid minimum quality"
                    );
                }

                if (
                    field(quality, "method")
                        == "sliding_window"
                    && !positive_integer(
                        field(quality, "window_size")
                    )
                ) {

                    report.error(
                        mode.name,
                        path + ".quality_trimming",
                        "Invalid sliding-window size"
                    );
                }
            }
        }
    }
}


// Shared processing and input compatibility.

void validate_processing(
    const ResolvedMode& mode,
    ValidationReport& report
)
{
    const auto processing =
        field(mode.configuration, "processing");

    if (
        !positive_integer(
            field(processing, "threads")
        )
    ) {

        report.error(
            mode.name,
            "processing.threads",
            "Total thread budget must be positive"
        );
    }

    const auto policy =
        field(processing, "mode_assignment");

    if (
        policy != "all"
        && policy != "first"
        && policy != "unique"
    ) {

        report.error(
            mode.name,
            "processing.mode_assignment",
            "Expected all, first or unique"
        );
    }
}


void validate_shared_settings(
    const ResolvedRun& run,
    ValidationReport& report
)
{
    if (run.modes.empty()) {

        report.error(
            "",
            "modes",
            "No resolved modes"
        );

        return;
    }

    const auto baseline_processing =
        field(
            run.modes.front().configuration,
            "processing"
        );

    for (const auto& mode : run.modes) {

        if (
            field(mode.configuration, "processing")
            != baseline_processing
        ) {

            report.error(
                mode.name,
                "processing",
                "Run-wide processing settings must agree "
                "across modes"
            );
        }
    }

    // Compare all explicit platforms and formats.
    // An auto setting does not establish compatibility.

    for (
        const auto* key
        : {"platform", "format"}
    ) {

        std::set<std::string> explicit_values;

        for (const auto& mode : run.modes) {

            const auto input =
                field(mode.configuration, "input");

            const auto value =
                field(input, key);

            if (!nonempty_string(value)) {

                report.error(
                    mode.name,
                    std::string("input.") + key,
                    "Missing input setting"
                );

                continue;
            }

            if (value != "auto") {

                explicit_values.insert(
                    value.get<std::string>()
                );
            }
        }

        if (explicit_values.size() > 1) {

            report.error(
                "",
                std::string("input.") + key,
                "Incompatible shared input settings "
                "across selected modes"
            );
        }
    }
}

}  // anonymous namespace


// Validation report methods.

void ValidationReport::error(
    const std::string& mode,
    const std::string& path,
    const std::string& message
)
{
    issues.push_back({
        "error", mode, path, message
    });
}


void ValidationReport::warning(
    const std::string& mode,
    const std::string& path,
    const std::string& message
)
{
    issues.push_back({
        "warning", mode, path, message
    });
}


std::size_t ValidationReport::error_count() const
{
    return std::count_if(
        issues.begin(),
        issues.end(),
        [](const ValidationIssue& issue) {
            return issue.severity == "error";
        }
    );
}


std::size_t ValidationReport::warning_count() const
{
    return std::count_if(
        issues.begin(),
        issues.end(),
        [](const ValidationIssue& issue) {
            return issue.severity == "warning";
        }
    );
}


bool ValidationReport::passed() const
{
    return error_count() == 0;
}


nlohmann::json ValidationReport::summary() const
{
    Json details = Json::array();

    for (const auto& issue : issues) {

        details.push_back({

            {"severity", issue.severity},

            {"mode", issue.mode},

            {"path", issue.path},

            {"message", issue.message}
        });
    }

    return {

        {"status",
            passed()
                ? "configuration_checks_passed"
                : "configuration_checks_failed"},

        {"passed", passed()},

        {"execution_ready", false},

        {"scope", "initial_semantic_checks"},

        {"error_count", error_count()},

        {"warning_count", warning_count()},

        {"issues", details}
    };
}


ValidationReport validate_configuration(
    const ResolvedRun& run
)
{
    ValidationReport report;

    for (const auto& mode : run.modes) {

        const auto input = field(mode.configuration, "input");
        const auto structure = field(mode.configuration, "read_structure");
        if (field(input, "platform") == "ultima") {
            if (field(input, "format") != "cram" || field(input, "layout") != "single_end" ||
                field(input, "required_streams") != Json::array({"R1"}) ||
                !structure.is_object() || structure.size() != 1 || !structure.contains("R1")) {
                report.error(mode.name, "input", "Current Ultima supports single-end CRAM with R1 only");
            }
        }
        validate_barcodes(mode, report);

        validate_adapters(mode, report);

        validate_architecture(mode, report);

        validate_architecture_consistency(mode, report);

        validate_architecture_references(mode, report);

        validate_trimming(mode, report);

        validate_processing(mode, report);
    }

    validate_shared_settings(run, report);

    return report;
}

}  // namespace unidex
