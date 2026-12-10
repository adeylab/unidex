#include "unidex/assay_compiler.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

using Json = nlohmann::json;


void require(
    bool condition,
    const std::string& message
)
{
    if (!condition) {

        throw std::invalid_argument(
            "Assay compilation: " + message
        );
    }
}


void check_keys(
    const Json& object,
    const std::set<std::string>& supported,
    const std::string& context
)
{
    require(
        object.is_object(),
        context + " must be an object"
    );

    for (
        auto it = object.begin();
        it != object.end();
        ++it
    ) {

        require(
            supported.contains(it.key()),
            context + ": unsupported field "
                + it.key()
        );
    }
}


std::size_t nonnegative(
    const Json& value,
    const std::string& context
)
{
    require(
        value.is_number_unsigned()
        || (
            value.is_number_integer()
            && value.get<std::int64_t>() >= 0
        ),
        context + " must be a nonnegative integer"
    );

    return value.get<std::size_t>();
}


std::size_t size_setting(
    const Json& object,
    const std::string& key,
    std::size_t fallback
)
{
    if (!object.contains(key)) {
        return fallback;
    }

    return nonnegative(
        object.at(key), key
    );
}


BarcodeDistanceMetric metric_from_string(
    const std::string& value
)
{
    if (value == "exact") {
        return BarcodeDistanceMetric::Exact;
    }

    if (value == "hamming") {
        return BarcodeDistanceMetric::Hamming;
    }

    if (value == "edit") {
        return BarcodeDistanceMetric::Edit;
    }

    throw std::invalid_argument(
        "Unsupported distance metric: " + value
    );
}


const char* metric_name(
    BarcodeDistanceMetric metric
)
{
    switch (metric) {

        case BarcodeDistanceMetric::Exact:
            return "exact";

        case BarcodeDistanceMetric::Hamming:
            return "hamming";

        case BarcodeDistanceMetric::Edit:
            return "edit";
    }

    throw std::logic_error("Unknown distance metric");
}


BarcodeMatcherOptions barcode_options(
    const Json& definition
)
{
    const auto& matching =
        definition.at("matching");

    check_keys(
        matching,
        {"distance_metric", "max_distance"},
        "barcode matching"
    );

    BarcodeMatcherOptions result;

    result.metric = metric_from_string(
        matching.at("distance_metric")
            .get<std::string>()
    );

    result.maximum_distance = nonnegative(
        matching.at("max_distance"),
        "barcode max_distance"
    );

    require(
        definition.value(
            "ambiguous_assignment",
            std::string("reject")
        ) == "reject",

        "Only reject ambiguity policy is supported"
    );

    return result;
}


std::vector<std::size_t> observed_lengths(
    const BarcodeSet& whitelist,
    const BarcodeMatcherOptions& options,
    const Json& component,
    bool fixed_index_stream
)
{
    std::set<std::size_t> lengths;

    // Derive physical observation lengths from
    // every selected reference sequence.

    for (const auto& entry : whitelist.entries) {

        const auto length =
            entry.matching_sequence.size();

        require(length > 0, "Empty reference barcode");

        if (
            options.metric
                == BarcodeDistanceMetric::Edit
            && !fixed_index_stream
        ) {

            const auto radius =
                options.maximum_distance;

            require(
                radius < length,
                "Barcode radius exceeds supported length"
            );

            require(
                radius <=
                    std::numeric_limits<std::size_t>::max()
                    - length,
                "Barcode length overflow"
            );

            for (
                auto n = length - radius;
                n <= length + radius;
                ++n
            ) {

                lengths.insert(n);
            }

        } else {

            lengths.insert(length);
        }
    }

    // An explicit component length constrains
    // the physical observed sequence.

    if (component.contains("length")) {

        const auto length = nonnegative(
            component.at("length"),
            "component length"
        );

        require(
            length > 0,
            "Observed barcode length must be positive"
        );

        require(
            lengths.contains(length),
            "Configured observation length is incompatible "
            "with selected references and matching policy"
        );

        return {length};
    }

    if (fixed_index_stream) {

        require(
            lengths.size() == 1,

            "Variable-length fixed-cycle index whitelist "
            "requires an explicit supported observation length"
        );
    }

    require(
        !lengths.empty(),
        "No permitted barcode observation lengths"
    );

    return {
        lengths.begin(),
        lengths.end()
    };
}


std::shared_ptr<const AdapterMatcher>
compile_adapter(
    const Json& adapters,
    const std::string& id,
    bool partial = false,
    std::optional<std::size_t> distance_override =
        std::nullopt
)
{
    const auto& definition =
        adapters.at(id);

    check_keys(
        definition,
        {
            "sequences",
            "matching",
            "ambiguous_boundary"
        },
        "adapter " + id
    );

    require(
        definition.value(
            "ambiguous_boundary",
            std::string("reject")
        ) == "reject",

        "Unsupported adapter ambiguity policy: " + id
    );

    const auto& matching =
        definition.at("matching");

    check_keys(
        matching,
        {
            "distance_metric",
            "max_distance",
            "minimum_overlap"
        },
        "adapter matching " + id
    );

    AdapterMatcherOptions options;

    options.metric = metric_from_string(
        matching.at("distance_metric")
            .get<std::string>()
    );

    options.maximum_distance =
        distance_override.value_or(
            nonnegative(
                matching.at("max_distance"),
                "adapter max_distance"
            )
        );

    if (options.maximum_distance == 0) {

        options.metric =
            BarcodeDistanceMetric::Exact;
    }

    options.minimum_overlap = nonnegative(
        matching.at("minimum_overlap"),
        "adapter minimum_overlap"
    );

    options.allow_terminal_partial = partial;

    return std::make_shared<AdapterMatcher>(
        definition.at("sequences")
            .get<std::vector<std::string>>(),

        options
    );
}


void validate_component_position(
    const Json& component,
    std::size_t ordinal
)
{
    if (!component.contains("search")) {
        return;
    }

    const auto& search =
        component.at("search");

    check_keys(
        search,
        {"method", "position"},
        "structural component search"
    );

    require(
        search.value(
            "method", std::string("anchored")
        ) == "anchored",

        "Only anchored component searches "
        "are currently supported"
    );

    if (!search.contains("position")) {
        return;
    }

    const auto& position =
        search.at("position");

    const bool next =
        position == "next";

    const bool start =
        ordinal == 0
        && (
            position == "start"
            || position == 0
        );

    require(
        next || start,

        "Unsupported absolute or noncontiguous "
        "component position"
    );
}


ReadTrimOptions compile_trimming(
    const Json& configuration,
    const std::string& output_name,
    const Json& insert_definition
)
{
    ReadTrimOptions result;

    const auto& adapters =
        configuration.at("adapters");

    if (insert_definition.contains("end")) {

        const auto& end =
            insert_definition.at("end");

        check_keys(
            end,
            {"method", "adapter"},
            "insert termination"
        );

        const auto method =
            end.at("method").get<std::string>();

        if (method == "adapter_or_read_end") {

            result.distal_adapter =
                compile_adapter(
                    adapters,
                    end.at("adapter")
                        .get<std::string>(),
                    true
                );

        } else {

            require(
                method == "read_end",

                "Unsupported insert termination: "
                    + method
            );

            require(
                !end.contains("adapter"),

                "Unexpected adapter for read_end insert"
            );
        }
    }

    const auto trimming =
        configuration.value(
            "trimming",
            Json::object()
        );

    const auto settings =
        trimming.value(
            output_name,
            Json::object()
        );

    check_keys(
        settings,
        {
            "trim_5prime",
            "trim_3prime",
            "minimum_length",
            "maximum_length",
            "quality_trimming",
            "residual_trimming",
            "internal_adapter_cleanup"
        },
        "trimming " + output_name
    );

    result.trim_5prime =
        size_setting(settings, "trim_5prime", 0);

    result.trim_3prime =
        size_setting(settings, "trim_3prime", 0);

    // Existing schema permits zero. Physical
    // output writers require nonempty sequences.

    result.minimum_length =
        std::max<std::size_t>(
            1,
            size_setting(
                settings, "minimum_length", 0
            )
        );

    if (
        settings.contains("maximum_length")
        && !settings.at("maximum_length").is_null()
    ) {

        result.maximum_length = nonnegative(
            settings.at("maximum_length"),
            "maximum_length"
        );

        // Initial compiler policy:
        // maximum length means rejection.

        result.maximum_length_action =
            MaximumLengthAction::Reject;
    }

    if (settings.contains("quality_trimming")) {

        const auto& quality =
            settings.at("quality_trimming");

        check_keys(
            quality,
            {
                "enabled",
                "method",
                "ends",
                "minimum_quality",
                "window_size"
            },
            "quality trimming"
        );

        result.quality.enabled =
            quality.value("enabled", false);

        require(
            quality.value(
                "method",
                std::string("sliding_window")
            ) == "sliding_window",

            "Unsupported quality trimming method"
        );

        result.quality.trim_5prime = false;

        result.quality.trim_3prime = false;

        for (
            const auto& end
            : quality.value(
                "ends",
                std::vector<std::string>{"3prime"}
            )
        ) {

            if (end == "5prime") {

                result.quality.trim_5prime = true;

            } else if (end == "3prime") {

                result.quality.trim_3prime = true;

            } else {

                require(
                    false,
                    "Unknown quality trimming end: " + end
                );
            }
        }

        require(
            !result.quality.enabled
            || result.quality.trim_5prime
            || result.quality.trim_3prime,

            "Enabled quality trimming requires an end"
        );

        const auto q =
            size_setting(
                quality,
                "minimum_quality",
                20
            );

        require(q <= 93, "Invalid Phred threshold");

        result.quality.minimum_mean_quality =
            static_cast<std::uint8_t>(q);

        result.quality.window_size =
            size_setting(
                quality,
                "window_size",
                4
            );
    }

    if (settings.contains("residual_trimming")) {

        const auto& residual =
            settings.at("residual_trimming");

        check_keys(
            residual,
            {
                "enabled",
                "5prime_sequences",
                "3prime_sequences",
                "distance_metric",
                "max_distance",
                "max_rounds"
            },
            "residual trimming"
        );

        if (residual.value("enabled", false)) {

            ResidualTrimOptions common;

            common.metric = metric_from_string(
                residual.value(
                    "distance_metric",
                    std::string("edit")
                )
            );

            common.maximum_distance =
                size_setting(
                    residual, "max_distance", 1
                );

            common.maximum_rounds =
                size_setting(
                    residual, "max_rounds", 3
                );

            result.residual_5prime = common;

            result.residual_3prime = common;

            result.residual_5prime.sequences =
                residual.value(
                    "5prime_sequences",
                    std::vector<std::string>{}
                );

            result.residual_3prime.sequences =
                residual.value(
                    "3prime_sequences",
                    std::vector<std::string>{}
                );
        }
    }

    if (settings.contains("internal_adapter_cleanup")) {

        const auto& internal =
            settings.at("internal_adapter_cleanup");

        check_keys(
            internal,
            {
                "enabled",
                "action",
                "adapters",
                "max_distance"
            },
            "internal adapter cleanup"
        );

        if (internal.value("enabled", false)) {

            require(
                internal.at("action")
                    == "truncate_at_first_match",

                "Unsupported internal adapter cleanup"
            );

            std::optional<std::size_t> radius;

            if (internal.contains("max_distance")) {

                radius = nonnegative(
                    internal.at("max_distance"),
                    "internal max_distance"
                );
            }

            for (
                const auto& id
                : internal.at("adapters")
                    .get<std::vector<std::string>>()
            ) {

                result.internal_adapters.push_back(
                    compile_adapter(
                        adapters,
                        id,
                        false,
                        radius
                    )
                );
            }
        }
    }

    return result;
}


} // anonymous namespace


CompiledAssayDefinition compile_assay(
    const ResolvedMode& mode,
    const AssayCompilerOptions& options
)
{
    CompiledAssayDefinition result;

    result.name = mode.name;

    const auto& config =
        mode.configuration;

    const auto& structure =
        config.at("read_structure");

    const auto& adapters =
        config.at("adapters");

    const auto& input =
        config.at("input");

    require(
        !config.value(
            "annotations", Json::object()
        ).value("enabled", false),

        "Annotations are not yet supported "
        "by executable assay compilation"
    );

    const auto required_streams =
        input.at("required_streams")
            .get<std::vector<std::string>>();

    std::set<std::string> stream_names(
        required_streams.begin(),
        required_streams.end()
    );

    require(
        stream_names.size() == required_streams.size(),

        "Duplicate required stream"
    );

    for (
        auto it = structure.begin();
        it != structure.end();
        ++it
    ) {

        require(
            stream_names.contains(it.key()),

            "Read structure outside required streams: "
                + it.key()
        );
    }

    // Build shared barcode matchers once.

    std::map<
        std::string,
        std::shared_ptr<const AdaptiveBarcodeMatcher>
    > barcode_matchers;

    std::map<
        std::string,
        BarcodeMatcherOptions
    > matching_options;

    for (const auto& [role, barcode] : mode.barcodes) {

        const auto& definition =
            barcode.configuration;

        const auto matching =
            barcode_options(definition);

        if (barcode.source_type == "sequence") {

            require(
                barcode.whitelist.has_value(),

                "Missing resolved whitelist: " + role
            );

            const auto representation =
                definition.at("output_representation")
                    .get<std::string>();

            require(
                representation == "sequence"
                || representation == "canonical_sequence"
                || representation == "observed_sequence"
                || representation == "id"
                || representation == "qualified_id",

                "Unsupported barcode representation: "
                    + representation
            );

            barcode.whitelist->validate_representation(
                representation
            );

            AdaptiveMatcherOptions settings;

            settings.matching = matching;

            barcode_matchers.emplace(
                role,

                std::make_shared<AdaptiveBarcodeMatcher>(
                    *barcode.whitelist,
                    settings
                )
            );

            matching_options.emplace(role, matching);

        } else if (
            barcode.source_type == "alignment_tag"
        ) {

            require(
                matching.metric
                    == BarcodeDistanceMetric::Exact
                && matching.maximum_distance == 0,

                "Alignment metadata requires exact matching"
            );

            require(
                definition.at("output_representation")
                    == "id",

                "Unsupported metadata representation"
            );

            const auto& source =
                definition.at("source");

            check_keys(
                source,
                {
                    "type",
                    "tag",
                    "stream",
                    "validate_against_manifest"
                },
                "alignment metadata " + role
            );

            require(
                source.at("tag") == "RG",

                "Only RG alignment metadata is supported"
            );

            auto stream =
                source.value(
                    "stream", std::string("R1")
                );

            require(
                stream_names.contains(stream),

                "Metadata source stream is not required"
            );

            require(
                input.at("streams")
                    .at(stream)
                    .at("source")
                    == "alignment_sequence",

                "RG metadata requires alignment input"
            );

            const bool validate =
                source.value(
                    "validate_against_manifest",
                    false
                );

            require(
                !validate
                || !options.allowed_read_groups.empty(),

                "Manifest validation requires permitted RG values"
            );

            result.metadata_barcodes.push_back({

                role,

                stream,

                "RG",

                validate
                    ? options.allowed_read_groups
                    : std::set<std::string>{}
            });

        } else {

            require(
                false,

                "Unsupported barcode source: "
                    + barcode.source_type
            );
        }
    }

    // Compile each prescribed stream architecture.

    struct InsertLocation {

        std::string stream;

        Json definition;
    };

    std::map<std::string, InsertLocation> inserts;

    std::set<std::string> used_roles;

    for (const auto& stream : required_streams) {

        const auto& components =
            structure.at(stream);

        require(
            components.is_array()
            && !components.empty(),

            "Empty or invalid read structure: " + stream
        );

        const bool fixed_index =
            (stream == "I1" || stream == "I2")
            && components.size() == 1
            && components.at(0).at("type") == "barcode";

        std::vector<ReadComponent> compiled;

        for (
            std::size_t ordinal = 0;
            ordinal < components.size();
            ++ordinal
        ) {

            const auto& component =
                components.at(ordinal);

            const auto type =
                component.at("type")
                    .get<std::string>();

            const auto id =
                component.at("id")
                    .get<std::string>();

            std::set<std::string> supported = {

                "id",
                "type",
                "required",
                "joint_group",
                "search"
            };

            if (type == "barcode") {

                supported.insert("barcode");

                supported.insert("length");

            } else if (type == "adapter") {

                supported.insert("adapter");

            } else if (
                type == "umi" || type == "discard"
            ) {

                supported.insert("length");

            } else if (type == "insert") {

                supported.insert("end");

                supported.insert("length");
            }

            check_keys(
                component,
                supported,
                stream + "." + id
            );

            require(
                component.value("required", true),

                "Optional structural components "
                "are not yet supported"
            );

            validate_component_position(
                component, ordinal
            );

            ReadComponent entry;

            entry.id = id;

            if (type == "barcode") {

                const auto role =
                    component.value("barcode", id);

                require(
                    barcode_matchers.contains(role),

                    "Unknown sequence barcode role: "
                        + role
                );

                require(
                    used_roles.insert(role).second,

                    "Repeated barcode role is unsupported: "
                        + role
                );

                entry.type =
                    ReadComponentType::Barcode;

                entry.barcode_matcher =
                    barcode_matchers.at(role);

                const auto& resolved =
                    mode.barcodes.at(role);

                entry.observed_lengths =
                    observed_lengths(
                        *resolved.whitelist,

                        matching_options.at(role),

                        component,

                        fixed_index
                    );

                const auto representation =
                    resolved.configuration.at(
                        "output_representation"
                    );

                if (representation == "observed_sequence") {

                    entry.equivalence =
                        ComponentEquivalence::ObservedSequence;
                }

                result.barcode_bindings.push_back({

                    role,

                    stream,

                    id
                });

            } else if (type == "adapter") {

                entry.type =
                    ReadComponentType::Adapter;

                entry.adapter_matcher =
                    compile_adapter(
                        adapters,
                        component.value("adapter", id)
                    );

            } else if (
                type == "umi" || type == "discard"
            ) {

                entry.type =
                    type == "umi"
                    ? ReadComponentType::Umi
                    : ReadComponentType::Discard;

                entry.fixed_length = nonnegative(
                    component.at("length"),
                    id + " length"
                );

            } else if (type == "insert") {

                require(
                    !component.contains("length")
                    || component.at("length") == "remaining",

                    "Executable insert length must be remaining"
                );

                entry.type =
                    ReadComponentType::Insert;

                entry.minimum_length = 1;

                require(
                    inserts.emplace(
                        id,

                        InsertLocation{
                            stream, component
                        }
                    ).second,

                    "Duplicate insert ID: " + id
                );

            } else {

                require(
                    false,

                    "Unsupported component type: " + type
                );
            }

            compiled.push_back(
                std::move(entry)
            );
        }

        result.streams.push_back({

            stream,

            std::make_shared<JointReadParser>(
                std::move(compiled)
            )
        });
    }

    require(
        used_roles.size() == barcode_matchers.size(),

        "One or more selected sequence barcode roles "
        "were not used in the prescribed architecture"
    );

    // Compile output extraction and trimming.

    const auto& outputs =
        config.at("output_reads");

    std::set<std::string> used_inserts;

    for (
        auto it = outputs.begin();
        it != outputs.end();
        ++it
    ) {

        const auto output_name = it.key();

        const auto& definition = it.value();

        check_keys(
            definition,
            {"components"},
            "output read " + output_name
        );

        const auto members =
            definition.at("components")
                .get<std::vector<std::string>>();

        require(
            members.size() == 1,

            "Multi-component output reads "
            "are not yet supported"
        );

        const auto& id = members.front();

        require(
            inserts.contains(id),

            "Output requires a recognized insert: " + id
        );

        const auto& insert =
            inserts.at(id);

        result.output_reads.push_back({

            output_name,

            insert.stream,

            id,

            std::make_shared<ReadTrimmer>(
                compile_trimming(
                    config,

                    output_name,

                    insert.definition
                )
            )
        });

        used_inserts.insert(id);
    }

    require(
        used_inserts.size() == inserts.size(),

        "Unconsumed insert definition"
    );

    // Run the existing compiled-definition
    // validation before returning.

    ExecutableAssay checked(result);

    return result;
}


nlohmann::json describe_compiled_assay(
    const CompiledAssayDefinition& definition
)
{
    Json result = {

        {"name", definition.name},

        {"status", "compiled"},

        {"streams", Json::array()},

        {"metadata_barcodes", Json::array()},

        {"output_reads", Json::array()}
    };

    for (const auto& stream : definition.streams) {

        Json description = {

            {"name", stream.name},

            {"components", Json::array()}
        };

        for (
            const auto& component
            : stream.parser->components()
        ) {

            Json entry = {

                {"id", component.id},

                {"type",
                    read_component_type_name(
                        component.type
                    )}
            };

            if (component.barcode_matcher) {

                const auto& matcher =
                    *component.barcode_matcher;

                entry["barcode_count"] =
                    matcher.size();

                entry["observed_lengths"] =
                    component.observed_lengths;

                entry["backend"] =
                    matcher_strategy_name(
                        matcher.selection().strategy
                    );

                entry["backend_reason"] =
                    matcher.selection().reason;

                if (
                    const auto* stats =
                        matcher.statistics()
                ) {

                    entry["lookup"] = {

                        {"entries", stats->entries},

                        {"exact", stats->exact},

                        {"corrected", stats->corrected},

                        {"ambiguous", stats->ambiguous},

                        {"allocated_dense_bytes",
                            stats->allocated_dense_bytes}
                    };
                }

            } else if (component.adapter_matcher) {

                const auto& matcher =
                    *component.adapter_matcher;

                entry["reference_lengths"] =
                    Json::array();

                for (
                    std::size_t i = 0;
                    i < matcher.size();
                    ++i
                ) {

                    entry["reference_lengths"].push_back(
                        matcher.sequence(i).size()
                    );
                }

                entry["metric"] =
                    metric_name(
                        matcher.options().metric
                    );

                entry["max_distance"] =
                    matcher.options().maximum_distance;

                entry["minimum_overlap"] =
                    matcher.options().minimum_overlap;

            } else if (
                component.type
                == ReadComponentType::Insert
            ) {

                entry["minimum_raw_length"] =
                    component.minimum_length;

            } else {

                entry["fixed_length"] =
                    component.fixed_length;
            }

            description["components"].push_back(
                std::move(entry)
            );
        }

        result["streams"].push_back(
            std::move(description)
        );
    }

    for (
        const auto& metadata
        : definition.metadata_barcodes
    ) {

        result["metadata_barcodes"].push_back({

            {"role", metadata.role},

            {"stream", metadata.stream},

            {"tag", metadata.tag},

            {"allowed_values",
                metadata.allowed_values}
        });
    }

    for (const auto& output : definition.output_reads) {

        const auto& options =
            output.trimmer->options();

        Json entry = {

            {"name", output.name},

            {"stream", output.stream},

            {"component", output.component},

            {"distal_adapter_enabled",
                bool(options.distal_adapter)},

            {"residual_5prime_sequences",
                options.residual_5prime.sequences},

            {"residual_3prime_sequences",
                options.residual_3prime.sequences},

            {"internal_adapter_matchers",
                options.internal_adapters.size()},

            {"trim_5prime", options.trim_5prime},

            {"trim_3prime", options.trim_3prime},

            {"minimum_length", options.minimum_length},

            {"quality_trimming", options.quality.enabled}
        };

        entry["maximum_length"] =
            options.maximum_length
            ? Json(*options.maximum_length)
            : Json(nullptr);

        result["output_reads"].push_back(
            std::move(entry)
        );
    }

    return result;
}

} // namespace unidex
