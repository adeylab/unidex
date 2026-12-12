#include "unidex/resolved_configuration.hpp"
#include "unidex/run_paths.hpp"
#include "unidex/tier_selection.hpp"
#include "unidex/tier_output_annotations.hpp"
#include <tuple>

#include <stdexcept>
#include <set>
#include <utility>

namespace unidex {

namespace {

using Json = nlohmann::json;
namespace fs = std::filesystem;


Json object_or_empty(
    const Json& document,
    const std::string& key
)
{
    if (!document.contains(key)) {
        return Json::object();
    }

    const auto& value = document.at(key);

    if (!value.is_object()) {

        throw std::runtime_error(
            key + " must be an object"
        );
    }

    return value;
}


std::string require_string(
    const Json& document,
    const std::string& key
)
{
    if (
        !document.contains(key)
        || !document.at(key).is_string()
    ) {

        throw std::runtime_error(
            "Missing or invalid string field: "
            + key
        );
    }

    auto value =
        document.at(key).get<std::string>();

    if (value.empty()) {

        throw std::runtime_error(
            "Empty string field: " + key
        );
    }

    return value;
}


// Support matching defaults stored either in a
// nested matching object or directly in the
// defaults block.
//
// The resulting role always uses nested matching.

Json normalize_matching_defaults(
    const Json& defaults
)
{
    Json result = defaults;

    for (
        const auto* field
        : {
            "distance_metric",
            "max_distance",
            "minimum_overlap",
            "ambiguous_action",
            "ambiguity_policy"
        }
    ) {

        if (!result.contains(field)) {
            continue;
        }

        if (!result.contains("matching")) {
            result["matching"] = Json::object();
        }

        if (!result.at("matching").is_object()) {

            throw std::runtime_error(
                "Default matching settings must "
                "be an object"
            );
        }

        if (!result["matching"].contains(field)) {

            result["matching"][field] =
                result.at(field);
        }

        result.erase(field);
    }

    return result;
}


std::string source_type(
    const Json& barcode
)
{
    if (!barcode.contains("source")) {
        return "sequence";
    }

    const auto& source =
        barcode.at("source");

    if (!source.is_object()) {

        throw std::runtime_error(
            "Barcode source must be an object"
        );
    }

    return require_string(source, "type");
}


fs::path index_directory(
    const Json& configuration,
    const fs::path& installation_root,
    const fs::path& override_directory
)
{
    if (!override_directory.empty()) {

        return fs::absolute(override_directory)
            .lexically_normal();
    }

    const auto paths =
        object_or_empty(configuration, "paths");

    fs::path directory =
        paths.value("indexes", std::string("indexes"));

    if (directory.is_relative()) {

        directory = installation_root / directory;
    }

    return directory.lexically_normal();
}


std::vector<std::string> index_extensions(
    const Json& registry_settings
)
{
    auto extensions =
        registry_settings.value(
            "extensions",
            std::vector<std::string>{
                ".tsv",
                ".txt"
            }
        );

    for (auto& extension : extensions) {

        if (extension.empty()) {

            throw std::runtime_error(
                "Empty index filename extension"
            );
        }

        if (extension.front() != '.') {

            extension = "." + extension;
        }
    }

    return extensions;
}


Json serialize_entries(
    const BarcodeSet& whitelist
)
{
    Json entries = Json::array();

    for (const auto& entry : whitelist.entries) {

        Json origins = Json::array();

        for (const auto& origin : entry.origins) {

            Json id = nullptr;
            Json qualified = nullptr;

            if (origin.id) {

                id = *origin.id;

                qualified =
                    origin.source
                    + ":"
                    + *origin.id;
            }

            origins.push_back({

                {"source", origin.source},

                {"id", id},

                {"qualified_id", qualified},

                {"line_number",
                    origin.line_number},

                {"metadata",
                    origin.metadata}
            });
        }

        entries.push_back({

            {"canonical_sequence",
                entry.canonical_sequence},

            {"matching_sequence",
                entry.matching_sequence},

            {"origins", origins}
        });
    }

    return entries;
}


// Compile selectors against the selected molecular population. A label on a
// physical origin must not ambiguously label another origin of the same
// corrected sequence. Explicit sequence selectors deliberately label all aliases.
void resolve_tier_annotations(ResolvedMode& mode, const IndexRegistry& registry,
                              const Json& registry_settings)
{
    const auto settings = object_or_empty(mode.configuration, "annotations");
    const auto tiers = settings.value("tiers", Json::object());
    if (!tiers.is_object()) throw std::invalid_argument("annotations.tiers must be an object");
    const bool enabled = settings.value("enabled", false);
    if (!tiers.empty() && enabled) {
        for (const auto* legacy : {"rules", "samples", "file", "legacy_assignments"}) {
            if (settings.contains(legacy) && !settings.at(legacy).is_null() && !settings.at(legacy).empty())
                throw std::invalid_argument("Tier annotations cannot be mixed with legacy annotation definitions");
        }
        if (settings.value("unassigned_sample_name", std::string("unassigned")) != "unassigned")
            throw std::invalid_argument("Tier annotations reserve the identity unassigned");

        const auto& input = mode.configuration.at("input");
        const auto ultima = input.value("ultima", Json::object());
        const bool allow_paths = registry_settings.value("allow_custom_paths", true);
        using OriginKey = std::tuple<std::string, std::optional<std::string>, std::size_t>;
        auto origin_key = [&](const IndexOrigin& origin) -> OriginKey {
            // Inline entries are not registry files. Their identity remains
            // scoped to the resolved barcode role.
            const auto source = origin.source == "inline" ? std::string("inline") :
                fs::weakly_canonical(registry.resolve(origin.source, allow_paths)).string();
            return {source, origin.id, origin.line_number};
        };
        auto load_plate = [&](const std::string& name, const std::optional<std::vector<std::string>>& ids) {
            Json selection = name;
            if (ids) selection = Json{{"name", name}, {"ids", *ids}};
            auto opts = parse_index_options(Json{{"indexes", Json::array({selection})}}, registry_settings);
            opts.reverse_complement = false;
            return registry.load(opts);
        };
        auto label = [](auto& lookup, const std::string& key, const std::string& sample) {
            const auto [it, inserted] = lookup.emplace(key, sample);
            if (!inserted && it->second != sample)
                throw std::invalid_argument("Conflicting tier annotations for " + key + ": " + it->second + " / " + sample);
        };

        for (const auto& [role, definitions] : tiers.items()) {
            if (!mode.barcodes.contains(role))
                throw std::invalid_argument("Unknown tier annotation role: " + role);
            if (mode.barcodes.contains("sample." + role))
                throw std::invalid_argument("Tier annotation namespace conflicts with molecular barcode role: sample." + role);
            if (!definitions.is_object() || definitions.empty())
                throw std::invalid_argument("Tier annotation requires at least one sample: " + role);
            const auto& barcode = mode.barcodes.at(role);
            auto& lookup = mode.tier_annotations[role];
            const auto source = barcode.configuration.value("source", Json::object());
            const bool ultima_rg = !barcode.whitelist &&
                input.value("platform", std::string()) == "ultima" &&
                barcode.source_type == "alignment_tag" && source.value("tag", std::string()) == "RG";
            std::map<std::string, std::set<OriginKey>> available, covered;
            std::set<std::string> direct_sequences;
            std::optional<BarcodeSet> pcr_population;
            std::map<std::string, std::vector<IndexOrigin>> pcr_origins;
            if (barcode.whitelist) {
                for (const auto& entry : barcode.whitelist->entries) {
                    auto& keys = available[entry.canonical_sequence];
                    for (const auto& origin : entry.origins) keys.insert(origin_key(origin));
                }
            }
            auto initialize_pcr = [&]() {
                if (pcr_population) return;
                Json selection;
                if (ultima.contains("pcr_selection") && !ultima.at("pcr_selection").is_null()) {
                    selection = ultima.at("pcr_selection");
                } else {
                    auto names = ultima.value("compatible_indexes", std::vector<std::string>{});
                    if (names.empty()) {
                        for (const auto& name : registry.list_indexes())
                            if (name.starts_with("pcr_ultima_")) names.push_back(name);
                    }
                    selection = Json{{"indexes", names}};
                }
                auto opts = parse_index_options(selection, registry_settings);
                opts.reverse_complement = false;
                if (opts.indexes.empty()) throw std::invalid_argument("No compatible Ultima PCR registries for tier annotation");
                pcr_population = registry.load(opts);
                for (const auto& entry : pcr_population->entries)
                    pcr_origins.emplace(entry.canonical_sequence, entry.origins);
            };
            for (const auto& [sample, selectors] : definitions.items()) {
                // Keep names safe for output filenames and distinguish the
                // workbook's unlabeled option from actual sample labels.
                if (!std::regex_match(sample, std::regex("[A-Za-z0-9_.-]+")) ||
                    sample == "." || sample == "..")
                    throw std::invalid_argument("Invalid tier sample ID: " + sample);
                auto lower = sample;
                for (auto& c : lower) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
                if (lower == "all" || lower == "unassigned")
                    throw std::invalid_argument("Reserved tier sample ID: " + sample);
                if (!selectors.is_array() || selectors.empty())
                    throw std::invalid_argument("Empty tier sample selection: " + role + "/" + sample);
                for (const auto& item : selectors) {
                    if (!item.is_string()) throw std::invalid_argument("Tier selectors must be strings");
                    const auto expression = trim_tier_token(item.get<std::string>());
                    if (expression.starts_with("sequence:")) {
                        if (!barcode.whitelist) throw std::invalid_argument("Sequence selector requires a sequence-derived tier: " + role);
                        const auto seq = normalize_sequence(expression.substr(9));
                        if (!available.contains(seq)) throw std::invalid_argument("Annotation sequence outside selected population: " + role + "/" + seq);
                        label(lookup, seq, sample);
                        direct_sequences.insert(seq);
                        continue;
                    }
                    if (expression.starts_with("id:")) {
                        if (barcode.whitelist) throw std::invalid_argument("id: selector is for metadata-derived tiers; use a registry well or sequence: for sequence tiers");
                        const auto id = expression.substr(3);
                        if (id.empty() || id.find_first_of(" \t\r\n") != std::string::npos)
                            throw std::invalid_argument("Invalid metadata annotation identity");
                        label(lookup, id, sample);
                        continue;
                    }
                    const auto plate = parse_tier_plate(expression);
                    if (!barcode.whitelist && !ultima_rg)
                        throw std::invalid_argument("Metadata tier requires id: selectors: " + role);
                    const auto subset = load_plate(plate.name, plate.ids);
                    if (subset.entries.empty()) throw std::invalid_argument("Empty annotation index set: " + plate.name);
                    for (const auto& entry : subset.entries) {
                        const auto& seq = entry.canonical_sequence;
                        if (barcode.whitelist) {
                            if (!available.contains(seq))
                                throw std::invalid_argument("Annotation barcode outside selected population: " + role + "/" + seq);
                            for (const auto& origin : entry.origins) {
                                const auto key = origin_key(origin);
                                if (!available.at(seq).contains(key))
                                    throw std::invalid_argument("Annotation well outside selected population: " + role + "/" + origin.source + "/" + origin.id.value_or("?"));
                                covered[seq].insert(key);
                            }
                            label(lookup, seq, sample);
                        } else {
                            initialize_pcr();
                            const auto it = pcr_origins.find(seq);
                            if (it == pcr_origins.end() || it->second.size() != 1 || entry.origins.size() != 1 ||
                                !it->second.front().id || origin_key(it->second.front()) != origin_key(entry.origins.front()))
                                throw std::invalid_argument("PCR annotation well is outside the selected population or has ambiguous physical identity: " + plate.name + "/" + seq);
                            const auto& origin = it->second.front();
                            auto& physical = mode.tier_pcr_annotations[role];
                            const auto [found, inserted] = physical.emplace(seq, TierPcrAnnotation{origin.source, *origin.id, sample});
                            if (!inserted && found->second.sample != sample)
                                throw std::invalid_argument("Conflicting PCR tier annotations: " + role + "/" + seq);
                        }
                    }
                }
            }
            for (const auto& [seq, keys] : covered) {
                if (!direct_sequences.contains(seq) && keys != available.at(seq))
                    throw std::invalid_argument("Annotation only covers some physical origins of a corrected barcode: " + role + "/" + seq + "; label all origins or use sequence:");
            }
        }
    }
    for (const auto& key : mode.configuration.at("output").value("partition_by", std::vector<std::string>{})) {
        if (key.starts_with("sample.") && !mode.barcodes.contains(key) && !mode.tier_annotations.contains(key.substr(7)))
            throw std::invalid_argument("Unknown or disabled tier sample partition: " + key);
        if (key == "sample" && !mode.tier_annotations.empty())
            throw std::invalid_argument("Tier annotations require sample.<role>, not the legacy sample partition");
    }
}

}  // anonymous namespace


// ============================================================
// Parse index selection and inline barcode definitions
// ============================================================

IndexLoadOptions parse_index_options(
    const nlohmann::json& barcode,
    const nlohmann::json& registry_settings
)
{
    IndexLoadOptions options;

    options.reverse_complement =
        barcode.value(
            "reverse_complement",
            false
        );

    options.allow_custom_paths =
        registry_settings.value(
            "allow_custom_paths",
            true
        );

    options.allow_multiple_sets =
        registry_settings.value(
            "allow_multiple_sets",
            true
        );

    const auto columns =
        object_or_empty(
            registry_settings,
            "columns"
        );

    options.columns.id =
        columns.value(
            "id",
            std::string("id")
        );

    options.columns.sequence =
        columns.value(
            "sequence",
            std::string("sequence")
        );

    if (
        options.columns.id.empty()
        || options.columns.sequence.empty()
        || options.columns.id == options.columns.sequence
    ) {

        throw std::runtime_error(
            "Invalid index registry column mappings"
        );
    }

    if (barcode.contains("indexes")) {

        const auto& indexes =
            barcode.at("indexes");

        if (!indexes.is_array()) {

            throw std::runtime_error(
                "Barcode indexes must be an array"
            );
        }

        for (const auto& selection : indexes) {

            if (selection.is_string()) {

                const auto name =
                    selection.get<std::string>();

                if (name.empty()) {

                    throw std::runtime_error(
                        "Empty index set name"
                    );
                }

                options.indexes.emplace_back(name);


            } else if (selection.is_object()) {

                const auto name =
                    require_string(selection, "name");

                for (
                    const auto& [key, value]
                    : selection.items()
                ) {

                    if (
                        key != "name"
                        && key != "ids"
                        && !key.starts_with("_comment")
                    ) {

                        throw std::runtime_error(
                            "Unknown index selection field: "
                            + key
                        );
                    }
                }

                if (!selection.contains("ids")) {

                    options.indexes.emplace_back(name);

                } else {

                    if (!selection.at("ids").is_array()) {

                        throw std::runtime_error(
                            "Index selection ids must be an array"
                        );
                    }

                    auto ids =
                        selection.at("ids")
                            .get<std::vector<std::string>>();

                    options.indexes.emplace_back(
                        name,
                        ids
                    );
                }

            } else {

                throw std::runtime_error(
                    "Index selection must be "
                    "a string or object"
                );
            }
        }
    }

    if (barcode.contains("sequences")) {

        options.sequences =
            barcode.at("sequences");

        if (
            !options.sequences.is_null()
            && !options.sequences.is_object()
            && !options.sequences.is_array()
        ) {

            throw std::runtime_error(
                "Inline barcode sequences must "
                "be an array or object"
            );
        }
    }

    return options;
}


// ============================================================
// Materialize inherited configuration defaults
// ============================================================

nlohmann::json materialize_defaults(
    const nlohmann::json& configuration
)
{
    Json result = configuration;

    const auto barcode_defaults =
        normalize_matching_defaults(
            object_or_empty(
                result,
                "barcode_defaults"
            )
        );

    if (result.contains("barcodes")) {

        if (!result.at("barcodes").is_object()) {

            throw std::runtime_error(
                "barcodes must be an object"
            );
        }

        for (
            auto& [role, barcode]
            : result["barcodes"].items()
        ) {

            if (!barcode.is_object()) {

                throw std::runtime_error(
                    "Invalid barcode definition: "
                    + role
                );
            }

            const auto type =
                source_type(barcode);

            if (type == "sequence") {

                barcode =
                    merge_configurations(
                        barcode_defaults,
                        barcode
                    );

                if (!barcode.contains("source")) {

                    barcode["source"] = {
                        {"type", "sequence"}
                    };
                }

                if (!barcode.contains(
                        "reverse_complement"
                    )) {

                    barcode["reverse_complement"] =
                        false;
                }

                if (!barcode.contains(
                        "output_representation"
                    )) {

                    barcode[
                        "output_representation"
                    ] = "sequence";
                }

            } else {

                // Sequence matching defaults do not
                // automatically apply to metadata
                // identifiers such as alignment RG.

                Json metadata_defaults = {

                    {"matching", {
                        {"distance_metric", "exact"},
                        {"max_distance", 0}
                    }},

                    {"output_representation", "id"}
                };

                barcode =
                    merge_configurations(
                        metadata_defaults,
                        barcode
                    );
            }
        }
    }


    // Materialize adapter defaults when adapters
    // are represented as named definitions.

    const auto adapter_defaults =
        normalize_matching_defaults(
            object_or_empty(
                result,
                "adapter_defaults"
            )
        );

    if (result.contains("adapters")) {

        if (!result.at("adapters").is_object()) {

            throw std::runtime_error(
                "adapters must be an object"
            );
        }

        for (
            auto& [name, adapter]
            : result["adapters"].items()
        ) {

            if (!adapter.is_object()) {

                throw std::runtime_error(
                    "Invalid adapter definition: "
                    + name
                );
            }

            adapter =
                merge_configurations(
                    adapter_defaults,
                    adapter
                );
        }
    }


    // Materialize trimming defaults for every output read.

    const auto trimming_defaults =
        object_or_empty(
            result,
            "trimming_defaults"
        );

    if (result.contains("output_reads")) {

        const auto& output_reads =
            result.at("output_reads");

        std::vector<std::string> read_names;

        if (output_reads.is_object()) {

            for (
                const auto& [name, definition]
                : output_reads.items()
            ) {

                read_names.push_back(name);
            }

        } else if (output_reads.is_array()) {

            for (const auto& read : output_reads) {

                if (!read.is_string()) {

                    throw std::runtime_error(
                        "Invalid output read declaration"
                    );
                }

                read_names.push_back(
                    read.get<std::string>()
                );
            }

        } else {

            throw std::runtime_error(
                "output_reads must be an object or array"
            );
        }

        if (!result.contains("trimming")) {

            result["trimming"] = Json::object();
        }

        if (!result.at("trimming").is_object()) {

            throw std::runtime_error(
                "trimming must be an object"
            );
        }

        for (const auto& name : read_names) {

            const auto existing =
                result["trimming"].value(
                    name,
                    Json::object()
                );

            if (!existing.is_object()) {

                throw std::runtime_error(
                    "Invalid trimming definition: "
                    + name
                );
            }

            result["trimming"][name] =
                merge_configurations(
                    trimming_defaults,
                    existing
                );
        }
    }

    return result;
}


// ============================================================
// Resolve complete mode-specific barcode sets
// ============================================================

ResolvedRun resolve_configuration(
    const MergedRun& merged,
    const std::filesystem::path& index_directory_override
)
{
    ResolvedRun result;

    result.name = merged.name;

    result.source_file = merged.source_file;

    result.global_source = merged.global_source;

    result.installation_root =
        merged.installation_root;

    for (const auto& input_mode : merged.modes) {

        ResolvedMode mode;

        mode.name = input_mode.name;

        mode.source_file =
            input_mode.source_file;

        mode.configuration =
            materialize_defaults(
                input_mode.configuration
            );

        const auto run_paths =
            resolve_run_paths(
                mode.configuration,
                merged.name,
                merged.installation_root
            );

        mode.configuration["input"]["directory"] =
            run_paths.input_directory.string();

        mode.configuration["output"]["directory"] =
            run_paths.output_directory.string();

        // The input run name has now been materialized
        // into the absolute input directory.

        mode.configuration["input"].erase("run_name");

        const auto registry_settings =
            object_or_empty(
                mode.configuration,
                "index_registry"
            );

        const auto directory =
            index_directory(
                mode.configuration,
                merged.installation_root,
                index_directory_override
            );

        IndexRegistry registry(
            directory,
            index_extensions(registry_settings)
        );

        // PCR populations describe vendor-assigned libraries, not an RG
        // nucleotide matcher. Resolve here to catch configuration errors
        // without opening sequencing input.
        const auto ultima = mode.configuration.at("input").value("ultima", Json::object());
        if (mode.configuration.at("input").value("platform", std::string()) == "ultima") {
            std::set<std::string> compatible;
            std::set<fs::path> compatible_paths;
            const auto validate_pcr = [&](const Json& selection) {
                auto opts = parse_index_options(selection, registry_settings);
                opts.reverse_complement = false;
                if (opts.indexes.empty() || !opts.sequences.empty()) {
                    throw std::runtime_error("PCR selection requires index files");
                }
                const auto whitelist = registry.load(opts);
                if (whitelist.entries.empty() || !whitelist.has_complete_ids() ||
                    !whitelist.has_unique_qualified_ids()) {
                    throw std::runtime_error("PCR registry requires unique, complete well identities");
                }
                for (const auto& entry : whitelist.entries) {
                    if (entry.origins.size() != 1) {
                        throw std::runtime_error("Ambiguous PCR sequence in explicit population: " + entry.canonical_sequence);
                    }
                }
            };
            if (ultima.contains("compatible_indexes")) {
                const auto& names = ultima.at("compatible_indexes");
                if (!names.is_array() || names.empty()) {
                    throw std::runtime_error("Ultima compatible_indexes must be a nonempty array");
                }
                for (const auto& v : names) {
                    const auto name = v.get<std::string>();
                    if (name.empty() || !compatible.insert(name).second) {
                        throw std::runtime_error("Empty or duplicate compatible PCR index set");
                    }
                    if (!compatible_paths.insert(registry.resolve(name, registry_settings.value("allow_custom_paths", true))).second) {
                        throw std::runtime_error("Duplicate physical PCR registry: " + name);
                    }
                    validate_pcr(Json{{"indexes", Json::array({name})}});
                }
            }
            if (ultima.contains("pcr_selection") && !ultima.at("pcr_selection").is_null()) {
                const auto& selection = ultima.at("pcr_selection");
                const auto opts = parse_index_options(selection, registry_settings);
                for (const auto& item : opts.indexes) {
                    if (!compatible.empty() && !compatible.contains(item.set)) {
                        throw std::runtime_error("PCR selection outside compatible index sets: " + item.set);
                    }
                    if (item.ids && item.ids->empty()) {
                        throw std::runtime_error("Empty PCR well subset: " + item.set);
                    }
                }
                validate_pcr(selection);
            }
        }

        const auto barcode_definitions =
            object_or_empty(
                mode.configuration,
                "barcodes"
            );

        for (
            const auto& [role, definition]
            : barcode_definitions.items()
        ) {

            try {

                ResolvedBarcode barcode;

                barcode.role = role;

                barcode.configuration = definition;

                barcode.source_type =
                    source_type(definition);

                if (
                    barcode.source_type
                    == "sequence"
                ) {

                    auto options =
                        parse_index_options(
                            definition,
                            registry_settings
                        );

                    barcode.whitelist =
                        registry.load(options);

                    barcode.whitelist
                        ->validate_representation(
                            definition.value(
                                "output_representation",
                                std::string("sequence")
                            )
                        );

                } else {

                    // Metadata roles are extracted
                    // from sequencing records.
                    // Do not create a nucleotide
                    // whitelist for them here.

                    const auto indexes =
                        definition.value(
                            "indexes",
                            Json::array()
                        );

                    const auto sequences =
                        definition.value(
                            "sequences",
                            Json(nullptr)
                        );

                    if (
                        !indexes.empty()
                        || !sequences.empty()
                    ) {

                        throw std::runtime_error(
                            "Metadata-derived barcode "
                            "cannot use a nucleotide "
                            "whitelist"
                        );
                    }
                }

                mode.barcodes.emplace(
                    role,
                    std::move(barcode)
                );

            } catch (const std::exception& error) {

                throw std::runtime_error(
                    "Mode "
                    + mode.name
                    + ", barcode "
                    + role
                    + ": "
                    + error.what()
                );
            }
        }

        resolve_tier_annotations(mode, registry, registry_settings);
        (void)compile_tier_output_annotations(mode);

        result.modes.push_back(
            std::move(mode)
        );
    }

    return result;
}


// ============================================================
// Inspection output
// ============================================================

nlohmann::json ResolvedBarcode::summary(
    bool include_sequences
) const
{
    Json result = {

        {"role", role},

        {"source_type", source_type},

        {"configuration", configuration},

        {"whitelist", nullptr}
    };

    if (whitelist) {

        result["whitelist"] =
            whitelist->summary();

        if (include_sequences) {

            result["whitelist"]["entries"] =
                serialize_entries(*whitelist);
        }
    }

    return result;
}


nlohmann::json ResolvedMode::summary(
    bool include_sequences
) const
{
    Json barcode_details = Json::object();

    for (const auto& [role, barcode] : barcodes) {

        barcode_details[role] =
            barcode.summary(include_sequences);
    }

    Json result = {
        {"name", name},
        {"mode_source", source_file.string()},
        {"configuration", configuration},
        {"barcodes", barcode_details}
    };
    if (!tier_annotations.empty()) result["tier_annotations"] = tier_annotations;
    if (!tier_pcr_annotations.empty()) {
        result["tier_pcr_annotations"] = Json::object();
        for (const auto& [role, physical] : tier_pcr_annotations) {
            for (const auto& [sequence, annotation] : physical) {
                result["tier_pcr_annotations"][role][sequence] = {
                    {"index_set", annotation.source}, {"well", annotation.well},
                    {"sample", annotation.sample}
                };
            }
        }
    }
    return result;
}


nlohmann::json ResolvedRun::summary(
    bool include_sequences
) const
{
    Json mode_details = Json::array();

    for (const auto& mode : modes) {

        mode_details.push_back(
            mode.summary(include_sequences)
        );
    }

    return {

        {"schema_version", 1},

        {"status", "resolved_not_validated"},

        {"execution_ready", false},

        {"run", name},

        {"run_source",
            source_file.string()},

        {"global_source",
            global_source.string()},

        {"installation_root",
            installation_root.string()},

        {"mode_count", modes.size()},

        {"modes", mode_details}
    };
}

}  // namespace unidex
