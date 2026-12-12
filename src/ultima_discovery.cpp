#include "unidex/ultima_discovery.hpp"

#include "unidex/index_registry.hpp"
#include "unidex/resolved_configuration.hpp"

#include <algorithm>
#include <charconv>
#include <sys/stat.h>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <optional>
#include <regex>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace unidex {

namespace {

namespace fs = std::filesystem;

using Json = nlohmann::json;


struct PCRIdentity {

    std::string index_set;

    std::string well;

    std::string sequence;

    std::optional<std::string> expected_id;

    std::map<std::string, std::string> metadata;
};


struct FilenameIdentity {

    std::string ultima_id;

    std::string sequence;
};


struct VendorMetrics {

    std::optional<std::uint64_t> total_reads;

    std::optional<std::uint64_t> pf_reads;

    std::optional<std::string> barcode;

    std::optional<std::string> sample;

    std::string status = "missing";

    std::string path;

    std::string warning;
};


Json optional_string(
    const std::optional<std::string>& value
)
{
    return value
        ? Json(*value)
        : Json(nullptr);
}


Json optional_count(
    const std::optional<std::uint64_t>& value
)
{
    return value
        ? Json(*value)
        : Json(nullptr);
}


std::optional<std::uint64_t> read_count(
    const Json& document,
    const std::string& field
)
{
    if (
        !document.contains(field)
        || document.at(field).is_null()
    ) {

        return std::nullopt;
    }

    const auto& value = document.at(field);

    if (
        !value.is_number_integer()
        || (
            !value.is_number_unsigned()
            && value.get<std::int64_t>() < 0
        )
    ) {

        throw std::runtime_error(
            "Invalid vendor read count: " + field
        );
    }

    return value.get<std::uint64_t>();
}


std::optional<std::string> metadata_string(
    const Json& document,
    const std::string& field
)
{
    if (
        !document.contains(field)
        || document.at(field).is_null()
    ) {

        return std::nullopt;
    }

    if (!document.at(field).is_string()) {

        throw std::runtime_error(
            "Invalid vendor metadata field: "
            + field
        );
    }

    return document.at(field).get<std::string>();
}


VendorMetrics load_vendor_metrics(
    const fs::path& cram
)
{
    VendorMetrics result;

    auto path = cram;

    path.replace_extension(".json");

    result.path = path.string();

    if (!fs::is_regular_file(path)) {

        result.warning =
            "Matching vendor JSON not found";

        return result;
    }

    try {

        const auto document =
            load_json_file(path);

        if (!document.is_object()) {

            throw std::runtime_error(
                "Vendor metrics must be an object"
            );
        }

        const auto extra =
            document.value(
                "extra_information",
                Json::object()
            );

        result.barcode =
            metadata_string(extra, "barcode");

        result.sample =
            metadata_string(extra, "sample");

        result.total_reads =
            read_count(document, "total_reads");

        result.pf_reads =
            read_count(document, "pf_reads");

        result.status =
            result.total_reads
            ? "available"
            : "count_missing";

        if (!result.total_reads) {

            result.warning =
                "Vendor total_reads is missing";
        }

    } catch (const std::exception& error) {

        result.total_reads.reset();

        result.pf_reads.reset();

        result.status = "invalid";

        result.warning = error.what();
    }

    // Contradictory valid counts must not be used
    // for automatic library filtering.

    if (
        result.total_reads
        && result.pf_reads
        && *result.pf_reads > *result.total_reads
    ) {

        result.total_reads.reset();

        result.pf_reads.reset();

        result.status = "invalid";

        result.warning =
            "Vendor PF reads exceed total reads";
    }

    return result;
}


std::optional<FilenameIdentity> identify_filename(
    const std::string& filename
)
{
    static const std::regex pattern(
        R"(-(Z[0-9]+)-([ACGTNacgtn]+)\.cram$)"
    );

    std::smatch match;

    if (
        !std::regex_search(
            filename,
            match,
            pattern
        )
    ) {

        return std::nullopt;
    }

    return FilenameIdentity{

        match[1].str(),

        normalize_sequence(
            match[2].str()
        )
    };
}


bool matches_prefix(
    const std::string& filename,
    const std::string& prefix
)
{
    if (prefix.empty()) {

        return true;
    }

    if (!filename.starts_with(prefix)) {

        return false;
    }

    if (filename.size() == prefix.size()) {

        return true;
    }

    // Prefixes are literal collection identifiers.
    // Require a boundary to avoid matching similarly
    // named but unrelated collections.

    return filename[prefix.size()] == '_'
        || filename[prefix.size()] == '-'
        || prefix.back() == '_'
        || prefix.back() == '-';
}


std::map<std::string, PCRIdentity> load_pcr_selection(
    const MergedRun& run,
    const Json& selection,
    const std::string& identifier_column
)
{
    const auto& config =
        run.modes.front().configuration;

    const auto registry_settings =
        config.value(
            "index_registry",
            Json::object()
        );

    fs::path directory =
        config.at("paths").value(
            "indexes",
            std::string("indexes")
        );

    if (directory.is_relative()) {

        directory =
            run.installation_root / directory;
    }

    auto extensions =
        registry_settings.value(
            "extensions",
            std::vector<std::string>{
                ".tsv", ".txt"
            }
        );

    for (auto& extension : extensions) {

        if (extension.empty()) {

            throw std::runtime_error(
                "Empty index registry extension"
            );
        }

        if (extension.front() != '.') {

            extension = "." + extension;
        }
    }

    IndexRegistry registry(
        directory,
        extensions
    );

    auto options =
        parse_index_options(
            selection,
            registry_settings
        );

    // PCR discovery uses canonical biological
    // sequences, not read-orientation transforms.

    options.reverse_complement = false;

    if (options.indexes.empty()) {

        throw std::runtime_error(
            "PCR selection requires at least "
            "one index set"
        );
    }

    const auto whitelist =
        registry.load(options);

    std::map<std::string, PCRIdentity> result;

    std::set<std::string> qualified_wells;

    for (const auto& entry : whitelist.entries) {

        if (entry.origins.size() != 1) {

            throw std::runtime_error(
                "Ambiguous PCR well identity for sequence "
                + entry.canonical_sequence
            );
        }

        const auto& origin =
            entry.origins.front();

        if (!origin.id) {

            throw std::runtime_error(
                "PCR registry requires physical well IDs"
            );
        }

        PCRIdentity identity;

        identity.index_set = origin.source;

        identity.well = *origin.id;

        identity.sequence =
            entry.canonical_sequence;

        identity.metadata = origin.metadata;

        const auto identifier =
            origin.metadata.find(
                identifier_column
            );

        if (
            identifier != origin.metadata.end()
            && !identifier->second.empty()
        ) {

            identity.expected_id =
                identifier->second;
        }

        const auto qualified =
            identity.index_set
            + ":"
            + identity.well;

        if (
            !qualified_wells.insert(
                qualified
            ).second
        ) {

            throw std::runtime_error(
                "Duplicate PCR well: " + qualified
            );
        }

        result.emplace(
            identity.sequence,
            std::move(identity)
        );
    }

    return result;
}



using PCRAnnotationMap =
    std::map<
        std::string,
        std::vector<PCRIdentity>
    >;


PCRAnnotationMap load_automatic_pcr_annotations(
    const MergedRun& run,
    const std::string& identifier_column,
    Json& recognized_sets
)
{
    const auto& config =
        run.modes.front().configuration;

    const auto registry_settings =
        config.value(
            "index_registry",
            Json::object()
        );

    fs::path directory =
        config.at("paths").value(
            "indexes",
            std::string("indexes")
        );

    if (directory.is_relative()) {

        directory =
            run.installation_root / directory;
    }

    PCRAnnotationMap result;

    auto extensions =
        registry_settings.value(
            "extensions",
            std::vector<std::string>{
                ".tsv", ".txt"
            }
        );

    for (auto& extension : extensions) {

        if (extension.empty()) {

            throw std::runtime_error(
                "Empty index registry extension"
            );
        }

        if (extension.front() != '.') {

            extension = "." + extension;
        }
    }

    const auto settings = config.at("input").value("ultima", Json::object());
    if (settings.contains("compatible_indexes")) {
        const auto& names = settings.at("compatible_indexes");
        if (!names.is_array() || names.empty()) {
            throw std::runtime_error("Ultima compatible_indexes must be a nonempty array");
        }
        std::set<std::string> seen;
        std::set<fs::path> paths;
        IndexRegistry registry(directory, extensions);
        for (const auto& value : names) {
            const auto name = value.get<std::string>();
            if (name.empty() || !seen.insert(name).second) {
                throw std::runtime_error("Empty or duplicate compatible PCR index set");
            }
            if (!paths.insert(registry.resolve(name, registry_settings.value("allow_custom_paths", true))).second) {
                throw std::runtime_error("Duplicate physical PCR registry: " + name);
            }
            const auto identities = load_pcr_selection(
                run, Json{{"indexes", Json::array({name})}}, identifier_column);
            recognized_sets.push_back({{"name", name}, {"wells", identities.size()}});
            for (const auto& [sequence, identity] : identities) {
                result[sequence].push_back(identity);
            }
        }
        return result;
    }

    if (!fs::exists(directory)) {

        return result;
    }

    if (!fs::is_directory(directory)) {

        throw std::runtime_error(
            "Index registry is not a directory: "
            + directory.string()
        );
    }

    std::set<std::string> names;

    for (
        const auto& entry
        : fs::directory_iterator(directory)
    ) {

        if (!entry.is_regular_file()) {

            continue;
        }

        const auto extension =
            entry.path().extension().string();

        if (
            std::find(
                extensions.begin(),
                extensions.end(),
                extension
            ) == extensions.end()
        ) {

            continue;
        }

        const auto name =
            entry.path().stem().string();

        if (!name.starts_with("pcr_ultima_")) {

            continue;
        }

        if (!names.insert(name).second) {

            throw std::runtime_error(
                "Multiple registry files for "
                "Ultima PCR index set: " + name
            );
        }
    }

    for (const auto& name : names) {

        const Json selection = {

            {"indexes", Json::array({name})}
        };

        const auto identities =
            load_pcr_selection(
                run,
                selection,
                identifier_column
            );

        recognized_sets.push_back({

            {"name", name},

            {"wells", identities.size()}
        });

        for (
            const auto& [sequence, identity]
            : identities
        ) {

            result[sequence].push_back(
                identity
            );
        }
    }

    return result;
}


Json pcr_identity_summary(
    const PCRIdentity& identity
)
{
    return {

        {"index_set", identity.index_set},

        {"well", identity.well},

        {"sequence", identity.sequence},

        {"expected_ultima_id",
            optional_string(identity.expected_id)},

        {"index_metadata", identity.metadata}
    };
}


} // anonymous namespace


void reconcile_ultima_inputs(
    const MergedRun& run,
    InputManifest& manifest
)
{
    const auto& config =
        run.modes.front().configuration;

    const auto settings =
        config.at("input").value(
            "ultima",
            Json::object()
        );

    const auto prefix =
        settings.value(
            "prefix",
            std::string("")
        );

    const auto threshold =
        read_count(
            settings,
            "minimum_reads"
        ).value_or(1000000);

    const auto identifier_column =
        settings.value(
            "identifier_column",
            std::string("ultima_id")
        );

    const bool explicit_selection =
        settings.contains("pcr_selection")
        && !settings.at("pcr_selection").is_null();

    std::map<std::string, PCRIdentity> expected;

    if (explicit_selection) {
        if (settings.contains("compatible_indexes")) {
            const auto names = settings.at("compatible_indexes").get<std::vector<std::string>>();
            if (names.empty()) throw std::runtime_error("Empty compatible PCR index population");
            const auto options = parse_index_options(settings.at("pcr_selection"), Json::object());
            for (const auto& item : options.indexes) {
                if (std::find(names.begin(), names.end(), item.set) == names.end()) {
                    throw std::runtime_error("PCR selection outside compatible index sets: " + item.set);
                }
                if (item.ids && item.ids->empty()) throw std::runtime_error("Empty PCR well subset: " + item.set);
            }
        }

        expected =
            load_pcr_selection(
                run,
                settings.at("pcr_selection"),
                identifier_column
            );
    }

    // All modes must agree on PCR discovery policy.

    for (const auto& mode : run.modes) {

        if (
            mode.configuration.at("input").value(
                "ultima",
                Json::object()
            ) != settings
        ) {

            throw std::runtime_error(
                "Incompatible Ultima discovery settings "
                "in mode " + mode.name
            );
        }
    }

    Json recognized_sets = Json::array();

    PCRAnnotationMap annotations;

    if (!explicit_selection) {

        annotations =
            load_automatic_pcr_annotations(
                run,
                identifier_column,
                recognized_sets
            );
    }

    std::size_t annotated_crams = 0;

    std::size_t unannotated_crams = 0;

    std::size_t ambiguous_annotation_crams = 0;

    std::map<std::string, std::size_t>
        annotated_plate_counts;

    std::vector<InputGroup> selected;

    selected.reserve(
        manifest.groups.size()
    );

    Json representation = Json::array();

    Json warnings = Json::array();

    std::set<std::string> observed_expected;

    std::map<std::string, std::string>
        observed_id_sequences;

    std::map<std::string, std::string>
        observed_sequence_ids;

    std::set<std::string> prefix_collections;

    std::uint64_t candidate_reads = 0;

    std::uint64_t selected_reads = 0;

    std::uint64_t candidate_bytes = 0;

    std::size_t candidate_count = 0;

    std::size_t known_counts = 0;

    std::size_t selected_known_counts = 0;

    std::size_t low_representation = 0;

    std::size_t unknown_counts = 0;

    std::size_t missing_wells = 0;


    for (auto& group : manifest.groups) {

        if (group.files.size() != 1) {

            throw std::runtime_error(
                "Ultima PCR discovery requires one "
                "physical CRAM per input group"
            );
        }

        const auto& file =
            group.files.front();

        const auto& path =
            file.stream.path;

        const auto filename =
            path.filename().string();

        if (!matches_prefix(filename, prefix)) {

            manifest.excluded_files.push_back({

                path,

                "ultima_prefix_mismatch"
            });

            continue;
        }

        ++candidate_count;

        candidate_bytes += file.size_bytes;

        const auto identity =
            identify_filename(filename);

        if (!identity && explicit_selection) {

            manifest.excluded_files.push_back({

                path,

                "ultima_unrecognized_pcr_identity"
            });

            warnings.push_back(

                "Cannot reconcile PCR identity: "
                + filename
            );

            continue;
        }

        const auto metrics =
            load_vendor_metrics(path);

        Json row = {

            {"cram_path", path.string()},

            {"cram_bytes", file.size_bytes},

            {"index_set", nullptr},

            {"well", nullptr},

            {"sequence", nullptr},

            {"expected_ultima_id", nullptr},

            {"observed_ultima_id", nullptr},

            {"vendor_sample",
                optional_string(metrics.sample)},

            {"vendor_total_reads",
                optional_count(metrics.total_reads)},

            {"vendor_pf_reads",
                optional_count(metrics.pf_reads)},

            {"metrics_path", metrics.path},

            {"metrics_status", metrics.status},

            {"expected",
                explicit_selection
                ? Json(false)
                : Json(nullptr)},

            {"selected", false}
        };

        if (metrics.total_reads) {

            ++known_counts;

            candidate_reads +=
                *metrics.total_reads;
        }

        if (!metrics.warning.empty()) {

            warnings.push_back(

                filename
                + ": "
                + metrics.warning
            );
        }

        bool include = true;

        bool pcr_matches = false;

        if (identity) {

            row["sequence"] =
                identity->sequence;

            row["observed_ultima_id"] =
                identity->ultima_id;

            if (
                metrics.barcode
                && *metrics.barcode
                    != identity->ultima_id
            ) {

                throw std::runtime_error(

                    "Ultima filename/metrics barcode "
                    "conflict: "
                    + filename
                );
            }

            const auto found =
                expected.find(
                    identity->sequence
                );

            if (found != expected.end()) {

                pcr_matches = true;

                observed_expected.insert(
                    identity->sequence
                );

                row.update(
                    pcr_identity_summary(
                        found->second
                    )
                );

                row["expected"] = true;

                if (
                    found->second.expected_id
                    && *found->second.expected_id
                        != identity->ultima_id
                ) {

                    warnings.push_back(

                        "Run-specific Ultima identifier "
                        "differs from registry: "
                        + filename
                    );
                }
            }

            if (!explicit_selection) {

                const auto annotation =
                    annotations.find(
                        identity->sequence
                    );

                if (
                    annotation == annotations.end()
                ) {

                    row["annotation_status"] =
                        "unknown";

                    ++unannotated_crams;

                } else if (
                    annotation->second.size() != 1
                ) {

                    row["annotation_status"] =
                        "ambiguous";

                    row["annotation_candidates"] =
                        Json::array();

                    for (
                        const auto& candidate
                        : annotation->second
                    ) {

                        row["annotation_candidates"]
                            .push_back(
                                pcr_identity_summary(
                                    candidate
                                )
                            );
                    }

                    ++ambiguous_annotation_crams;

                    warnings.push_back(
                        "Ambiguous PCR plate identity: "
                        + filename
                    );

                } else {

                    const auto& annotation_identity =
                        annotation->second.front();

                    row.update(
                        pcr_identity_summary(
                            annotation_identity
                        )
                    );

                    row["annotation_status"] =
                        "matched";

                    ++annotated_crams;

                    ++annotated_plate_counts[
                        annotation_identity.index_set
                    ];

                    if (
                        annotation_identity.expected_id
                        && *annotation_identity.expected_id
                            != identity->ultima_id
                    ) {

                        warnings.push_back(
                            "Run-specific Ultima identifier "
                            "differs from automatic registry "
                            "annotation: " + filename
                        );
                    }
                }

            } else {

                row["annotation_status"] =
                    pcr_matches
                    ? "explicit_match"
                    : "not_selected";
            }

            // When a collection is explicitly selected,
            // prevent one observed RG from describing
            // multiple biological PCR sequences.

            if (
                !prefix.empty()
                && (!explicit_selection || pcr_matches)
            ) {

                const auto [it, inserted] =
                    observed_id_sequences.emplace(

                        identity->ultima_id,

                        identity->sequence
                    );

                if (
                    !inserted
                    && it->second
                        != identity->sequence
                ) {

                    throw std::runtime_error(

                        "Conflicting PCR sequences "
                        "for Ultima identifier "
                        + identity->ultima_id
                    );
                }

                const auto [seq_it, seq_inserted] =
                    observed_sequence_ids.emplace(

                        identity->sequence,

                        identity->ultima_id
                    );

                if (
                    !seq_inserted
                    && seq_it->second
                        != identity->ultima_id
                ) {

                    throw std::runtime_error(

                        "One PCR sequence has multiple "
                        "observed Ultima identifiers: "
                        + identity->sequence
                    );
                }
            }
        }

        if (!identity) {

            row["annotation_status"] =
                "unrecognized_filename";

            if (!explicit_selection) {

                ++unannotated_crams;
            }
        }

        std::string representation_status;

        if (!metrics.total_reads) {

            ++unknown_counts;

            representation_status =
                "unknown_read_count";

        } else if (*metrics.total_reads == 0) {

            representation_status =
                "vendor_zero_reads";

            // A zero vendor count does not establish
            // that the physical CRAM contains no reads.

            warnings.push_back(

                filename
                + ": vendor reports zero reads; "
                  "physical verification required"
            );

        } else if (*metrics.total_reads < threshold) {

            ++low_representation;

            representation_status =
                "low_representation";

        } else {

            representation_status =
                "represented";
        }

        std::string reason;

        if (
            explicit_selection
            && !pcr_matches
        ) {

            include = false;

            reason = "pcr_not_selected";

        } else if (
            !explicit_selection
            && representation_status
                == "low_representation"
        ) {

            include = false;

            reason =
                "below_ultima_minimum_reads";
        }

        row["status"] =
            representation_status;

        row["selected"] = include;

        row["exclusion_reason"] =
            reason.empty()
            ? Json(nullptr)
            : Json(reason);

        representation.push_back(row);

        if (!include) {

            manifest.excluded_files.push_back({

                path,

                reason
            });

            continue;
        }

        if (metrics.total_reads) {

            ++selected_known_counts;

            selected_reads +=
                *metrics.total_reads;
        }

        group.ultima_metadata = row;

        selected.push_back(
            std::move(group)
        );
    }


    // Preserve missing expected wells in the report.

    for (
        const auto& [sequence, identity]
        : expected
    ) {

        if (
            observed_expected.contains(
                sequence
            )
        ) {

            continue;
        }

        ++missing_wells;

        auto row =
            pcr_identity_summary(identity);

        row.update({

            {"observed_ultima_id", nullptr},

            {"cram_path", nullptr},

            {"cram_bytes", nullptr},

            {"vendor_total_reads", nullptr},

            {"vendor_pf_reads", nullptr},

            {"expected", true},

            {"selected", false},

            {"status", "missing"},

            {"exclusion_reason",
                "expected_pcr_not_found"}
        });

        representation.push_back(
            std::move(row)
        );
    }

    manifest.groups =
        std::move(selected);

    manifest.ultima_discovery = {

        {"prefix",
            prefix.empty()
            ? Json(nullptr)
            : Json(prefix)},

        {"explicit_pcr_selection",
            explicit_selection},

        {"minimum_reads", threshold},

        {"identifier_column",
            identifier_column},

        {"candidate_crams",
            candidate_count},

        {"candidate_cram_bytes",
            candidate_bytes},

        {"expected_pcr_wells",
            expected.size()},

        {"selected_crams",
            manifest.groups.size()},

        {"candidate_known_read_counts",
            known_counts},

        {"selected_known_read_counts",
            selected_known_counts},

        {"candidate_vendor_reads_known_sum",
            candidate_reads},

        {"selected_vendor_reads_known_sum",
            selected_reads},

        {"low_representation_crams",
            low_representation},

        {"unknown_read_count_crams",
            unknown_counts},

        {"missing_expected_wells",
            missing_wells},

        {"automatic_annotation_enabled",
            !explicit_selection},

        {"automatic_registry_sets",
            recognized_sets},

        {"automatically_annotated_crams",
            annotated_crams},

        {"unannotated_crams",
            unannotated_crams},

        {"ambiguous_annotation_crams",
            ambiguous_annotation_crams},

        {"annotated_plate_counts",
            annotated_plate_counts},

        {"warnings", warnings},

        {"pcr_representation", representation}
    };
}



namespace {

struct ManifestInputRow {

    fs::path path;

    std::string group_id;

    std::optional<std::uint64_t> size_bytes;

    std::optional<std::string> pcr_id;

    std::optional<std::string> sequence;

    std::optional<std::string> index_set;

    std::optional<std::string> well;

    std::optional<std::uint64_t> vendor_reads;

    Json source_metadata = Json::object();
};


std::vector<std::string> parse_tsv_line(
    const std::string& line
)
{
    std::vector<std::string> fields;

    std::string field;

    bool quoted = false;

    bool closed_quote = false;

    for (std::size_t i = 0; i < line.size(); ++i) {

        const char c = line[i];

        if (quoted) {

            if (c == '"') {

                if (
                    i + 1 < line.size()
                    && line[i + 1] == '"'
                ) {

                    field += '"';

                    ++i;

                } else {

                    quoted = false;

                    closed_quote = true;
                }

            } else {

                field += c;
            }

        } else if (c == '\t') {

            fields.push_back(field);

            field.clear();

            closed_quote = false;

        } else if (
            c == '"'
            && field.empty()
            && !closed_quote
        ) {

            quoted = true;

        } else {

            if (closed_quote || c == '"') {

                throw std::runtime_error(
                    "Invalid quoting in manifest TSV"
                );
            }

            field += c;
        }
    }

    if (quoted) {

        throw std::runtime_error(
            "Unterminated quoted field in manifest TSV"
        );
    }

    fields.push_back(field);

    return fields;
}


std::optional<std::uint64_t> parse_manifest_integer(
    const std::optional<std::string>& value,
    const std::string& field
)
{
    if (!value || value->empty()) {

        return std::nullopt;
    }

    std::uint64_t result = 0;

    const auto* begin = value->data();

    const auto* end = begin + value->size();

    const auto parsed =
        std::from_chars(begin, end, result);

    if (
        parsed.ec != std::errc{}
        || parsed.ptr != end
    ) {

        throw std::runtime_error(
            "Invalid integer in manifest field "
            + field + ": " + *value
        );
    }

    return result;
}


std::vector<ManifestInputRow> read_tsv_manifest(
    const fs::path& path
)
{
    std::ifstream input(path);

    if (!input) {

        throw std::runtime_error(
            "Cannot open input manifest: "
            + path.string()
        );
    }

    std::string line;

    std::vector<std::string> header;

    std::vector<ManifestInputRow> rows;

    std::size_t line_number = 0;

    while (std::getline(input, line)) {

        ++line_number;

        if (!line.empty() && line.back() == '\r') {

            line.pop_back();
        }

        if (
            line_number == 1
            && line.starts_with("\xEF\xBB\xBF")
        ) {

            line.erase(0, 3);
        }

        if (
            line.empty()
            || line.starts_with("#")
        ) {

            continue;
        }

        const auto fields = parse_tsv_line(line);

        if (header.empty()) {

            header = fields;

            const std::set<std::string> unique(
                header.begin(),
                header.end()
            );

            if (
                unique.size() != header.size()
                || unique.contains("")
                || !unique.contains("path")
            ) {

                throw std::runtime_error(
                    "Manifest TSV requires unique column "
                    "names and a path column"
                );
            }

            continue;
        }

        if (fields.size() != header.size()) {

            throw std::runtime_error(
                "Incorrect manifest field count at line "
                + std::to_string(line_number)
            );
        }

        auto get = [&](const std::string& name)
            -> std::optional<std::string>
        {
            const auto it = std::find(
                header.begin(),
                header.end(),
                name
            );

            if (it == header.end()) {

                return std::nullopt;
            }

            const auto& value =
                fields[std::distance(header.begin(), it)];

            if (value.empty()) {

                return std::nullopt;
            }

            return value;
        };

        ManifestInputRow row;

        const auto physical = get("path");

        if (!physical) {

            throw std::runtime_error(
                "Missing input path at manifest line "
                + std::to_string(line_number)
            );
        }

        if (
            get("stream")
            && *get("stream") != "R1"
        ) {

            throw std::runtime_error(
                "Ultima TSV manifest requires R1 inputs"
            );
        }

        row.path = *physical;

        row.group_id = get("group_id").value_or("");

        row.pcr_id = get("pcr_id");

        row.sequence = get("pcr_sequence");

        row.index_set = get("index_set");

        row.well = get("well");

        row.size_bytes =
            parse_manifest_integer(
                get("size_bytes"),
                "size_bytes"
            );

        row.vendor_reads =
            parse_manifest_integer(
                get("vendor_reads"),
                "vendor_reads"
            );

        // Preserve optional user-supplied metadata.

        for (std::size_t i = 0; i < header.size(); ++i) {

            row.source_metadata[header[i]] =
                fields[i];
        }

        rows.push_back(std::move(row));
    }

    if (input.bad()) {

        throw std::runtime_error(
            "Error reading manifest: " + path.string()
        );
    }

    return rows;
}


std::vector<ManifestInputRow> read_json_manifest(
    const fs::path& path
)
{
    const auto document = load_json_file(path);

    if (
        document.at("manifest_schema_version") != 1
        || document.at("platform") != "ultima"
        || document.at("format") != "cram"
        || document.at("required_streams")
            != Json::array({"R1"})
    ) {

        throw std::runtime_error(
            "Unsupported Ultima JSON input manifest"
        );
    }

    const auto& groups =
        document.at("input_groups");

    if (!groups.is_array()) {

        throw std::runtime_error(
            "Manifest input_groups must be an array"
        );
    }

    if (
        document.at("group_count") != groups.size()
        || document.at("file_count") != groups.size()
    ) {

        throw std::runtime_error(
            "JSON manifest group/file count mismatch"
        );
    }

    std::vector<ManifestInputRow> rows;

    std::uint64_t total_bytes = 0;

    for (const auto& group : groups) {

        const auto& streams =
            group.at("streams");

        if (
            !streams.is_object()
            || streams.size() != 1
            || !streams.contains("R1")
        ) {

            throw std::runtime_error(
                "Invalid Ultima manifest stream layout"
            );
        }

        const auto& file = streams.at("R1");

        if (file.at("stream") != "R1") {

            throw std::runtime_error(
                "Inconsistent manifest stream identity"
            );
        }

        ManifestInputRow row;

        row.path =
            file.at("path").get<std::string>();

        row.group_id =
            group.at("id").get<std::string>();

        row.size_bytes =
            read_count(file, "size_bytes");

        if (!row.size_bytes) {

            throw std::runtime_error(
                "JSON manifest lacks physical file size"
            );
        }

        total_bytes += *row.size_bytes;

        const auto meta =
            group.value("ultima", Json(nullptr));

        if (meta.is_object()) {

            row.pcr_id =
                metadata_string(
                    meta, "observed_ultima_id"
                );

            row.sequence =
                metadata_string(meta, "sequence");

            row.index_set =
                metadata_string(meta, "index_set");

            row.well =
                metadata_string(meta, "well");

            row.vendor_reads =
                read_count(
                    meta, "vendor_total_reads"
                );

            row.source_metadata = meta;
        }

        rows.push_back(std::move(row));
    }

    if (document.at("total_bytes") != total_bytes) {

        throw std::runtime_error(
            "JSON manifest total byte count mismatch"
        );
    }

    return rows;
}


bool path_within(
    const fs::path& path,
    const fs::path& directory
)
{
    const auto relative =
        path.lexically_relative(directory);

    return !relative.empty()
        && *relative.begin() != "..";
}


void reconcile_identity_field(
    std::optional<std::string>& current,
    const std::optional<std::string>& observed,
    const std::string& field,
    const fs::path& path
)
{
    if (!observed) {

        return;
    }

    if (
        current
        && *current != *observed
    ) {

        throw std::runtime_error(
            "Manifest identity conflict for "
            + field + ": " + path.string()
        );
    }

    current = observed;
}

} // anonymous namespace


void load_ultima_input_manifest(
    const MergedRun& run,
    InputManifest& manifest,
    const fs::path& supplied_path
)
{
    const auto source = fs::canonical(supplied_path);

    const auto extension = source.extension().string();

    std::vector<ManifestInputRow> rows;

    if (extension == ".json") {

        rows = read_json_manifest(source);

    } else if (extension == ".tsv") {

        rows = read_tsv_manifest(source);

    } else {

        throw std::runtime_error(
            "Input manifest must be JSON or TSV"
        );
    }

    if (rows.empty()) {

        throw std::runtime_error(
            "Input manifest contains no physical files"
        );
    }

    const auto& config =
        run.modes.front().configuration;

    const auto settings =
        config.at("input").value(
            "ultima",
            Json::object()
        );

    const auto identifier_column =
        settings.value(
            "identifier_column",
            std::string("ultima_id")
        );

    const auto threshold =
        read_count(
            settings,
            "minimum_reads"
        ).value_or(1000000);

    Json recognized_sets = Json::array();

    const auto annotations =
        load_automatic_pcr_annotations(
            run,
            identifier_column,
            recognized_sets
        );

    std::map<
        std::pair<std::string, std::string>,
        PCRIdentity
    > plate_cache;

    std::set<fs::path> seen_paths;

    std::set<std::pair<std::uint64_t, std::uint64_t>>
        seen_inodes;

    std::set<std::string> seen_groups;

    std::map<
        std::string,
        std::optional<std::string>
    > observed_id_sequences;

    std::map<std::string, std::string>
        observed_sequence_ids;

    Json representation = Json::array();

    Json warnings = Json::array();

    std::uint64_t total_reads = 0;

    std::size_t known_counts = 0;

    std::size_t low_representation = 0;

    std::size_t identified_files = 0;

    std::size_t ordinal = 0;

    for (auto& row : rows) {

        ++ordinal;

        auto path = row.path;

        if (path.empty()) {

            throw std::runtime_error(
                "Empty physical path in manifest"
            );
        }

        if (path.is_relative()) {

            path = source.parent_path() / path;
        }

        path = fs::canonical(path);

        if (
            !fs::is_regular_file(path)
            || path.extension() != ".cram"
        ) {

            throw std::runtime_error(
                "Manifest input is not a CRAM file: "
                + path.string()
            );
        }

        if (!seen_paths.insert(path).second) {

            throw std::runtime_error(
                "Duplicate physical input: "
                + path.string()
            );
        }

        struct stat physical_stat {};

        if (::stat(path.c_str(), &physical_stat) != 0) {

            throw std::runtime_error(
                "Cannot stat manifest input: "
                + path.string()
            );
        }

        const auto inode = std::make_pair(

            static_cast<std::uint64_t>(
                physical_stat.st_dev
            ),

            static_cast<std::uint64_t>(
                physical_stat.st_ino
            )
        );

        if (!seen_inodes.insert(inode).second) {

            throw std::runtime_error(
                "Duplicate physical input inode: "
                + path.string()
            );
        }

        if (
            path_within(
                path,
                manifest.output_directory
            )
            || path_within(
                manifest.output_directory,
                path.parent_path()
            )
        ) {

            throw std::runtime_error(
                "Output directory overlaps manifest input: "
                + path.string()
            );
        }

        std::ifstream readable(
            path,
            std::ios::binary
        );

        if (!readable) {

            throw std::runtime_error(
                "Cannot read manifest input: "
                + path.string()
            );
        }

        const auto size = fs::file_size(path);

        if (size == 0) {

            throw std::runtime_error(
                "Empty input file: " + path.string()
            );
        }

        if (
            row.size_bytes
            && *row.size_bytes != size
        ) {

            throw std::runtime_error(
                "Manifest input size mismatch: "
                + path.string()
            );
        }

        if (row.sequence) {

            row.sequence =
                normalize_sequence(*row.sequence);
        }

        // Reconcile saved and current PCR identities.

        const auto filename =
            identify_filename(
                path.filename().string()
            );

        if (filename) {

            reconcile_identity_field(
                row.pcr_id,
                filename->ultima_id,
                "PCR identifier",
                path
            );

            reconcile_identity_field(
                row.sequence,
                filename->sequence,
                "PCR sequence",
                path
            );
        }

        const auto metrics =
            load_vendor_metrics(path);

        reconcile_identity_field(
            row.pcr_id,
            metrics.barcode,
            "vendor PCR identifier",
            path
        );

        if (
            row.vendor_reads
            && metrics.total_reads
            && *row.vendor_reads
                != *metrics.total_reads
        ) {

            throw std::runtime_error(
                "Manifest vendor read-count mismatch: "
                + path.string()
            );
        }

        if (!metrics.warning.empty()) {

            warnings.push_back(
                path.string() + ": " + metrics.warning
            );
        }

        if (row.index_set.has_value() != row.well.has_value()) {

            throw std::runtime_error(
                "Manifest plate and well must be "
                "specified together"
            );
        }

        std::optional<PCRIdentity> annotation;

        std::string annotation_status = "unknown";

        // Validate explicitly supplied plate identities.

        if (row.index_set && row.well) {

            const auto key = std::make_pair(
                *row.index_set,
                *row.well
            );

            auto it = plate_cache.find(key);

            if (it == plate_cache.end()) {

                const Json selection = {
                    {
                        "indexes",
                        Json::array({
                            {
                                {"name", *row.index_set},
                                {"ids", Json::array({*row.well})}
                            }
                        })
                    }
                };

                const auto loaded =
                    load_pcr_selection(
                        run,
                        selection,
                        identifier_column
                    );

                if (loaded.size() != 1) {

                    throw std::runtime_error(
                        "Manifest PCR well does not "
                        "resolve to one identity"
                    );
                }

                it = plate_cache.emplace(
                    key,
                    loaded.begin()->second
                ).first;
            }

            annotation = it->second;

            reconcile_identity_field(
                row.sequence,
                annotation->sequence,
                "PCR registry sequence",
                path
            );

            annotation_status = "manifest_match";

        } else if (row.sequence) {

            const auto it =
                annotations.find(*row.sequence);

            if (
                it != annotations.end()
                && it->second.size() == 1
            ) {

                annotation = it->second.front();

                annotation_status = "matched";

            } else if (it != annotations.end()) {

                annotation_status = "ambiguous";
            }
        }

        if (
            annotation
            && annotation->expected_id
            && row.pcr_id
            && *annotation->expected_id != *row.pcr_id
        ) {

            warnings.push_back(
                "Run-specific PCR identifier differs "
                "from registry: " + path.string()
            );
        }

        // Enforce identity consistency across wafers.

        if (row.pcr_id) {

            if (
                row.pcr_id->empty()
                || row.pcr_id->find_first_of(
                    "\t\r\n"
                ) != std::string::npos
            ) {

                throw std::runtime_error(
                    "Invalid manifest PCR identifier"
                );
            }

            const auto [it, inserted] =
                observed_id_sequences.emplace(
                    *row.pcr_id,
                    row.sequence
                );

            if (!inserted) {

                if (
                    !it->second
                    || !row.sequence
                    || *it->second != *row.sequence
                ) {

                    throw std::runtime_error(
                        "Conflicting or unresolved PCR "
                        "sequence for repeated identifier: "
                        + *row.pcr_id
                    );
                }
            }

            if (row.sequence) {

                const auto [seq_it, seq_inserted] =
                    observed_sequence_ids.emplace(
                        *row.sequence,
                        *row.pcr_id
                    );

                if (
                    !seq_inserted
                    && seq_it->second != *row.pcr_id
                ) {

                    throw std::runtime_error(
                        "PCR sequence has multiple "
                        "manifest identifiers"
                    );
                }

                ++identified_files;
            }
        }

        if (!row.pcr_id || !row.sequence) {

            warnings.push_back(
                "Incomplete PCR identity; physical "
                "preflight required: " + path.string()
            );
        }

        // A manifest explicitly selects every listed
        // physical input. Never apply read filtering.

        std::string status = "unknown_read_count";

        if (metrics.total_reads) {

            ++known_counts;

            total_reads += *metrics.total_reads;

            if (*metrics.total_reads == 0) {

                status = "vendor_zero_reads";

            } else if (*metrics.total_reads < threshold) {

                status = "low_representation";

                ++low_representation;

            } else {

                status = "represented";
            }
        }

        Json metadata = {

            {"cram_path", path.string()},

            {"cram_bytes", size},

            {"observed_ultima_id",
                optional_string(row.pcr_id)},

            {"sequence",
                optional_string(row.sequence)},

            {"index_set", nullptr},

            {"well", nullptr},

            {"expected_ultima_id", nullptr},

            {"vendor_sample",
                optional_string(metrics.sample)},

            {"vendor_total_reads",
                optional_count(metrics.total_reads)},

            {"vendor_pf_reads",
                optional_count(metrics.pf_reads)},

            {"saved_vendor_reads",
                optional_count(row.vendor_reads)},

            {"metrics_path", metrics.path},

            {"metrics_status", metrics.status},

            {"annotation_status", annotation_status},

            {"expected", true},

            {"selected", true},

            {"status", status},

            {"exclusion_reason", nullptr},

            {"manifest_row", ordinal},

            {"source_metadata", row.source_metadata}
        };

        if (annotation) {

            metadata.update(
                pcr_identity_summary(*annotation)
            );
        }

        InputGroup group;

        group.id =
            row.group_id.empty()
            ? "manifest_" + std::to_string(ordinal)
            : row.group_id;

        if (!seen_groups.insert(group.id).second) {

            throw std::runtime_error(
                "Duplicate manifest group ID: "
                + group.id
            );
        }

        group.files.push_back({

            {
                "R1",
                path,
                InputRecordFormat::Alignment
            },

            size
        });

        group.ultima_metadata = metadata;

        representation.push_back(metadata);

        manifest.groups.push_back(
            std::move(group)
        );
    }

    manifest.ultima_discovery = {

        {"input_selection", "explicit_manifest"},

        {"manifest_source", source.string()},

        {"manifest_format", extension.substr(1)},

        {"minimum_reads", threshold},

        {"automatic_threshold_applied", false},

        {"candidate_crams", rows.size()},

        {"selected_crams", rows.size()},

        {"candidate_cram_bytes",
            manifest.total_bytes()},

        {"candidate_known_read_counts",
            known_counts},

        {"selected_known_read_counts",
            known_counts},

        {"candidate_vendor_reads_known_sum",
            total_reads},

        {"selected_vendor_reads_known_sum",
            total_reads},

        {"low_representation_crams",
            low_representation},

        {"unknown_read_count_crams",
            rows.size() - known_counts},

        {"identified_crams", identified_files},

        {"distinct_observed_pcr_ids",
            observed_id_sequences.size()},

        {"automatic_registry_sets",
            recognized_sets},

        {"warnings", warnings},

        {"pcr_representation", representation}
    };
}


} // namespace unidex
