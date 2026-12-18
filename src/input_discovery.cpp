#include "unidex/input_discovery.hpp"
#include "unidex/run_paths.hpp"
#include "unidex/ultima_discovery.hpp"

#include <fnmatch.h>
#include <sys/stat.h>

#include <algorithm>
#include <fstream>
#include <limits>
#include <map>
#include <regex>
#include <set>
#include <stdexcept>
#include <tuple>

namespace unidex {

namespace {

namespace fs = std::filesystem;
using Json = nlohmann::json;


bool matches(
    const std::string& pattern,
    const std::string& value
)
{
    return fnmatch(
        pattern.c_str(),
        value.c_str(),
        0
    ) == 0;
}


bool matches_any(
    const std::vector<std::string>& patterns,
    const std::string& value
)
{
    return std::any_of(
        patterns.begin(),
        patterns.end(),
        [&](const auto& pattern) {
            return matches(pattern, value);
        }
    );
}


std::vector<fs::path> list_files(
    const fs::path& directory,
    bool recursive
)
{
    std::vector<fs::path> files;

    auto add_file = [&](const auto& entry) {

        if (entry.is_regular_file()) {
            files.push_back(entry.path());
        }
    };

    if (recursive) {

        for (
            const auto& entry
            : fs::recursive_directory_iterator(directory)
        ) {
            add_file(entry);
        }

    } else {

        for (
            const auto& entry
            : fs::directory_iterator(directory)
        ) {
            add_file(entry);
        }
    }

    std::sort(files.begin(), files.end());

    return files;
}


bool is_fastq(const fs::path& path)
{
    const auto name =
        path.filename().string();

    return name.ends_with(".fastq")
        || name.ends_with(".fastq.gz")
        || name.ends_with(".fq")
        || name.ends_with(".fq.gz");
}


// Check that a selected file can be opened.
// Do not decode sequencing records here.

DiscoveredFile make_file(
    const std::string& stream,
    const fs::path& path,
    InputRecordFormat format,
    std::set<fs::path>& seen
)
{
    const auto canonical =
        fs::canonical(path);

    if (!seen.insert(canonical).second) {

        throw std::runtime_error(
            "Input file discovered more than once: "
            + canonical.string()
        );
    }

    std::ifstream input(
        canonical,
        std::ios::binary
    );

    if (!input) {

        throw std::runtime_error(
            "Cannot read input file: "
            + canonical.string()
        );
    }

    const auto size = fs::file_size(canonical);

    if (size == 0) {

        throw std::runtime_error(
            "Empty input file: "
            + canonical.string()
        );
    }

    return {
        {stream, canonical, format},
        size
    };
}


// Remove FASTQ and compression suffixes before grouping.

std::string fastq_stem(
    const fs::path& path
)
{
    auto name = path.filename().string();

    if (name.ends_with(".gz")) {
        name.resize(name.size() - 3);
    }

    if (name.ends_with(".fastq")) {
        name.resize(name.size() - 6);

    } else if (name.ends_with(".fq")) {
        name.resize(name.size() - 3);
    }

    return name;
}


struct IlluminaIdentity {

    std::string group;

    std::optional<unsigned int> lane;

    std::optional<unsigned int> chunk;
};


IlluminaIdentity identify_illumina_file(
    const fs::path& path,
    const fs::path& directory,
    const std::string& stream
)
{
    const auto stem = fastq_stem(path);

    const auto token =
        "_" + stream + "_";

    const auto position =
        stem.find(token);

    if (
        position == std::string::npos
        || stem.find(token, position + token.size())
            != std::string::npos
    ) {

        throw std::runtime_error(
            "Cannot uniquely identify stream token in "
            + path.string()
        );
    }

    const auto prefix =
        stem.substr(0, position);

    const auto suffix =
        stem.substr(position + token.size());

    const auto parent =
        path.parent_path()
            .lexically_relative(directory);

    // Retain the parent directory, prefix and suffix.
    // Replace only the physical stream identifier.

    const auto group_name =
        prefix + "_{stream}_" + suffix;

    IlluminaIdentity result;

    result.group =
        (parent / group_name)
            .lexically_normal().string();

    static const std::regex lane_pattern(
        R"((?:^|_)L([0-9]+)$)"
    );

    static const std::regex chunk_pattern(
        R"(^([0-9]+)$)"
    );

    std::smatch match;

    if (
        std::regex_search(
            prefix,
            match,
            lane_pattern
        )
    ) {

        result.lane =
            static_cast<unsigned int>(
                std::stoul(match[1].str())
            );
    }

    if (
        std::regex_match(
            suffix,
            match,
            chunk_pattern
        )
    ) {

        result.chunk =
            static_cast<unsigned int>(
                std::stoul(match[1].str())
            );
    }

    return result;
}


void discover_illumina(
    InputManifest& manifest
)
{
    const auto& settings =
        manifest.discovery_settings;

    const auto patterns =
        settings.at("patterns");

    const auto file_prefix =
        settings.value(
            "file_prefix",
            std::string("Undetermined")
        );

    const bool recursive =
        settings.value("recursive", false);

    const auto lane_detection =
        settings.value(
            "lane_detection",
            std::string("auto")
        );

    const auto lane_order =
        settings.value(
            "lane_order",
            std::string("ascending")
        );

    if (lane_detection != "auto") {

        throw std::runtime_error(
            "Only automatic lane detection is "
            "currently implemented"
        );
    }

    if (
        lane_order != "ascending"
        && lane_order != "descending"
    ) {

        throw std::runtime_error(
            "Unsupported lane ordering: " + lane_order
        );
    }

    std::map<std::string, InputGroup> groups;

    std::set<fs::path> seen;

    for (
        const auto& path
        : list_files(
            manifest.input_directory,
            recursive
        )
    ) {

        if (!is_fastq(path)) {
            continue;
        }

        const auto filename =
            path.filename().string();

        if (
            !file_prefix.empty()
            && !filename.starts_with(file_prefix)
        ) {

            manifest.excluded_files.push_back({
                path,
                "file_prefix_mismatch"
            });

            continue;
        }

        std::vector<std::string> matching_streams;

        for (
            const auto& [stream, pattern]
            : patterns.items()
        ) {

            if (
                matches(
                    pattern.get<std::string>(),
                    filename
                )
            ) {
                matching_streams.push_back(stream);
            }
        }

        if (matching_streams.empty()) {

            manifest.excluded_files.push_back({
                path,
                "no_matching_stream_pattern"
            });

            continue;
        }

        if (matching_streams.size() != 1) {

            throw std::runtime_error(
                "File matches multiple logical streams: "
                + path.string()
            );
        }

        const auto& stream =
            matching_streams.front();

        if (
            std::find(
                manifest.required_streams.begin(),
                manifest.required_streams.end(),
                stream
            ) == manifest.required_streams.end()
        ) {

            manifest.excluded_files.push_back({
                path,
                "stream_not_required"
            });

            continue;
        }

        const auto identity = identify_illumina_file(path, manifest.input_directory, stream);
        auto& group = groups[identity.group];
        group.id = identity.group;
        group.lane = identity.lane;
        group.chunk = identity.chunk;

        for (const auto& file : group.files) {

            if (file.stream.name == stream) {

                throw std::runtime_error(
                    "Duplicate stream "
                    + stream
                    + " in input group "
                    + group.id
                );
            }
        }

        group.files.push_back(
            make_file(
                stream,
                path,
                InputRecordFormat::Fastq,
                seen
            )
        );
    }

    for (auto& [id, group] : groups) {

        // Check completeness and arrange files in
        // the manifest's required logical stream order.

        std::vector<DiscoveredFile> ordered;

        for (
            const auto& stream
            : manifest.required_streams
        ) {

            const auto it = std::find_if(
                group.files.begin(),
                group.files.end(),
                [&](const auto& file) {
                    return file.stream.name == stream;
                }
            );

            if (it == group.files.end()) {

                throw std::runtime_error(
                    "Missing required stream "
                    + stream
                    + " in input group "
                    + id
                );
            }

            ordered.push_back(*it);
        }

        group.files = std::move(ordered);

        manifest.groups.push_back(
            std::move(group)
        );
    }

    std::sort(
        manifest.groups.begin(),
        manifest.groups.end(),
        [&](const auto& a, const auto& b) {

            if (a.lane.has_value() != b.lane.has_value()) {
                return a.lane.has_value();
            }

            if (a.lane && b.lane && a.lane != b.lane) {

                return lane_order == "descending"
                    ? *a.lane > *b.lane
                    : *a.lane < *b.lane;
            }

            if (a.chunk != b.chunk) {
                return a.chunk < b.chunk;
            }

            return a.id < b.id;
        }
    );
}


void discover_ultima(
    InputManifest& manifest,
    const Json& ultima_settings
)
{
    if (
        manifest.required_streams.size() != 1
        || manifest.required_streams.front() != "R1"
    ) {

        throw std::runtime_error(
            "Current Ultima discovery requires "
            "one logical R1 stream"
        );
    }

    const auto& settings =
        manifest.discovery_settings;

    const auto patterns =
        settings.at("patterns")
            .get<std::vector<std::string>>();

    const auto exclusions =
        settings.value(
            "exclude_patterns",
            std::vector<std::string>{}
        );

    const bool recursive =
        settings.value("recursive", true);

    const auto prefix =
        ultima_settings.value(
            "prefix",
            std::string("")
        );

    std::set<fs::path> seen;

    for (
        const auto& path
        : list_files(
            manifest.input_directory,
            recursive
        )
    ) {

        const auto filename =
            path.filename().string();

        const auto relative =
            path.lexically_relative(
                manifest.input_directory
            ).string();

        if (!matches_any(patterns, filename)) {
            continue;
        }

        std::string exclusion;

        for (const auto& pattern : exclusions) {

            if (
                matches(pattern, filename)
                || matches(pattern, relative)
            ) {

                exclusion = pattern;
                break;
            }
        }

        if (!exclusion.empty()) {

            manifest.excluded_files.push_back({
                path,
                "exclude_pattern:" + exclusion
            });

            continue;
        }

        if (!prefix.empty()) {

            const bool prefix_matches =
                filename.starts_with(prefix)
                && (
                    filename.size() == prefix.size()
                    || filename[prefix.size()] == '_'
                    || filename[prefix.size()] == '-'
                    || prefix.back() == '_'
                    || prefix.back() == '-'
                );

            if (!prefix_matches) {

                manifest.excluded_files.push_back({

                    path,

                    "ultima_prefix_mismatch"
                });

                continue;
            }
        }

        if (path.extension() != ".cram") {

            throw std::runtime_error(
                "Ultima discovery currently requires "
                "CRAM files: " + path.string()
            );
        }

        InputGroup group;

        group.id = relative;

        group.files.push_back(
            make_file(
                "R1",
                path,
                InputRecordFormat::Alignment,
                seen
            )
        );

        manifest.groups.push_back(
            std::move(group)
        );
    }
}



// Generic physical input preparation.

bool generic_format_matches(
    const fs::path& path,
    const std::string& format
)
{
    if (format == "fastq") {

        return is_fastq(path);
    }

    if (format == "bam") {

        return path.extension() == ".bam";
    }

    if (format == "cram") {

        return path.extension() == ".cram";
    }

    return false;
}


bool within_directory(
    const fs::path& path,
    const fs::path& directory
)
{
    const auto relative =
        path.lexically_relative(directory);

    return !relative.empty()
        && *relative.begin() != "..";
}


void load_generic_manifest(
    InputManifest& manifest,
    const fs::path& source
)
{
    if (source.extension() != ".json") {

        throw std::runtime_error(
            "Generic input manifests must be JSON"
        );
    }

    const auto document = load_json_file(source);

    if (
        document.at("manifest_schema_version") != 1
        || document.at("format") != manifest.format
    ) {

        throw std::runtime_error(
            "Incompatible generic input manifest"
        );
    }

    if (
        document.contains("platform")
        && document.at("platform") != manifest.platform
    ) {

        throw std::runtime_error(
            "Manifest platform disagrees with configuration"
        );
    }

    const auto& groups =
        document.at("input_groups");

    if (!groups.is_array() || groups.empty()) {

        throw std::runtime_error(
            "Input manifest requires nonempty input_groups"
        );
    }

    if (
        manifest.format != "fastq"
        && manifest.required_streams.size() != 1
    ) {

        throw std::runtime_error(
            "Current alignment input reader supports "
            "one physical sequence stream"
        );
    }

    std::set<fs::path> seen;

    std::set<std::string> identifiers;

    std::set<std::pair<std::uint64_t, std::uint64_t>>
        seen_inodes;

    for (const auto& row : groups) {

        InputGroup group;

        group.id =
            row.at("id").get<std::string>();

        if (
            group.id.empty()
            || !identifiers.insert(group.id).second
        ) {

            throw std::runtime_error(
                "Empty or duplicate input group identifier"
            );
        }

        const auto& streams =
            row.at("streams");

        if (!streams.is_object()) {

            throw std::runtime_error(
                "Manifest streams must be an object"
            );
        }

        for (
            const auto& name
            : manifest.required_streams
        ) {

            if (!streams.contains(name)) {

                throw std::runtime_error(
                    "Missing required stream "
                    + name + " in " + group.id
                );
            }

            const auto& entry =
                streams.at(name);

            fs::path physical =
                entry.is_string()
                ? entry.get<std::string>()
                : entry.at("path").get<std::string>();

            if (physical.is_relative()) {

                physical =
                    source.parent_path() / physical;
            }

            physical = fs::canonical(physical);

            if (
                !fs::is_regular_file(physical)
                || !generic_format_matches(
                    physical, manifest.format
                )
            ) {

                throw std::runtime_error(
                    "Invalid manifest input: "
                    + physical.string()
                );
            }

            if (
                within_directory(
                    physical,
                    manifest.output_directory
                )
                || within_directory(
                    manifest.output_directory,
                    physical.parent_path()
                )
            ) {

                throw std::runtime_error(
                    "Output overlaps physical input"
                );
            }

            struct stat info {};

            if (::stat(physical.c_str(), &info) != 0) {

                throw std::runtime_error(
                    "Cannot stat input: "
                    + physical.string()
                );
            }

            const auto inode = std::make_pair(
                static_cast<std::uint64_t>(info.st_dev),
                static_cast<std::uint64_t>(info.st_ino)
            );

            if (!seen_inodes.insert(inode).second) {

                throw std::runtime_error(
                    "Duplicate physical input inode"
                );
            }

            auto file = make_file(
                name,
                physical,
                manifest.format == "fastq"
                ? InputRecordFormat::Fastq
                : InputRecordFormat::Alignment,
                seen
            );

            if (
                entry.is_object()
                && entry.contains("size_bytes")
                && entry.at("size_bytes")
                    != file.size_bytes
            ) {

                throw std::runtime_error(
                    "Manifest file-size mismatch: "
                    + physical.string()
                );
            }

            group.files.push_back(
                std::move(file)
            );
        }

        manifest.groups.push_back(
            std::move(group)
        );
    }
}


void discover_generic(
    InputManifest& manifest
)
{
    if (manifest.required_streams.size() != 1) {

        throw std::runtime_error(
            "Generic automatic discovery requires one "
            "logical stream. Use an explicit manifest "
            "for synchronized multiple-stream inputs."
        );
    }

    const auto& settings =
        manifest.discovery_settings;

    const auto patterns =
        settings.at("patterns")
            .get<std::vector<std::string>>();

    const auto exclusions =
        settings.value(
            "exclude_patterns",
            std::vector<std::string>{}
        );

    std::set<fs::path> seen;

    for (
        const auto& path
        : list_files(
            manifest.input_directory,
            settings.value("recursive", false)
        )
    ) {

        if (
            !generic_format_matches(
                path, manifest.format
            )
            || !matches_any(
                patterns,
                path.filename().string()
            )
        ) {

            continue;
        }

        const auto relative =
            path.lexically_relative(
                manifest.input_directory
            ).string();

        if (
            matches_any(exclusions, relative)
            || matches_any(
                exclusions,
                path.filename().string()
            )
        ) {

            manifest.excluded_files.push_back({
                path,
                "exclude_pattern"
            });

            continue;
        }

        InputGroup group;

        group.id = relative;

        group.files.push_back(
            make_file(
                manifest.required_streams.front(),
                path,
                manifest.format == "fastq"
                ? InputRecordFormat::Fastq
                : InputRecordFormat::Alignment,
                seen
            )
        );

        manifest.groups.push_back(
            std::move(group)
        );
    }
}


std::vector<std::string> required_streams(
    const MergedRun& run
)
{
    std::set<std::string> required;

    for (const auto& mode : run.modes) {

        const auto& cfg = mode.configuration;

        if (cfg.contains("read_structure")) {

            for (
                const auto& [stream, definition]
                : cfg.at("read_structure").items()
            ) {
                required.insert(stream);
            }
        }

        const auto& input = cfg.at("input");

        if (input.contains("required_streams")) {

            for (
                const auto& stream
                : input.at("required_streams")
            ) {
                required.insert(
                    stream.get<std::string>()
                );
            }
        }
    }

    std::vector<std::string> result;

    for (
        const auto* name
        : {"R1", "I1", "I2", "R2"}
    ) {

        if (required.erase(name)) {
            result.emplace_back(name);
        }
    }

    result.insert(
        result.end(),
        required.begin(),
        required.end()
    );

    return result;
}


}  // anonymous namespace


InputManifest discover_input(
    const MergedRun& run
)
{
    if (run.modes.empty()) {

        throw std::runtime_error(
            "No modes available for input discovery"
        );
    }

    InputManifest result;

    result.run = run.name;

    const auto& first =
        run.modes.front().configuration;

    const auto paths =
        resolve_run_paths(
            first,
            run.name,
            run.installation_root
        );

    const auto explicit_manifest =
        first.at("input").value(
            "manifest",
            Json(nullptr)
        );

    if (!explicit_manifest.is_null()) {

        if (
            !explicit_manifest.is_string()
            || explicit_manifest.get<std::string>().empty()
        ) {

            throw std::runtime_error(
                "input.manifest must be a nonempty path"
            );
        }

        fs::path manifest_path =
            explicit_manifest.get<std::string>();

        // Relative manifest paths are relative to the
        // run configuration, not the working directory.

        if (manifest_path.is_relative()) {

            manifest_path =
                run.source_file.parent_path()
                / manifest_path;
        }

        manifest_path =
            fs::canonical(manifest_path);

        result.platform =
            first.at("input").at("platform")
                .get<std::string>();

        result.format =
            first.at("input").at("format")
                .get<std::string>();

        result.required_streams =
            required_streams(run);

        if (result.required_streams.empty()) {

            throw std::runtime_error(
                "No required manifest streams"
            );
        }

        result.input_directory =
            manifest_path.parent_path();

        result.output_directory =
            fs::weakly_canonical(
                paths.output_directory
            );

        for (const auto& mode : run.modes) {

            const auto& cfg =
                mode.configuration;

            const auto& input =
                cfg.at("input");

            const auto mode_paths =
                resolve_run_paths(
                    cfg,
                    run.name,
                    run.installation_root
                );

            if (
                input.value(
                    "manifest",
                    Json(nullptr)
                ) != explicit_manifest

                || input.at("platform")
                    != result.platform

                || input.at("format")
                    != result.format

                || fs::weakly_canonical(
                    mode_paths.output_directory
                ) != result.output_directory

                || input.value(
                    "ultima",
                    Json::object()
                ) != first.at("input").value(
                    "ultima",
                    Json::object()
                )

                || cfg.value(
                    "index_registry",
                    Json::object()
                ) != first.value(
                    "index_registry",
                    Json::object()
                )

                || cfg.at("paths").at("indexes")
                    != first.at("paths").at("indexes")
            ) {

                throw std::runtime_error(
                    "Incompatible shared manifest "
                    "settings in mode " + mode.name
                );
            }
        }

        result.discovery_settings = {

            {"method", "explicit_manifest"},

            {"manifest", manifest_path.string()},

            {"automatic_filters_applied", false}
        };

        if (
            ultima_pcr_enabled(first.at("input"))
            && result.format == "cram"
        ) {

            if (
                result.required_streams
                != std::vector<std::string>{"R1"}
            ) {

                throw std::runtime_error(
                    "Ultima PCR discovery requires R1"
                );
            }

            load_ultima_input_manifest(
                run,
                result,
                manifest_path
            );

        } else {

            load_generic_manifest(
                result,
                manifest_path
            );
        }

        return result;
    }

    if (!fs::is_directory(paths.input_directory)) {

        throw std::runtime_error(
            "Input directory does not exist: "
            + paths.input_directory.string()
        );
    }

    result.input_directory =
        fs::canonical(paths.input_directory);

    result.output_directory =
        fs::weakly_canonical(paths.output_directory);

    // Reject identical paths and output directories
    // nested within the sequencing input directory.

    const auto output_relative =
        result.output_directory.lexically_relative(
            result.input_directory
        );

    if (
        result.input_directory == result.output_directory
        || (
            !output_relative.empty()
            && *output_relative.begin() != ".."
        )
    ) {

        throw std::runtime_error(
            "Output directory cannot be inside "
            "the input directory"
        );
    }

    result.platform =
        first.at("input").at("platform")
            .get<std::string>();

    result.format =
        first.at("input").at("format")
            .get<std::string>();

    if (
        result.platform != "illumina"
        && result.platform != "ultima"
        && result.platform != "generic"
    ) {

        throw std::runtime_error(
            "Automatic discovery is not implemented "
            "for platform: " + result.platform
        );
    }

    result.discovery_settings =
        first.at("input")
            .at("discovery")
            .at(result.platform);

    // All selected modes must share compatible physical
    // inputs and discovery settings.

    for (const auto& mode : run.modes) {

        const auto& cfg = mode.configuration;

        const auto mode_paths =
            resolve_run_paths(
                cfg,
                run.name,
                run.installation_root
            );

        const auto& input = cfg.at("input");

        if (
            fs::weakly_canonical(
                mode_paths.input_directory
            ) != result.input_directory

            || fs::weakly_canonical(
                mode_paths.output_directory
            ) != result.output_directory

            || input.at("platform") != result.platform

            || input.at("format") != result.format

            || ultima_pcr_enabled(input) != ultima_pcr_enabled(first.at("input"))

            || input.at("discovery")
                .at(result.platform)
                    != result.discovery_settings
        ) {

            throw std::runtime_error(
                "Incompatible shared input settings "
                "in mode " + mode.name
            );
        }
    }

    result.required_streams =
        required_streams(run);

    if (result.required_streams.empty()) {

        throw std::runtime_error(
            "No required input streams"
        );
    }

    if (result.platform == "illumina") {

        if (result.format != "fastq") {

            throw std::runtime_error(
                "Illumina discovery requires FASTQ format"
            );
        }

        discover_illumina(result);

    } else if (result.platform == "generic"
               || !ultima_pcr_enabled(first.at("input"))) {

        discover_generic(result);

    } else {

        if (result.format != "cram") {

            throw std::runtime_error(
                "Ultima discovery requires CRAM format"
            );
        }

        discover_ultima(
            result,
            first.at("input").value(
                "ultima",
                Json::object()
            )
        );

        reconcile_ultima_inputs(
            run,
            result
        );
    }

    if (result.groups.empty()) {

        throw std::runtime_error(
            "No compatible sequencing files discovered in "
            + result.input_directory.string()
        );
    }

    return result;
}


nlohmann::json DiscoveredFile::summary() const
{
    return {

        {"stream", stream.name},

        {"path", stream.path.string()},

        {"size_bytes", size_bytes}
    };
}


nlohmann::json ExcludedFile::summary() const
{
    return {

        {"path", path.string()},

        {"reason", reason}
    };
}


std::vector<InputStreamSpec>
InputGroup::stream_specs() const
{
    std::vector<InputStreamSpec> result;

    for (const auto& file : files) {
        result.push_back(file.stream);
    }

    return result;
}


std::uint64_t InputGroup::total_bytes() const
{
    std::uint64_t result = 0;

    for (const auto& file : files) {
        result += file.size_bytes;
    }

    return result;
}


nlohmann::json InputGroup::summary() const
{
    Json streams = Json::object();

    for (const auto& file : files) {

        streams[file.stream.name] =
            file.summary();
    }

    return {

        {"id", id},

        {"lane",
            lane ? Json(*lane) : Json(nullptr)},

        {"chunk",
            chunk ? Json(*chunk) : Json(nullptr)},

        {"streams", streams},

        {"total_bytes", total_bytes()},

        {"ultima", ultima_metadata}
    };
}


std::uint64_t InputManifest::total_bytes() const
{
    std::uint64_t result = 0;

    for (const auto& group : groups) {
        result += group.total_bytes();
    }

    return result;
}


std::size_t InputManifest::file_count() const
{
    std::size_t result = 0;

    for (const auto& group : groups) {
        result += group.files.size();
    }

    return result;
}


nlohmann::json InputManifest::summary() const
{
    Json input_groups = Json::array();

    Json exclusions = Json::array();

    for (const auto& group : groups) {
        input_groups.push_back(group.summary());
    }

    for (const auto& file : excluded_files) {
        exclusions.push_back(file.summary());
    }

    return {

        {"manifest_schema_version", 1},

        {"status", "discovered_not_preflighted"},

        {"execution_ready", false},

        {"run", run},

        {"platform", platform},

        {"format", format},

        {"input_directory", input_directory.string()},

        {"output_directory", output_directory.string()},

        {"required_streams", required_streams},

        {"discovery_settings", discovery_settings},

        {"group_count", groups.size()},

        {"file_count", file_count()},

        {"total_bytes", total_bytes()},

        {"excluded_file_count", excluded_files.size()},

        {"excluded_files", exclusions},

        {"input_groups", input_groups},

        {"ultima_discovery", ultima_discovery}
    };
}

}  // namespace unidex
