#include "unidex/configuration.hpp"

#include <algorithm>
#include <fstream>
#include <regex>
#include <set>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

using Json = nlohmann::json;
namespace fs = std::filesystem;


// ============================================================
// Internal helpers
// ============================================================

bool valid_name(const std::string& name)
{
    static const std::regex pattern(
        "^[A-Za-z0-9_.-]+$"
    );

    return name != "."
        && name != ".."
        && std::regex_match(name, pattern);
}


void require_object(
    const Json& document,
    const std::string& context
)
{
    if (!document.is_object()) {

        throw std::runtime_error(
            context + " must be a JSON object"
        );
    }
}


void require_schema_version(
    const Json& document,
    const std::string& context,
    bool required
)
{
    if (!document.contains("schema_version")) {

        if (required) {

            throw std::runtime_error(
                context + ": missing schema_version"
            );
        }

        return;
    }

    const auto& version =
        document.at("schema_version");

    if (
        !version.is_number_integer()
        || version != 1
    ) {

        throw std::runtime_error(
            context + ": unsupported schema_version"
        );
    }
}


std::string require_string(
    const Json& document,
    const std::string& key,
    const std::string& context
)
{
    if (
        !document.contains(key)
        || !document.at(key).is_string()
        || document.at(key).get<std::string>().empty()
    ) {

        throw std::runtime_error(
            context
            + ": missing or invalid "
            + key
        );
    }

    return document.at(key).get<std::string>();
}


fs::path resolve_path(
    const fs::path& root,
    const fs::path& value
)
{
    if (value.is_absolute()) {

        return value.lexically_normal();
    }

    return fs::absolute(root / value)
        .lexically_normal();
}


// Settings reserved for the run selector rather than
// ordinary configuration overrides.

void reject_reserved_fields(
    const Json& overrides,
    const std::string& context
)
{
    for (
        const auto* key
        : {"run", "mode", "modes", "name", "schema_version"}
    ) {

        if (overrides.contains(key)) {

            throw std::runtime_error(
                context
                + ": reserved override field: "
                + key
            );
        }
    }
}


// ============================================================
// Recursive configuration merging
// ============================================================

Json merge_internal(
    const Json& base,
    const Json& overrides,
    const std::vector<std::string>& path
)
{
    // Inline barcode collections are atomic.
    // Named barcode objects must not retain inherited IDs.

    const bool inline_sequences =
        path.size() == 3
        && path[0] == "barcodes"
        && path[2] == "sequences";

    if (
        inline_sequences
        || !base.is_object()
        || !overrides.is_object()
    ) {
        return overrides;
    }

    Json result = base;

    for (
        const auto& [key, value]
        : overrides.items()
    ) {

        if (key.starts_with("_comment")) {
            continue;
        }

        auto next_path = path;
        next_path.push_back(key);

        if (result.contains(key)) {

            result[key] = merge_internal(
                result.at(key),
                value,
                next_path
            );

        } else {

            result[key] = value;
        }
    }

    return result;
}


// ============================================================
// Mode selection
// ============================================================

struct SelectedMode {

    std::string name;

    Json overrides = Json::object();
};


std::vector<SelectedMode> parse_mode_selection(
    const Json& run
)
{
    const bool single = run.contains("mode");
    const bool multiple = run.contains("modes");

    if (single == multiple) {

        throw std::runtime_error(
            "Run must specify exactly one of mode or modes"
        );
    }

    std::vector<SelectedMode> selected;

    if (single) {

        selected.push_back({

            require_string(
                run,
                "mode",
                "Run configuration"
            ),

            Json::object()
        });

    } else {

        const auto& modes = run.at("modes");

        if (
            !modes.is_array()
            || modes.empty()
        ) {

            throw std::runtime_error(
                "modes must be a nonempty array"
            );
        }

        for (const auto& item : modes) {

            require_object(
                item,
                "Mode selection"
            );

            for (
                const auto& [key, value]
                : item.items()
            ) {

                if (
                    key != "name"
                    && key != "overrides"
                ) {

                    throw std::runtime_error(
                        "Unknown mode selection field: "
                        + key
                    );
                }
            }

            SelectedMode mode;

            mode.name = require_string(
                item,
                "name",
                "Mode selection"
            );

            if (item.contains("overrides")) {

                mode.overrides =
                    item.at("overrides");

                require_object(
                    mode.overrides,
                    "Mode-specific overrides"
                );

                reject_reserved_fields(
                    mode.overrides,
                    "Mode-specific overrides"
                );
            }

            selected.push_back(
                std::move(mode)
            );
        }
    }

    std::set<std::string> seen;

    for (const auto& mode : selected) {

        if (!valid_name(mode.name)) {

            throw std::runtime_error(
                "Invalid mode name: "
                + mode.name
            );
        }

        if (!seen.insert(mode.name).second) {

            throw std::runtime_error(
                "Repeated mode selection: "
                + mode.name
            );
        }
    }

    return selected;
}


}  // anonymous namespace


// ============================================================
// Strict JSON loading
// ============================================================

nlohmann::json load_json_file(
    const std::filesystem::path& path
)
{
    std::ifstream input(path);

    if (!input) {

        throw std::runtime_error(
            "Cannot open JSON configuration: "
            + path.string()
        );
    }

    // Keep a separate key registry for every open object.
    // This prevents nlohmann/json from silently replacing
    // an earlier value when duplicate keys are encountered.

    std::vector<std::set<std::string>> object_keys;

    Json::parser_callback_t callback =

        [&](int,
            Json::parse_event_t event,
            Json& parsed) {

            switch (event) {

                case Json::parse_event_t::object_start:

                    object_keys.emplace_back();
                    break;

                case Json::parse_event_t::key: {

                    const auto key =
                        parsed.get<std::string>();

                    if (
                        !object_keys.back()
                            .insert(key).second
                    ) {

                        throw std::runtime_error(
                            "Duplicate JSON key: " + key
                        );
                    }

                    break;
                }

                case Json::parse_event_t::object_end:

                    object_keys.pop_back();
                    break;

                default:
                    break;
            }

            return true;
        };

    try {

        auto document =
            Json::parse(input, callback);

        require_object(
            document,
            "Configuration"
        );

        return document;

    } catch (const std::exception& error) {

        throw std::runtime_error(
            path.string()
            + ": "
            + error.what()
        );
    }
}


// ============================================================
// Comment removal
// ============================================================

nlohmann::json strip_comments(
    const nlohmann::json& document
)
{
    if (document.is_object()) {

        Json result = Json::object();

        for (
            const auto& [key, value]
            : document.items()
        ) {

            if (key.starts_with("_comment")) {
                continue;
            }

            result[key] = strip_comments(value);
        }

        return result;
    }

    if (document.is_array()) {

        Json result = Json::array();

        for (const auto& value : document) {

            result.push_back(
                strip_comments(value)
            );
        }

        return result;
    }

    return document;
}


// ============================================================
// Public configuration merge
// ============================================================

nlohmann::json merge_configurations(
    const nlohmann::json& base,
    const nlohmann::json& overrides
)
{
    return merge_internal(
        strip_comments(base),
        strip_comments(overrides),
        {}
    );
}


// ============================================================
// Resolver initialization
// ============================================================

ConfigurationResolver::ConfigurationResolver(
    ConfigurationPaths paths
)
    : paths_(std::move(paths))
{
    if (paths_.installation_root.empty()) {

        throw std::runtime_error(
            "Installation root was not specified"
        );
    }

    paths_.installation_root =
        fs::absolute(paths_.installation_root)
            .lexically_normal();

    if (paths_.global_config.empty()) {

        paths_.global_config =
            paths_.installation_root / "unidex.json";

    } else {

        paths_.global_config =
            fs::absolute(paths_.global_config)
                .lexically_normal();
    }

    global_config_ = strip_comments(
        load_json_file(paths_.global_config)
    );

    require_schema_version(
        global_config_,
        "Global configuration",
        true
    );

    if (paths_.modes_directory.empty()) {

        std::string modes = "modes";

        if (
            global_config_.contains("paths")
            && global_config_.at("paths")
                .contains("modes")
        ) {

            modes = require_string(
                global_config_.at("paths"),
                "modes",
                "Global paths"
            );
        }

        paths_.modes_directory = resolve_path(
            paths_.installation_root,
            modes
        );

    } else {

        paths_.modes_directory =
            fs::absolute(paths_.modes_directory)
                .lexically_normal();
    }
}


const ConfigurationPaths&
ConfigurationResolver::paths() const noexcept
{
    return paths_;
}


const nlohmann::json&
ConfigurationResolver::global_config() const noexcept
{
    return global_config_;
}


// ============================================================
// Mode discovery
// ============================================================

std::vector<std::string>
ConfigurationResolver::list_modes() const
{
    if (!fs::is_directory(paths_.modes_directory)) {

        throw std::runtime_error(
            "Modes directory not found: "
            + paths_.modes_directory.string()
        );
    }

    std::vector<std::string> names;

    for (
        const auto& entry
        : fs::directory_iterator(
            paths_.modes_directory
          )
    ) {

        if (
            !entry.is_regular_file()
            || entry.path().extension() != ".json"
        ) {
            continue;
        }

        const auto name =
            entry.path().stem().string();

        if (valid_name(name)) {

            names.push_back(name);
        }
    }

    std::sort(
        names.begin(),
        names.end()
    );

    return names;
}


std::filesystem::path
ConfigurationResolver::mode_path(
    const std::string& name
) const
{
    if (!valid_name(name)) {

        throw std::runtime_error(
            "Invalid mode name: " + name
        );
    }

    const auto path =
        paths_.modes_directory
        / (name + ".json");

    if (!fs::is_regular_file(path)) {

        throw std::runtime_error(
            "Unknown mode: "
            + name
            + " (searched "
            + path.string()
            + ")"
        );
    }

    return path;
}


nlohmann::json ConfigurationResolver::load_mode(
    const std::string& name
) const
{
    const auto path = mode_path(name);

    auto document =
        strip_comments(load_json_file(path));

    require_schema_version(
        document,
        "Mode " + name,
        true
    );

    const auto declared_name =
        require_string(
            document,
            "name",
            "Mode " + name
        );

    if (declared_name != name) {

        throw std::runtime_error(
            "Mode name does not match filename: "
            + name
            + " != "
            + declared_name
        );
    }

    return document;
}


// ============================================================
// Run configuration merging
// ============================================================

MergedRun ConfigurationResolver::merge_run(
    const std::filesystem::path& run_file,
    const nlohmann::json& cli_overrides
) const
{
    const auto absolute_run_file =
        fs::absolute(run_file)
            .lexically_normal();

    const auto run = strip_comments(
        load_json_file(absolute_run_file)
    );

    require_schema_version(
        run,
        "Run configuration",
        false
    );

    require_object(
        cli_overrides,
        "CLI overrides"
    );

    reject_reserved_fields(
        cli_overrides,
        "CLI overrides"
    );

    MergedRun result;

    result.name = require_string(
        run,
        "run",
        "Run configuration"
    );

    if (!valid_name(result.name)) {

        throw std::runtime_error(
            "Invalid run name: "
            + result.name
        );
    }

    result.source_file =
        absolute_run_file;

    result.global_source =
        paths_.global_config;

    result.installation_root =
        paths_.installation_root;

    const auto selected =
        parse_mode_selection(run);

    Json shared_overrides = run;

    shared_overrides.erase("mode");
    shared_overrides.erase("modes");
    shared_overrides.erase("run");
    shared_overrides.erase("schema_version");

    reject_reserved_fields(
        shared_overrides,
        "Run overrides"
    );

    for (const auto& selection : selected) {

        const auto mode =
            load_mode(selection.name);

        auto merged = merge_configurations(
            global_config_,
            mode
        );

        merged = merge_configurations(
            merged,
            shared_overrides
        );

        merged = merge_configurations(
            merged,
            selection.overrides
        );

        merged = merge_configurations(
            merged,
            cli_overrides
        );

        merged["run"] = result.name;

        merged["name"] = selection.name;

        MergedMode resolved_mode;

        resolved_mode.name = selection.name;

        resolved_mode.source_file =
            mode_path(selection.name);

        resolved_mode.configuration =
            std::move(merged);

        result.modes.push_back(
            std::move(resolved_mode)
        );
    }

    return result;
}


// ============================================================
// Inspection output
// ============================================================

nlohmann::json MergedRun::summary() const
{
    Json mode_details = Json::array();

    for (const auto& mode : modes) {

        mode_details.push_back({

            {"name", mode.name},

            {"mode_source",
                mode.source_file.string()},

            {"configuration",
                mode.configuration}
        });
    }

    return {

        {"schema_version", 1},

        {"status", "merged_not_validated"},

        {"execution_ready", false},

        {"run", name},

        {"run_source", source_file.string()},

        {"global_source", global_source.string()},

        {"installation_root",
            installation_root.string()},

        {"mode_count", modes.size()},

        {"modes", mode_details}
    };
}

}  // namespace unidex
