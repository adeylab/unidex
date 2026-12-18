#pragma once

#include <filesystem>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

namespace unidex {


// Paths used to locate configuration files.

struct ConfigurationPaths {

    std::filesystem::path installation_root;

    std::filesystem::path global_config;

    std::filesystem::path modes_directory;
};


// One independently merged mode configuration.

struct MergedMode {

    std::string name;

    std::filesystem::path source_file;

    nlohmann::json configuration;
};


// PCR-assigned Ultima input is the default. Explicit opt-out retains the
// Ultima molecular mode but bypasses vendor PCR discovery and validation.
inline bool ultima_pcr_enabled(const nlohmann::json& input)
{
    return input.value("platform", std::string()) == "ultima"
        && input.value("ultima", nlohmann::json::object())
            .value("use_pcr_barcodes", true);
}

// Configuration for an entire sequencing run.

struct MergedRun {

    std::string name;

    std::filesystem::path source_file;

    std::filesystem::path global_source;

    std::filesystem::path installation_root;

    std::vector<MergedMode> modes;

    nlohmann::json summary() const;
};


// Strict configuration loading.

nlohmann::json load_json_file(
    const std::filesystem::path& path
);


// Remove explanatory comments recursively.

nlohmann::json strip_comments(
    const nlohmann::json& document
);


// Merge two configuration layers.

nlohmann::json merge_configurations(
    const nlohmann::json& base,
    const nlohmann::json& overrides
);


// Main configuration discovery and merging interface.

class ConfigurationResolver {

public:

    explicit ConfigurationResolver(
        ConfigurationPaths paths
    );

    std::vector<std::string> list_modes() const;

    nlohmann::json load_mode(
        const std::string& name,
        const std::filesystem::path& explicit_file = {}
    ) const;

    std::filesystem::path mode_path(
        const std::string& name,
        const std::filesystem::path& explicit_file = {}
    ) const;

    const std::vector<std::filesystem::path>& mode_directories() const noexcept {
        return mode_directories_;
    }

    MergedRun merge_run(
        const std::filesystem::path& run_file,

        const nlohmann::json& cli_overrides =
            nlohmann::json::object()
    ) const;

    const ConfigurationPaths& paths() const noexcept;

    const nlohmann::json& global_config() const noexcept;

private:

    ConfigurationPaths paths_;

    nlohmann::json global_config_;

    std::vector<std::filesystem::path> mode_directories_;
    std::filesystem::path official_modes_directory_;
};

}  // namespace unidex
