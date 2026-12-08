#pragma once

#include <filesystem>
#include <string>

#include <nlohmann/json.hpp>

namespace unidex {

struct RunPaths {

    std::filesystem::path input_directory;

    std::filesystem::path output_directory;

    nlohmann::json summary() const;
};


RunPaths resolve_run_paths(
    const nlohmann::json& configuration,

    const std::string& run_name,

    const std::filesystem::path& installation_root
);

}  // namespace unidex
