#pragma once

#include "unidex/configuration.hpp"
#include "unidex/sequencing_bundle.hpp"

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace unidex {

struct DiscoveredFile {

    InputStreamSpec stream;

    std::uint64_t size_bytes = 0;

    nlohmann::json summary() const;
};


struct ExcludedFile {

    std::filesystem::path path;

    std::string reason;

    nlohmann::json summary() const;
};


struct InputGroup {

    std::string id;

    std::optional<unsigned int> lane;

    std::optional<unsigned int> chunk;

    std::vector<DiscoveredFile> files;

    // Run-specific PCR identity and vendor metrics.
    nlohmann::json ultima_metadata = nullptr;

    std::vector<InputStreamSpec> stream_specs() const;

    std::uint64_t total_bytes() const;

    nlohmann::json summary() const;
};


struct InputManifest {

    std::string run;

    std::string platform;

    std::string format;

    std::filesystem::path input_directory;

    std::filesystem::path output_directory;

    std::vector<std::string> required_streams;

    std::vector<InputGroup> groups;

    std::vector<ExcludedFile> excluded_files;

    nlohmann::json discovery_settings;

    nlohmann::json ultima_discovery = nullptr;

    std::uint64_t total_bytes() const;

    std::size_t file_count() const;

    nlohmann::json summary() const;
};


// Discover input files without resolving barcode whitelists
// or opening sequencing records.

InputManifest discover_input(
    const MergedRun& run
);

}  // namespace unidex
