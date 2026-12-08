#pragma once

#include "unidex/configuration.hpp"
#include "unidex/index_registry.hpp"

#include <map>
#include <optional>
#include <string>
#include <vector>

namespace unidex {


// One materialized barcode role.
//
// Sequence-derived roles have an actual whitelist.
// Metadata-derived roles may not require a whitelist.

struct ResolvedBarcode {

    std::string role;

    std::string source_type;

    nlohmann::json configuration;

    std::optional<BarcodeSet> whitelist;

    nlohmann::json summary(
        bool include_sequences = false
    ) const;
};


// One materialized assay mode.

struct ResolvedMode {

    std::string name;

    std::filesystem::path source_file;

    nlohmann::json configuration;

    std::map<std::string, ResolvedBarcode> barcodes;

    nlohmann::json summary(
        bool include_sequences = false
    ) const;
};


// Materialized configuration for an entire run.
//
// Full semantic validation is still required before
// execution.

struct ResolvedRun {

    std::string name;

    std::filesystem::path source_file;

    std::filesystem::path global_source;

    std::filesystem::path installation_root;

    std::vector<ResolvedMode> modes;

    nlohmann::json summary(
        bool include_sequences = false
    ) const;
};


// Convert a JSON barcode definition into index
// registry loading options.

IndexLoadOptions parse_index_options(
    const nlohmann::json& barcode,

    const nlohmann::json& registry_settings =
        nlohmann::json::object()
);


// Apply role-specific configuration defaults.

nlohmann::json materialize_defaults(
    const nlohmann::json& configuration
);


// Resolve all barcode dependencies for a merged run.

ResolvedRun resolve_configuration(
    const MergedRun& merged,

    const std::filesystem::path& index_directory_override = {}
);

}  // namespace unidex
