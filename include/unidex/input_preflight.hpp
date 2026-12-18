#pragma once

#include "unidex/input_discovery.hpp"

#include <cstddef>
#include <cstdint>

namespace unidex {

struct InputPreflightOptions {

    std::uint64_t records_per_group = 1000;

    std::size_t workers = 4;

    // Zero means inspect all input groups.
    std::size_t max_groups = 0;
};


nlohmann::json preflight_input(
    const MergedRun& run,
    const InputManifest& manifest,
    const InputPreflightOptions& options = {}
);

}  // namespace unidex
