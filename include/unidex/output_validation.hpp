#pragma once

#include "unidex/partition_router.hpp"

#include <cstdint>
#include <filesystem>
#include <vector>

namespace unidex {

struct PhysicalOutputValidation {

    std::uint64_t bundles = 0;

    std::uint64_t records = 0;

    std::uint64_t bases = 0;

    std::uint64_t bytes = 0;
};

PhysicalOutputValidation validate_physical_output(
    const std::vector<std::filesystem::path>& paths,
    OutputFormat format,
    OutputLayout layout,
    std::uint64_t expected_bundles
);

} // namespace unidex
