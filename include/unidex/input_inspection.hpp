#pragma once

#include "unidex/alignment_reader.hpp"

#include <nlohmann/json.hpp>

namespace unidex {

nlohmann::json inspect_alignment(
    const std::filesystem::path& input,

    std::uint64_t record_limit,

    const AlignmentReaderOptions& options = {}
);

}  // namespace unidex
