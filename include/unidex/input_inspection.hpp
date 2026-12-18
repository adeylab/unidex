#pragma once

#include "unidex/alignment_reader.hpp"
#include "unidex/sequencing_bundle.hpp"

#include <nlohmann/json.hpp>

namespace unidex {

nlohmann::json inspect_alignment(
    const std::filesystem::path& input,

    std::uint64_t record_limit,

    const AlignmentReaderOptions& options = {}
);

nlohmann::json inspect_fastq_streams(
    const std::vector<InputStreamSpec>& streams,
    std::uint64_t record_limit
);

}  // namespace unidex
