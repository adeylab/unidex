#pragma once

#include "unidex/output_record.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace unidex {

// Validate and append one complete FASTQ record.
//
// Existing FASTQ naming, sequence and quality
// semantics are preserved.

void append_fastq_record(
    std::string& destination,
    const OutputRecord& record,
    std::optional<std::uint8_t>
        missing_quality_fill = std::nullopt
);

// Direct serialization without constructing an OutputRecord.
void append_fastq_payload(
    std::string& destination,
    std::string_view name,
    std::string_view sequence,
    const std::optional<std::vector<std::uint8_t>>& qualities,
    std::optional<std::uint8_t> missing_quality_fill
);

} // namespace unidex
