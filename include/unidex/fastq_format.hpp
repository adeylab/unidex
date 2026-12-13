#pragma once

#include "unidex/output_record.hpp"

#include <cstdint>
#include <optional>
#include <string>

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

} // namespace unidex
