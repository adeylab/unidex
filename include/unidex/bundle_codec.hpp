#pragma once

#include "unidex/unified_output_writer.hpp"

#include <cstddef>
#include <cstdint>
#include <istream>
#include <string>
#include <string_view>

namespace unidex {

// Internal versioned molecular spool format.
// Not intended as a public sequencing file format.

inline constexpr std::size_t
    bundle_frame_header_bytes = 12;

inline constexpr std::size_t
    maximum_bundle_payload_bytes =
        64ULL * 1024ULL * 1024ULL;

// Return a complete independently decodable frame.

std::string encode_bundle(
    const OutputBundle& bundle
);

// Decode exactly one complete frame.
// Reject truncated, corrupt or trailing data.

OutputBundle decode_bundle(
    std::string_view frame
);

// Read the next complete frame from an input stream.
// Return false only at a clean frame-boundary EOF.

bool read_spooled_bundle(
    std::istream& input,
    OutputBundle& bundle
);

} // namespace unidex
