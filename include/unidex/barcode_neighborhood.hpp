#pragma once

#include "unidex/barcode_distance.hpp"
#include "unidex/nucleotide_encoding.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace unidex {

struct BarcodeNeighbor {

    PackedSequence sequence;

    std::uint8_t distance;
};


// Generate each distinct observation once, at its
// minimum distance from the supplied reference.
//
// The initial implementation supports radius 0-2.

std::vector<BarcodeNeighbor> barcode_neighborhood(
    PackedSequence reference,
    BarcodeDistanceMetric metric,
    std::size_t radius
);

}  // namespace unidex
