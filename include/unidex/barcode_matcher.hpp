#pragma once

#include "unidex/barcode_distance.hpp"
#include "unidex/index_registry.hpp"
#include "unidex/nucleotide_encoding.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace unidex {

enum class BarcodeMatchStatus {

    Exact,

    Corrected,

    Ambiguous,

    Unmatched,

    InvalidObservation
};


struct BarcodeMatch {

    BarcodeMatchStatus status =
        BarcodeMatchStatus::Unmatched;

    std::optional<std::uint32_t> barcode_index;

    std::optional<std::size_t> distance;

    std::uint32_t candidate_count = 0;

    std::size_t observed_length = 0;

    std::optional<std::size_t> matched_length;

    bool assigned() const noexcept
    {
        return status == BarcodeMatchStatus::Exact
            || status == BarcodeMatchStatus::Corrected;
    }

    bool operator==(
        const BarcodeMatch&
    ) const = default;
};


struct BarcodeMatcherOptions {

    BarcodeDistanceMetric metric =
        BarcodeDistanceMetric::Edit;

    std::size_t maximum_distance = 1;
};


class BarcodeMatcher {

public:

    explicit BarcodeMatcher(
        const BarcodeSet& barcodes,
        const BarcodeMatcherOptions& options = {}
    );

    // Also useful for standalone algorithm testing.
    // Entry ordering is preserved.

    explicit BarcodeMatcher(
        std::vector<std::string> sequences,
        const BarcodeMatcherOptions& options = {}
    );

    BarcodeMatch match(
        std::string_view observation
    ) const;

    std::size_t size() const noexcept;

    const std::string& sequence(
        std::uint32_t barcode_index
    ) const;

private:

    BarcodeMatcherOptions options_;

    std::vector<std::string> sequences_;

    std::vector<
        std::optional<PackedSequence>
    > packed_sequences_;

    std::unordered_map<
        PackedSequence,
        std::uint32_t,
        PackedSequenceHash
    > packed_exact_;

    std::unordered_map<
        std::string,
        std::uint32_t
    > string_exact_;
};


const char* barcode_match_status_name(
    BarcodeMatchStatus status
) noexcept;

}  // namespace unidex
