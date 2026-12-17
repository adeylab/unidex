#pragma once

#include <optional>

#include "unidex/bit_edit_distance.hpp"

#include "unidex/barcode_distance.hpp"

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace unidex {

struct AdapterMatcherOptions {

    BarcodeDistanceMetric metric =
        BarcodeDistanceMetric::Edit;

    std::size_t maximum_distance = 2;

    // Minimum number of reference adapter bases
    // represented in an alignment.

    std::size_t minimum_overlap = 8;

    // Permit alignment of a prefix of the adapter
    // when the observed read ends before the full
    // adapter can be recovered.

    bool allow_terminal_partial = false;
};


struct AdapterMatch {

    std::size_t adapter_index = 0;

    // Zero-based, half-open observed coordinates.

    std::size_t begin = 0;

    std::size_t end = 0;

    std::size_t distance = 0;

    // Number of reference adapter bases included
    // in the alignment, not observed span length.

    std::size_t reference_overlap = 0;

    bool partial = false;


    std::size_t observed_length() const noexcept
    {
        return end - begin;
    }


    bool operator==(
        const AdapterMatch&
    ) const = default;
};


class AdapterMatcher {

public:

    
    // Retained scalar implementation for validation
    // and unsupported optimized matching cases.

    std::vector<AdapterMatch> match_at_scalar(
        std::string_view read,
        std::size_t begin
    ) const;

explicit AdapterMatcher(
        std::vector<std::string> sequences,
        const AdapterMatcherOptions& options = {}
    );

    // Return all permitted alignments beginning
    // at the specified observed read coordinate.

    std::vector<AdapterMatch> match_at(
        std::string_view read,
        std::size_t begin
    ) const;

    // Caller-owned scratch; same ordered results as match_at.
    void match_at_into(std::string_view read, std::size_t begin,
                       std::vector<AdapterMatch>& matches) const;

    // Enumerate candidates over a half-open range
    // of permitted adapter starting positions.

    std::vector<AdapterMatch> search(
        std::string_view read,
        std::size_t begin,
        std::size_t end_exclusive
    ) const;

    const std::string& sequence(
        std::size_t adapter_index
    ) const;

    std::size_t size() const noexcept;

    const AdapterMatcherOptions&
    options() const noexcept;

    const std::optional<BitEditPattern>& reverse_bit_pattern(std::size_t i) const {
        return reverse_bit_patterns_.at(i);
    }

private:

    
    // Immutable precomputed reference masks.
    std::vector<std::optional<BitEditPattern>>
        bit_patterns_;

    // Precompiled reversed reference for lossless semiglobal start screening.
    std::vector<std::optional<BitEditPattern>> reverse_bit_patterns_;

std::vector<std::string> sequences_;

    AdapterMatcherOptions options_;
};

} // namespace unidex
