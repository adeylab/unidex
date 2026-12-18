#pragma once

#include "unidex/barcode_matcher.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace unidex {

enum class BarcodeLookupBackend {

    Sparse,

    Dense
};


struct PrecomputedMatcherOptions {

    BarcodeMatcherOptions matching;

    BarcodeLookupBackend backend =
        BarcodeLookupBackend::Sparse;

    // Explicit safeguard for dense allocation.

    std::size_t maximum_dense_bytes =
        256ULL * 1024 * 1024;
};


struct BarcodeLookupStatistics {

    std::uint64_t entries = 0;

    std::uint64_t exact = 0;

    std::uint64_t corrected = 0;

    std::uint64_t ambiguous = 0;

    std::uint64_t allocated_dense_bytes = 0;

    std::uint64_t sparse_buckets = 0;
};


class PrecomputedBarcodeMatcher {

public:

    explicit PrecomputedBarcodeMatcher(
        const BarcodeSet& barcodes,
        const PrecomputedMatcherOptions& options = {}
    );

    explicit PrecomputedBarcodeMatcher(
        std::vector<std::string> sequences,
        const PrecomputedMatcherOptions& options = {}
    );

    ~PrecomputedBarcodeMatcher();

    PrecomputedBarcodeMatcher(
        const PrecomputedBarcodeMatcher&
    ) = delete;

    PrecomputedBarcodeMatcher& operator=(
        const PrecomputedBarcodeMatcher&
    ) = delete;

    BarcodeMatch match(
        std::string_view observation
    ) const;

    const std::string& sequence(
        std::uint32_t barcode_index
    ) const;

    std::size_t size() const noexcept;

    const BarcodeLookupStatistics&
        statistics() const noexcept;

private:

    friend class AdaptiveBarcodeMatcher;
    // Nonempty, valid ACGT observation already packed by this module.
    BarcodeMatch match_packed(PackedSequence packed) const;

    struct Impl;

    std::unique_ptr<Impl> impl_;
};

}  // namespace unidex
