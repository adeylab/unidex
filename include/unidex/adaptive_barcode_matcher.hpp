#pragma once

#include "unidex/barcode_matcher.hpp"
#include "unidex/precomputed_barcode_matcher.hpp"

#include <memory>
#include <string>
#include <vector>

namespace unidex {

enum class MatcherStrategy {

    Automatic,

    Direct,

    Sparse,

    Dense
};


struct AdaptiveMatcherOptions {

    BarcodeMatcherOptions matching;

    MatcherStrategy strategy =
        MatcherStrategy::Automatic;

    std::size_t maximum_dense_bytes =
        64ULL * 1024 * 1024;

    // Conservative upper bound on the number of
    // generated sparse neighborhood entries.
    // Not an exact memory allocation limit.

    std::size_t maximum_sparse_candidates =
        5000000;
};


struct MatcherSelection {

    MatcherStrategy strategy =
        MatcherStrategy::Direct;

    std::string reason;

    std::optional<std::size_t>
        estimated_dense_bytes;

    std::optional<std::size_t>
        sparse_candidate_upper_bound;
};


class AdaptiveBarcodeMatcher {

public:

    explicit AdaptiveBarcodeMatcher(
        const BarcodeSet& barcodes,
        const AdaptiveMatcherOptions& options = {}
    );

    explicit AdaptiveBarcodeMatcher(
        std::vector<std::string> sequences,
        const AdaptiveMatcherOptions& options = {}
    );

    BarcodeMatch match(
        std::string_view observation
    ) const;

    const std::string& sequence(
        std::uint32_t index
    ) const;

    std::size_t size() const noexcept;

    const MatcherSelection&
        selection() const noexcept;

    const BarcodeLookupStatistics*
        statistics() const noexcept;

private:

    MatcherSelection selection_;

    std::unique_ptr<BarcodeMatcher> direct_;

    std::unique_ptr<PrecomputedBarcodeMatcher>
        precomputed_;
};


const char* matcher_strategy_name(
    MatcherStrategy strategy
) noexcept;

} // namespace unidex
