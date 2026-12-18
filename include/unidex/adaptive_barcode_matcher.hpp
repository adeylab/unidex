#pragma once

#include "unidex/barcode_matcher.hpp"
#include "unidex/profiling.hpp"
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


    // Enumerate the same permitted lengths, in the original order. For a
    // precomputed matcher, pack the longest usable prefix once, then derive
    // each shorter packed key by removing trailing bases. Direct matchers,
    // empty/long lengths and non-ACGT observations retain ordinary semantics.
    template<class Emit>
    void match_lengths(std::string_view observation,
                       const std::vector<std::size_t>& lengths,
                       Emit&& emit) const
    {
        UNIDEX_PROFILE_SCOPE(BarcodeMatching); // one batch, not one scalar query
        if (direct_) {
            for (const auto n : lengths)
                if (n <= observation.size())
                    emit(n, direct_->match(observation.substr(0,n)));
            return;
        }
        std::size_t maximum = 0;
        if (lengths.size() > 1) {
            for (const auto n : lengths)
                if (n <= 32 && n <= observation.size() && n > maximum)
                    maximum = n;
        }
        const auto packed = maximum
            ? pack_sequence(observation.substr(0, maximum))
            : std::optional<PackedSequence>{};
        for (const auto n : lengths) {
            if (n > observation.size()) continue;
            if (packed && n > 0 && n <= maximum) {
                // n>0 guarantees the shift is at most 62, even at 32 nt.
                const PackedSequence key{
                    packed->bits >> (2 * (maximum - n)),
                    static_cast<std::uint8_t>(n)
                };
                emit(n, precomputed_->match_packed(key));
            } else {
                emit(n, precomputed_->match(observation.substr(0,n)));
            }
        }
    }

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
