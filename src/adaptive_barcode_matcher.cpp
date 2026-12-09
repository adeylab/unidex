#include "unidex/profiling.hpp"
#include "unidex/adaptive_barcode_matcher.hpp"

#include <algorithm>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

constexpr std::size_t lookup_entry_bytes = 8;


std::vector<std::string> matching_sequences(
    const BarcodeSet& barcodes
)
{
    std::vector<std::string> result;

    result.reserve(barcodes.entries.size());

    for (const auto& entry : barcodes.entries) {

        result.push_back(
            entry.matching_sequence
        );
    }

    return result;
}


bool can_precompute(
    const std::vector<std::string>& sequences,
    const BarcodeMatcherOptions& options
)
{
    if (options.maximum_distance > 2) {
        return false;
    }

    if (
        sequences.size()
        > std::numeric_limits<std::uint16_t>::max()
    ) {
        return false;
    }

    for (const auto& sequence : sequences) {

        if (!pack_sequence(sequence)) {
            return false;
        }

        if (
            options.metric
                == BarcodeDistanceMetric::Edit
            && sequence.size()
                + options.maximum_distance > 32
        ) {
            return false;
        }
    }

    return true;
}


std::optional<std::size_t> estimate_dense_bytes(
    const std::vector<std::string>& sequences,
    const BarcodeMatcherOptions& options
)
{
    if (!can_precompute(sequences, options)) {

        return std::nullopt;
    }

    std::set<std::size_t> lengths;

    const auto radius =
        options.maximum_distance;

    for (const auto& sequence : sequences) {

        const auto length =
            sequence.size();

        if (
            options.metric
            == BarcodeDistanceMetric::Edit
        ) {

            const auto minimum =
                length > radius
                ? length - radius : 1;

            const auto maximum =
                length + radius;

            for (
                auto n = minimum;
                n <= maximum;
                ++n
            ) {

                lengths.insert(n);
            }

        } else {

            lengths.insert(length);
        }
    }

    std::size_t bytes = 0;

    constexpr auto max_size =
        std::numeric_limits<std::size_t>::max();

    for (const auto length : lengths) {

        if (
            2 * length
            >= std::numeric_limits<std::size_t>::digits
        ) {

            return std::nullopt;
        }

        const auto entries =
            std::size_t{1} << (2 * length);

        if (
            entries
            > (max_size - bytes)
                / lookup_entry_bytes
        ) {

            return std::nullopt;
        }

        bytes += entries * lookup_entry_bytes;
    }

    return bytes;
}


std::optional<std::size_t>
estimate_sparse_candidates(
    const std::vector<std::string>& sequences,
    const BarcodeMatcherOptions& options
)
{
    if (!can_precompute(sequences, options)) {

        return std::nullopt;
    }

    std::size_t total = 0;

    constexpr auto max_size =
        std::numeric_limits<std::size_t>::max();

    const auto radius =
        options.maximum_distance;

    for (const auto& sequence : sequences) {

        const auto length =
            sequence.size();

        // Include the exact reference.

        std::size_t count = 1;

        if (radius >= 1) {

            const auto first_step =
                options.metric
                    == BarcodeDistanceMetric::Edit
                ? 8 * length + 4
                : 3 * length;

            count += first_step;

            if (radius >= 2) {

                // Bound second-step expansion using the
                // maximum possible intermediate length.

                const auto second_step =
                    options.metric
                        == BarcodeDistanceMetric::Edit
                    ? 8 * (length + 1) + 4
                    : 3 * length;

                count += first_step * second_step;
            }
        }

        if (count > max_size - total) {

            return std::nullopt;
        }

        total += count;
    }

    return total;
}


MatcherSelection choose_strategy(
    const std::vector<std::string>& sequences,
    const AdaptiveMatcherOptions& options
)
{
    MatcherSelection result;

    const bool supported =
        can_precompute(
            sequences,
            options.matching
        );

    result.estimated_dense_bytes =
        estimate_dense_bytes(
            sequences,
            options.matching
        );

    result.sparse_candidate_upper_bound =
        estimate_sparse_candidates(
            sequences,
            options.matching
        );

    const bool dense_fits =
        result.estimated_dense_bytes
        && *result.estimated_dense_bytes
            <= options.maximum_dense_bytes;

    const bool sparse_fits =
        result.sparse_candidate_upper_bound
        && *result.sparse_candidate_upper_bound
            <= options.maximum_sparse_candidates;

    // Explicit backend selections are strict:
    // never silently substitute another strategy.

    if (
        options.strategy
        != MatcherStrategy::Automatic
    ) {

        result.strategy = options.strategy;

        result.reason = "explicit_backend";

        if (
            options.strategy == MatcherStrategy::Dense
            && !dense_fits
        ) {

            throw std::invalid_argument(
                "Requested dense matcher exceeds "
                "supported configuration or memory budget"
            );
        }

        if (
            options.strategy == MatcherStrategy::Sparse
            && !sparse_fits
        ) {

            throw std::invalid_argument(
                "Requested sparse matcher exceeds "
                "supported configuration or candidate budget"
            );
        }

        return result;
    }

    if (
        options.matching.metric
            == BarcodeDistanceMetric::Exact
        || options.matching.maximum_distance == 0
    ) {

        result.strategy = MatcherStrategy::Direct;

        result.reason = "exact_only";

    } else if (!supported) {

        result.strategy = MatcherStrategy::Direct;

        result.reason =
            "unsupported_precomputation_configuration";

    } else if (dense_fits) {

        result.strategy = MatcherStrategy::Dense;

        result.reason = "dense_within_memory_budget";

    } else if (sparse_fits) {

        result.strategy = MatcherStrategy::Sparse;

        result.reason = "sparse_within_candidate_budget";

    } else {

        result.strategy = MatcherStrategy::Direct;

        result.reason = "precomputation_budget_exceeded";
    }

    return result;
}

} // anonymous namespace


AdaptiveBarcodeMatcher::AdaptiveBarcodeMatcher(
    const BarcodeSet& barcodes,
    const AdaptiveMatcherOptions& options
)
    : AdaptiveBarcodeMatcher(
        matching_sequences(barcodes),
        options
    )
{
}


AdaptiveBarcodeMatcher::AdaptiveBarcodeMatcher(
    std::vector<std::string> sequences,
    const AdaptiveMatcherOptions& options
)
{
    selection_ =
        choose_strategy(sequences, options);

    if (
        selection_.strategy
        == MatcherStrategy::Direct
    ) {

        direct_ =
            std::make_unique<BarcodeMatcher>(
                std::move(sequences),
                options.matching
            );

    } else {

        PrecomputedMatcherOptions settings;

        settings.matching =
            options.matching;

        settings.maximum_dense_bytes =
            options.maximum_dense_bytes;

        settings.backend =
            selection_.strategy == MatcherStrategy::Dense
            ? BarcodeLookupBackend::Dense
            : BarcodeLookupBackend::Sparse;

        precomputed_ =
            std::make_unique<PrecomputedBarcodeMatcher>(
                std::move(sequences),
                settings
            );
    }
}


BarcodeMatch AdaptiveBarcodeMatcher::match(
    std::string_view observation
) const
{
    UNIDEX_PROFILE_SCOPE(BarcodeMatching);

    return direct_
        ? direct_->match(observation)
        : precomputed_->match(observation);
}


const std::string& AdaptiveBarcodeMatcher::sequence(
    std::uint32_t index
) const
{
    return direct_
        ? direct_->sequence(index)
        : precomputed_->sequence(index);
}


std::size_t AdaptiveBarcodeMatcher::size() const noexcept
{
    return direct_
        ? direct_->size()
        : precomputed_->size();
}


const MatcherSelection&
AdaptiveBarcodeMatcher::selection() const noexcept
{
    return selection_;
}


const BarcodeLookupStatistics*
AdaptiveBarcodeMatcher::statistics() const noexcept
{
    return precomputed_
        ? &precomputed_->statistics()
        : nullptr;
}


const char* matcher_strategy_name(
    MatcherStrategy strategy
) noexcept
{
    switch (strategy) {

        case MatcherStrategy::Automatic:
            return "automatic";

        case MatcherStrategy::Direct:
            return "direct";

        case MatcherStrategy::Sparse:
            return "sparse";

        case MatcherStrategy::Dense:
            return "dense";
    }

    return "unknown";
}

} // namespace unidex
