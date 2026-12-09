#include "unidex/barcode_matcher.hpp"

#include <limits>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

std::vector<std::string> matching_sequences(
    const BarcodeSet& barcodes
)
{
    std::vector<std::string> sequences;

    sequences.reserve(
        barcodes.entries.size()
    );

    for (const auto& entry : barcodes.entries) {

        sequences.push_back(
            entry.matching_sequence
        );
    }

    return sequences;
}

}  // anonymous namespace


BarcodeMatcher::BarcodeMatcher(
    const BarcodeSet& barcodes,
    const BarcodeMatcherOptions& options
)
    : BarcodeMatcher(
        matching_sequences(barcodes),
        options
    )
{
}


BarcodeMatcher::BarcodeMatcher(
    std::vector<std::string> sequences,
    const BarcodeMatcherOptions& options
)
    : options_(options),
      sequences_(std::move(sequences))
{
    if (sequences_.empty()) {

        throw std::invalid_argument(
            "Barcode matcher requires a nonempty whitelist"
        );
    }

    if (
        sequences_.size()
        > std::numeric_limits<std::uint32_t>::max()
    ) {

        throw std::invalid_argument(
            "Barcode whitelist exceeds supported ID range"
        );
    }

    if (
        options_.metric == BarcodeDistanceMetric::Exact
        && options_.maximum_distance != 0
    ) {

        throw std::invalid_argument(
            "Exact matching requires distance zero"
        );
    }

    packed_sequences_.reserve(
        sequences_.size()
    );

    packed_exact_.reserve(
        sequences_.size()
    );

    for (
        std::size_t i = 0;
        i < sequences_.size();
        ++i
    ) {

        const auto& sequence = sequences_[i];

        if (!valid_barcode_observation(sequence)) {

            throw std::invalid_argument(
                "Invalid reference barcode: " + sequence
            );
        }

        const auto index =
            static_cast<std::uint32_t>(i);

        const auto packed =
            pack_sequence(sequence);

        packed_sequences_.push_back(packed);

        bool inserted = false;

        if (packed) {

            inserted = packed_exact_.emplace(
                *packed,
                index
            ).second;

        } else {

            inserted = string_exact_.emplace(
                sequence,
                index
            ).second;
        }

        if (!inserted) {

            throw std::invalid_argument(
                "Duplicate reference barcode: "
                + sequence
            );
        }
    }
}


BarcodeMatch BarcodeMatcher::match(
    std::string_view observation
) const
{
    BarcodeMatch result;

    result.observed_length =
        observation.size();

    if (!valid_barcode_observation(observation)) {

        result.status =
            BarcodeMatchStatus::InvalidObservation;

        return result;
    }

    const auto packed =
        pack_sequence(observation);

    std::optional<std::uint32_t> exact;

    if (packed) {

        const auto it =
            packed_exact_.find(*packed);

        if (it != packed_exact_.end()) {

            exact = it->second;
        }

    } else {

        const auto it =
            string_exact_.find(
                std::string(observation)
            );

        if (it != string_exact_.end()) {

            exact = it->second;
        }
    }

    if (exact) {

        result.status =
            BarcodeMatchStatus::Exact;

        result.barcode_index = *exact;

        result.distance = 0;

        result.candidate_count = 1;

        result.matched_length =
            sequences_[*exact].size();

        return result;
    }

    if (
        options_.metric == BarcodeDistanceMetric::Exact
        || options_.maximum_distance == 0
    ) {

        return result;
    }

    std::size_t best =
        options_.maximum_distance;

    std::optional<std::uint32_t>
        best_index;

    std::uint32_t candidate_count = 0;

    for (
        std::size_t i = 0;
        i < sequences_.size();
        ++i
    ) {

        std::optional<std::size_t> distance;

        if (
            options_.metric
                == BarcodeDistanceMetric::Hamming
            && packed
            && packed_sequences_[i]
        ) {

            const auto d =
                packed_hamming_distance(
                    *packed,
                    *packed_sequences_[i]
                );

            if (d && *d <= best) {

                distance = *d;
            }

        } else {

            distance = barcode_distance(
                observation,
                sequences_[i],
                options_.metric,
                best
            );
        }

        if (!distance || *distance > best) {

            continue;
        }

        if (
            candidate_count == 0
            || *distance < best
        ) {

            best = *distance;

            best_index =
                static_cast<std::uint32_t>(i);

            candidate_count = 1;

        } else {

            ++candidate_count;
        }
    }

    if (candidate_count == 0) {

        return result;
    }

    result.distance = best;

    result.candidate_count =
        candidate_count;

    if (candidate_count > 1) {

        result.status =
            BarcodeMatchStatus::Ambiguous;

        return result;
    }

    result.status =
        best == 0
        ? BarcodeMatchStatus::Exact
        : BarcodeMatchStatus::Corrected;

    result.barcode_index =
        best_index;

    result.matched_length =
        sequences_[*best_index].size();

    return result;
}


std::size_t BarcodeMatcher::size() const noexcept
{
    return sequences_.size();
}


const std::string& BarcodeMatcher::sequence(
    std::uint32_t barcode_index
) const
{
    return sequences_.at(barcode_index);
}


const char* barcode_match_status_name(
    BarcodeMatchStatus status
) noexcept
{
    switch (status) {

        case BarcodeMatchStatus::Exact:
            return "exact";

        case BarcodeMatchStatus::Corrected:
            return "corrected";

        case BarcodeMatchStatus::Ambiguous:
            return "ambiguous";

        case BarcodeMatchStatus::Unmatched:
            return "unmatched";

        case BarcodeMatchStatus::InvalidObservation:
            return "invalid_observation";
    }

    return "unknown";
}

}  // namespace unidex
