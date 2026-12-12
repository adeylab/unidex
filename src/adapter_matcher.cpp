#include "unidex/profiling.hpp"
#include "unidex/adapter_matcher.hpp"

#include <algorithm>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace unidex {

AdapterMatcher::AdapterMatcher(
    std::vector<std::string> sequences,
    const AdapterMatcherOptions& options
)
    : sequences_(std::move(sequences)),
      options_(options)
{
    if (sequences_.empty()) {

        throw std::invalid_argument(
            "Adapter matcher requires reference sequences"
        );
    }

    if (options_.minimum_overlap == 0) {

        throw std::invalid_argument(
            "Adapter minimum overlap must be positive"
        );
    }

    if (
        options_.metric == BarcodeDistanceMetric::Exact
        && options_.maximum_distance != 0
    ) {

        throw std::invalid_argument(
            "Exact adapter matching requires distance zero"
        );
    }

    std::set<std::string> seen;

    for (const auto& sequence : sequences_) {

        if (
            sequence.empty()
            || sequence.find_first_not_of("ACGT")
                != std::string::npos
        ) {

            throw std::invalid_argument(
                "Invalid adapter sequence: " + sequence
            );
        }

        if (
            options_.minimum_overlap
            > sequence.size()
        ) {

            throw std::invalid_argument(
                "Minimum overlap exceeds adapter length"
            );
        }

        if (
            options_.maximum_distance
            >= options_.minimum_overlap
        ) {

            throw std::invalid_argument(
                "Adapter maximum distance must be "
                "smaller than minimum overlap"
            );
        }

        if (!seen.insert(sequence).second) {

            throw std::invalid_argument(
                "Duplicate adapter sequence"
            );
        }
    }

    // Precompute immutable masks after validating
    // and materializing the adapter references.

    bit_patterns_.reserve(size());

    partial_bit_patterns_.resize(size());

    for (std::size_t i = 0; i < size(); ++i) {

        const auto& reference = sequence(i);

        if (
            this->options().metric == BarcodeDistanceMetric::Edit
            && reference.size() <= 64
        ) {

            bit_patterns_.emplace_back(
                std::in_place,
                reference
            );

            if (options_.allow_terminal_partial) {

                auto& prefixes =
                    partial_bit_patterns_[i];

                prefixes.reserve(
                    reference.size()
                    - options_.minimum_overlap
                );

                const std::string_view view = reference;

                for (
                    std::size_t overlap =
                        options_.minimum_overlap;

                    overlap < reference.size();

                    ++overlap
                ) {
                    prefixes.emplace_back(
                        view.substr(0, overlap)
                    );
                }
            }

        } else {

            bit_patterns_.emplace_back(std::nullopt);
        }
    }
}


std::vector<AdapterMatch> AdapterMatcher::match_at_scalar(
    std::string_view read,
    std::size_t begin
) const
{
    

    if (begin > read.size()) {

        throw std::out_of_range(
            "Adapter starting position exceeds read length"
        );
    }

    std::vector<AdapterMatch> matches;

    const auto available =
        read.size() - begin;

    if (available == 0) {

        return matches;
    }

    const auto radius =
        options_.maximum_distance;

    const bool edit =
        options_.metric == BarcodeDistanceMetric::Edit;

    for (
        std::size_t index = 0;
        index < sequences_.size();
        ++index
    ) {

        const std::string_view reference =
            sequences_[index];

        const auto length =
            reference.size();

        // Full reference adapter alignments.

        const auto minimum_observed =
            edit
            ? length - radius
            : length;

        const auto maximum_observed =
            edit
            ? length + radius
            : length;

        const auto maximum_available =
            std::min(
                maximum_observed,
                available
            );

        for (
            std::size_t observed_length =
                minimum_observed;

            observed_length <= maximum_available;

            ++observed_length
        ) {

            const auto observation =
                read.substr(
                    begin,
                    observed_length
                );

            const auto distance =
                barcode_distance(
                    observation,
                    reference,
                    options_.metric,
                    radius
                );

            if (!distance) {
                continue;
            }

            matches.push_back({

                index,

                begin,

                begin + observed_length,

                *distance,

                length,

                false
            });
        }

        // Terminal partial reference alignments.
        //
        // Only consider these when the read itself
        // ends at the candidate alignment endpoint.
        // Missing terminal reference bases are not
        // counted as sequencing deletions.

        if (
            !options_.allow_terminal_partial
            || available >= maximum_observed
        ) {

            continue;
        }

        for (
            std::size_t overlap =
                options_.minimum_overlap;

            overlap < length;

            ++overlap
        ) {

            const auto difference =
                available > overlap
                ? available - overlap
                : overlap - available;

            if (
                (!edit && difference != 0)
                || (edit && difference > radius)
            ) {

                continue;
            }

            const auto observation =
                read.substr(begin);

            const auto prefix =
                reference.substr(0, overlap);

            const auto distance =
                barcode_distance(
                    observation,
                    prefix,
                    options_.metric,
                    radius
                );

            if (!distance) {
                continue;
            }

            matches.push_back({

                index,

                begin,

                read.size(),

                *distance,

                overlap,

                true
            });
        }
    }

    // Deterministic ordering for inspection and tests.
    // This ordering does not constitute biological
    // candidate selection.

    std::sort(
        matches.begin(),
        matches.end(),
        [](const AdapterMatch& a, const AdapterMatch& b) {

            return std::tuple{
                a.begin,
                a.end,
                a.adapter_index,
                a.distance,
                a.partial,
                a.reference_overlap
            }
            < std::tuple{
                b.begin,
                b.end,
                b.adapter_index,
                b.distance,
                b.partial,
                b.reference_overlap
            };
        }
    );

    return matches;
}


std::vector<AdapterMatch> AdapterMatcher::search(
    std::string_view read,
    std::size_t begin,
    std::size_t end_exclusive
) const
{
    if (
        begin > end_exclusive
        || end_exclusive > read.size()
    ) {

        throw std::out_of_range(
            "Invalid adapter search interval"
        );
    }

    std::vector<AdapterMatch> result;

    for (
        auto position = begin;
        position < end_exclusive;
        ++position
    ) {

        auto candidates =
            match_at(read, position);

        result.insert(
            result.end(),
            candidates.begin(),
            candidates.end()
        );
    }

    return result;
}


const std::string& AdapterMatcher::sequence(
    std::size_t adapter_index
) const
{
    return sequences_.at(adapter_index);
}


std::size_t AdapterMatcher::size() const noexcept
{
    return sequences_.size();
}


const AdapterMatcherOptions&
AdapterMatcher::options() const noexcept
{
    return options_;
}

} // namespace unidex
