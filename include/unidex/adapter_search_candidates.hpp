#pragma once

#include "unidex/adapter_matcher.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <vector>

namespace unidex {


// Construct a conservative mask of possible
// adapter alignment starting positions.
//
// A zero guarantees that no valid adapter
// alignment can begin at that position.
//
// A one requires evaluation by the actual
// adapter matcher.
//
// This filter does not assign adapters or
// determine their alignment boundaries.

inline std::vector<std::uint8_t>
adapter_search_candidates(
    std::string_view observed,
    const AdapterMatcher& matcher
)
{
    const auto n = observed.size();

    std::vector<std::uint8_t> candidates(n, 0);

    if (n == 0) {
        return candidates;
    }

    const auto& options = matcher.options();

    const auto radius = options.maximum_distance;

    const auto metric = options.metric;

    if (
        metric != BarcodeDistanceMetric::Edit
        && metric != BarcodeDistanceMetric::Hamming
        && metric != BarcodeDistanceMetric::Exact
    ) {

        std::fill(
            candidates.begin(),
            candidates.end(),
            1
        );

        return candidates;
    }

    for (
        std::size_t adapter = 0;
        adapter < matcher.size();
        ++adapter
    ) {

        const std::string_view reference =
            matcher.sequence(adapter);

        const auto length = reference.size();

        // Conservative fallback for unsupported
        // reference lengths or correction radii.

        if (
            length == 0
            || radius >= length
        ) {

            std::fill(
                candidates.begin(),
                candidates.end(),
                1
            );

            return candidates;
        }

        // A reverse semiglobal DP computes the minimum full-reference
        // edit distance over all substrings starting at each read position.
        // This is a strictly lossless screen; actual alignment enumeration,
        // ordering and partial-overlap semantics remain in match_at().
        if (metric == BarcodeDistanceMetric::Edit && matcher.reverse_bit_pattern(adapter)) {
            BitEditState state(*matcher.reverse_bit_pattern(adapter));
            for (auto pos = n; pos != 0; ) {
                --pos;
                if (state.advance_semiglobal(observed[pos]) <= radius)
                    candidates[pos] = 1;
            }
            if (options.allow_terminal_partial) {
                const auto tail = length >= n ? n : length + std::min(radius, n-length);
                std::fill(candidates.begin() + (n-tail), candidates.end(), 1);
            }
            continue;
        }

        const auto seed_count = radius + 1;

        const auto base_length =
            length / seed_count;

        const auto extra =
            length % seed_count;

        // Partition the complete reference into
        // nonoverlapping seeds of similar lengths.

        std::size_t offset = 0;

        for (
            std::size_t seed = 0;
            seed < seed_count;
            ++seed
        ) {

            const auto seed_length =
                base_length
                + (seed < extra ? 1 : 0);

            const auto sequence =
                reference.substr(
                    offset,
                    seed_length
                );

            auto hit =
                observed.find(sequence);

            while (hit != std::string_view::npos) {

                // For a full-reference alignment,
                // the seed's observed offset can
                // differ by at most the edit radius.

                // Hamming and exact matching do
                // not permit offset displacement.

                const auto displacement =
                    metric == BarcodeDistanceMetric::Edit
                    ? radius
                    : 0;

                if (
                    hit >= offset
                    || offset - hit <= displacement
                ) {

                    std::size_t low = 0;
                    std::size_t high = 0;

                    if (hit >= offset) {

                        const auto nominal =
                            hit - offset;

                        low =
                            nominal > displacement
                            ? nominal - displacement
                            : 0;

                        high =
                            nominal
                            + std::min(
                                displacement,
                                n - 1 - nominal
                            );

                    } else {

                        high =
                            displacement
                            - (offset - hit);

                        high =
                            std::min(high, n - 1);
                    }

                    for (
                        auto start = low;
                        start <= high;
                        ++start
                    ) {

                        candidates[start] = 1;
                    }
                }

                // Include overlapping seed hits.

                hit = observed.find(
                    sequence,
                    hit + 1
                );
            }

            offset += seed_length;
        }

        // Partial terminal alignments may not
        // contain any complete full-reference seed.
        //
        // Preserve all positions near the end where
        // such an alignment could be possible.

        if (options.allow_terminal_partial) {

            const auto tail =
                length >= n
                ? n
                : length + std::min(
                    radius,
                    n - length
                );

            std::fill(

                candidates.begin() + (n - tail),

                candidates.end(),

                1
            );
        }
    }

    return candidates;
}

} // namespace unidex
