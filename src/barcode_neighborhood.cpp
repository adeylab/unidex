#include "unidex/barcode_neighborhood.hpp"

#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace unidex {

namespace {

using SequenceSet = std::unordered_set<
    PackedSequence,
    PackedSequenceHash
>;


std::uint64_t low_mask(unsigned int bits)
{
    if (bits == 0) {
        return 0;
    }

    if (bits == 64) {
        return ~std::uint64_t{0};
    }

    return (std::uint64_t{1} << bits) - 1;
}


void generate_one_step(
    PackedSequence sequence,
    BarcodeDistanceMetric metric,
    SequenceSet& output
)
{
    const unsigned int length =
        sequence.length;

    // Substitutions.

    for (unsigned int pos = 0; pos < length; ++pos) {

        const unsigned int shift = 2 * pos;

        const auto original =
            (sequence.bits >> shift) & 3ULL;

        const auto cleared =
            sequence.bits & ~(3ULL << shift);

        for (std::uint64_t base = 0; base < 4; ++base) {

            if (base == original) {
                continue;
            }

            output.insert({
                cleared | (base << shift),
                sequence.length
            });
        }
    }

    if (metric != BarcodeDistanceMetric::Edit) {
        return;
    }

    // Deletions.
    //
    // Position is counted from the least significant
    // nucleotide, corresponding to the right end.

    for (unsigned int pos = 0; pos < length; ++pos) {

        const unsigned int shift = 2 * pos;

        const auto lower =
            sequence.bits & low_mask(shift);

        const auto upper =
            shift == 62
            ? std::uint64_t{0}
            : sequence.bits >> (shift + 2);

        output.insert({
            (upper << shift) | lower,
            static_cast<std::uint8_t>(length - 1)
        });
    }

    // Insertions.

    if (length < 32) {

        for (unsigned int pos = 0; pos <= length; ++pos) {

            const unsigned int shift = 2 * pos;

            const auto lower =
                sequence.bits & low_mask(shift);

            const auto upper =
                sequence.bits >> shift;

            const auto shifted_upper =
                shift == 62
                ? std::uint64_t{0}
                : upper << (shift + 2);

            for (
                std::uint64_t base = 0;
                base < 4;
                ++base
            ) {

                output.insert({
                    shifted_upper
                        | (base << shift)
                        | lower,

                    static_cast<std::uint8_t>(length + 1)
                });
            }
        }
    }
}

}  // anonymous namespace


std::vector<BarcodeNeighbor> barcode_neighborhood(
    PackedSequence reference,
    BarcodeDistanceMetric metric,
    std::size_t radius
)
{
    // Validate the packed representation.

    (void) unpack_sequence(reference);

    if (radius > 2) {

        throw std::invalid_argument(
            "Precomputed neighborhoods support radius 0-2"
        );
    }

    if (
        metric == BarcodeDistanceMetric::Exact
        && radius != 0
    ) {

        throw std::invalid_argument(
            "Exact neighborhoods require radius zero"
        );
    }

    if (
        metric == BarcodeDistanceMetric::Edit
        && reference.length + radius > 32
    ) {

        throw std::invalid_argument(
            "Edit neighborhood exceeds packed sequence length"
        );
    }

    SequenceSet visited;

    SequenceSet frontier;

    visited.insert(reference);

    frontier.insert(reference);

    std::vector<BarcodeNeighbor> result;

    result.push_back({reference, 0});

    for (
        std::size_t distance = 1;
        distance <= radius;
        ++distance
    ) {

        SequenceSet next;

        for (const auto& sequence : frontier) {

            generate_one_step(
                sequence,
                metric,
                next
            );
        }

        frontier.clear();

        for (const auto& sequence : next) {

            if (!visited.insert(sequence).second) {
                continue;
            }

            frontier.insert(sequence);

            result.push_back({
                sequence,
                static_cast<std::uint8_t>(distance)
            });
        }
    }

    return result;
}

}  // namespace unidex
