#include "unidex/nucleotide_encoding.hpp"

#include <bit>
#include <stdexcept>

namespace unidex {

namespace {

constexpr std::uint64_t mask_alternating =
    0x5555555555555555ULL;


bool valid_packed(PackedSequence sequence) noexcept
{
    if (sequence.length > 32) {
        return false;
    }

    if (sequence.length == 32) {
        return true;
    }

    return (
        sequence.bits
        >> (2U * sequence.length)
    ) == 0;
}

}  // anonymous namespace


std::optional<PackedSequence> pack_sequence(
    std::string_view sequence
) noexcept
{
    if (sequence.size() > 32) {
        return std::nullopt;
    }

    std::uint64_t bits = 0;

    for (const char base : sequence) {

        bits <<= 2;

        switch (base) {

            case 'A':
                break;

            case 'C':
                bits |= 1;
                break;

            case 'G':
                bits |= 2;
                break;

            case 'T':
                bits |= 3;
                break;

            default:
                return std::nullopt;
        }
    }

    return PackedSequence{
        bits,
        static_cast<std::uint8_t>(
            sequence.size()
        )
    };
}


std::string unpack_sequence(
    PackedSequence sequence
)
{
    if (!valid_packed(sequence)) {

        throw std::invalid_argument(
            "Invalid packed nucleotide sequence"
        );
    }

    constexpr char bases[] = "ACGT";

    std::string result(
        sequence.length, 'A'
    );

    for (
        std::size_t i = result.size();
        i > 0;
        --i
    ) {

        result[i - 1] =
            bases[sequence.bits & 3ULL];

        sequence.bits >>= 2;
    }

    return result;
}


PackedSequence packed_reverse_complement(
    PackedSequence sequence
)
{
    if (!valid_packed(sequence)) {

        throw std::invalid_argument(
            "Invalid packed nucleotide sequence"
        );
    }

    std::uint64_t result = 0;

    for (
        unsigned int i = 0;
        i < sequence.length;
        ++i
    ) {

        result <<= 2;

        result |=
            (sequence.bits & 3ULL) ^ 3ULL;

        sequence.bits >>= 2;
    }

    return {
        result,
        sequence.length
    };
}


std::optional<unsigned int>
packed_hamming_distance(
    PackedSequence a,
    PackedSequence b
)
{
    if (
        !valid_packed(a)
        || !valid_packed(b)
    ) {

        throw std::invalid_argument(
            "Invalid packed nucleotide sequence"
        );
    }

    if (a.length != b.length) {
        return std::nullopt;
    }

    auto differences = a.bits ^ b.bits;

    // Collapse each two-bit nucleotide into one
    // mismatch indicator.

    differences |= differences >> 1;

    differences &= mask_alternating;

    return static_cast<unsigned int>(
        std::popcount(differences)
    );
}


std::size_t PackedSequenceHash::operator()(
    const PackedSequence& sequence
) const noexcept
{
    // Mix the full 64-bit sequence and its length.
    // Length is part of the key and cannot be omitted.

    std::uint64_t value =
        sequence.bits
        ^ (
            std::uint64_t(sequence.length)
            * 0x9e3779b97f4a7c15ULL
        );

    value ^= value >> 30;
    value *= 0xbf58476d1ce4e5b9ULL;

    value ^= value >> 27;
    value *= 0x94d049bb133111ebULL;

    value ^= value >> 31;

    return static_cast<std::size_t>(value);
}


bool valid_barcode_observation(
    std::string_view sequence
) noexcept
{
    if (sequence.empty()) {
        return false;
    }

    for (const char base : sequence) {

        switch (base) {

            case 'A':
            case 'C':
            case 'G':
            case 'T':
            case 'N':
                break;

            default:
                return false;
        }
    }

    return true;
}

}  // namespace unidex
