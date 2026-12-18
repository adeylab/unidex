#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>

namespace unidex {

struct PackedSequence {

    std::uint64_t bits = 0;

    std::uint8_t length = 0;

    bool operator==(
        const PackedSequence&
    ) const noexcept = default;
};


struct PackedSequenceHash {

    std::size_t operator()(
        const PackedSequence& sequence
    ) const noexcept;
};


// Returns nullopt for non-ACGT sequences or
// sequences longer than 32 nucleotides.

std::optional<PackedSequence> pack_sequence(
    std::string_view sequence
) noexcept;


std::string unpack_sequence(
    PackedSequence sequence
);


PackedSequence packed_reverse_complement(
    PackedSequence sequence
);


std::optional<unsigned int> packed_hamming_distance(
    PackedSequence a,
    PackedSequence b
);


bool valid_barcode_observation(
    std::string_view sequence
) noexcept;

}  // namespace unidex
