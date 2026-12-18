#pragma once

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string_view>

namespace unidex {


// Global unit-cost Levenshtein distance between
// a fixed reference of 1-64 ACGT bases and
// successive prefixes of an observed sequence.
//
// Non-ACGT observations are literal mismatches.
//
// Unsigned integer overflow is intentional in
// the bit-vector update.

class BitEditPattern {

public:

    explicit BitEditPattern(
        std::string_view reference, bool reverse = false
    )
        : length_(reference.size())
    {
        if (length_ == 0 || length_ > 64) {

            throw std::invalid_argument(
                "Bit edit reference length must be 1-64"
            );
        }

        for (
            std::size_t i = 0;
            i < length_;
            ++i
        ) {

            const auto index =
                base_index(reference[reverse ? length_ - 1 - i : i]);

            if (index == 4) {

                throw std::invalid_argument(
                    "Bit edit reference must contain ACGT"
                );
            }

            masks_[index] |=
                std::uint64_t{1} << i;
        }

        highest_bit_ =
            std::uint64_t{1} << (length_ - 1);
    }


    std::size_t length() const noexcept
    {
        return length_;
    }


    std::uint64_t mask(char base) const noexcept
    {
        return masks_[base_index(base)];
    }


    std::uint64_t highest_bit() const noexcept
    {
        return highest_bit_;
    }


private:

    static std::size_t base_index(
        char base
    ) noexcept
    {
        switch (base) {

            case 'A': return 0;
            case 'C': return 1;
            case 'G': return 2;
            case 'T': return 3;

            default: return 4;
        }
    }


    std::size_t length_;

    std::array<std::uint64_t, 5> masks_{};

    std::uint64_t highest_bit_ = 0;
};


// A new state is initialized for each observed
// sequence or candidate alignment start.

class BitEditState {

public:

    explicit BitEditState(
        const BitEditPattern& pattern
    ) noexcept

        : pattern_(pattern),

          score_(
              static_cast<int>(pattern.length())
          )
    {
    }


    std::size_t distance() const noexcept
    {
        return static_cast<std::size_t>(score_);
    }


    // Distance to any prefix of the same reference after the current
    // global-alignment column. Vertical differences are encoded in VP/VN.
    std::size_t prefix_distance(std::size_t prefix_length) const noexcept
    {
        const auto low = prefix_length == 64 ? ~std::uint64_t{0}
            : (std::uint64_t{1} << prefix_length) - 1;
        const auto full = pattern_.length() == 64 ? ~std::uint64_t{0}
            : (std::uint64_t{1} << pattern_.length()) - 1;
        const auto high = full & ~low;
        return static_cast<std::size_t>(score_ - std::popcount(positive_ & high)
            + std::popcount(negative_ & high));
    }

    std::size_t advance(char base) noexcept { return step<true>(base); }
    // Free leading observed bases: distance to the best suffix of text
    // seen so far. Reverse both sequences to find valid alignment starts.
    std::size_t advance_semiglobal(char base) noexcept { return step<false>(base); }

private:
    template<bool Global>
    std::size_t step(char base) noexcept
    {
        const std::uint64_t eq =
            pattern_.mask(base);

        const std::uint64_t xv =
            eq | negative_;

        const std::uint64_t xh =
            (((eq & positive_) + positive_)
                ^ positive_)
            | eq;

        std::uint64_t ph =
            negative_ | ~(xh | positive_);

        std::uint64_t mh =
            positive_ & xh;

        if (ph & pattern_.highest_bit()) {
            ++score_;
        }

        if (mh & pattern_.highest_bit()) {
            --score_;
        }

        // The low bit implements global alignment
        // rather than free leading observation bases.

        ph = (ph << 1) | std::uint64_t{Global};

        mh <<= 1;

        positive_ =
            mh | ~(xv | ph);

        negative_ =
            ph & xv;

        return distance();
    }


private:

    const BitEditPattern& pattern_;

    std::uint64_t positive_ =
        ~std::uint64_t{0};

    std::uint64_t negative_ = 0;

    int score_;
};


} // namespace unidex
