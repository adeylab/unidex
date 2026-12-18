#pragma once

#include "unidex/fastq_fragment.hpp"
#include "unidex/unified_output_writer.hpp"

#include <cstdint>
#include <optional>
#include <stdexcept>
#include <limits>

namespace unidex {

struct EncodedFastqBundle {

    EncodedFastqFragment first;

    std::optional<EncodedFastqFragment> second;

    std::uint64_t bundles() const noexcept
    {
        return first.records;
    }

    std::uint64_t records() const
    {
        if (!second)
            return first.records;

        if (
            second->records >
            std::numeric_limits<std::uint64_t>::max()
                - first.records
        ) {
            throw std::overflow_error(
                "FASTQ fragment record count overflow"
            );
        }

        return first.records + second->records;
    }

    std::size_t bytes() const
    {
        if (!second)
            return first.bytes.size();

        if (
            second->bytes.size() >
            std::numeric_limits<std::size_t>::max()
                - first.bytes.size()
        ) {
            throw std::overflow_error(
                "FASTQ fragment byte count overflow"
            );
        }

        return first.bytes.size()
            + second->bytes.size();
    }
};


inline void validate_fastq_fragment_bundle(
    const EncodedFastqBundle& bundle,
    const UnifiedOutputOptions& options
)
{
    if (options.format != OutputFormat::Fastq) {

        throw std::invalid_argument(
            "FASTQ fragments require FASTQ output"
        );
    }

    const bool paired =
        options.layout == OutputLayout::PairedEnd;

    if (bundle.second.has_value() != paired) {

        throw std::invalid_argument(
            "FASTQ fragment layout mismatch"
        );
    }

    const auto validate =
        [&](const EncodedFastqFragment& fragment) {

            if (
                !fragment.records
                || fragment.bytes.empty()
                || !fragment.uncompressed_bytes
            ) {
                throw std::invalid_argument(
                    "Empty or inconsistent FASTQ fragment"
                );
            }

            if (
                fragment.compressed
                != options.fastq.compressed
            ) {
                throw std::invalid_argument(
                    "FASTQ fragment compression mismatch"
                );
            }

            if (
                !fragment.compressed
                && fragment.bytes.size()
                    != fragment.uncompressed_bytes
            ) {
                throw std::invalid_argument(
                    "Uncompressed FASTQ fragment size mismatch"
                );
            }
        };

    validate(bundle.first);

    if (bundle.second) {

        validate(*bundle.second);

        if (
            bundle.first.records
            != bundle.second->records
        ) {
            throw std::invalid_argument(
                "FASTQ mate fragment count mismatch"
            );
        }
    }

    // Check aggregate arithmetic before emission.

    (void)bundle.records();

    (void)bundle.bytes();
}

} // namespace unidex
