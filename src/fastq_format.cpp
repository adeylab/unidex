#include "unidex/fastq_format.hpp"
#include <stdexcept>
#include <array>

namespace unidex {

void append_fastq_record(
    std::string& buffer,
    const OutputRecord& record,
    std::optional<std::uint8_t> missing_quality_fill
)
{
    if (
        missing_quality_fill
        && *missing_quality_fill > 93
    ) {
        throw std::invalid_argument(
            "Invalid missing-quality fill value"
        );
    }

    validate_output_record(record);

    if (
        !record.qualities
        && !missing_quality_fill
    ) {

        throw std::runtime_error(
            "FASTQ output requires base qualities"
        );
    }


    buffer += '@';

    buffer += record.name;

    buffer += '\n';

    buffer += record.sequence;

    buffer += "\n+\n";

    if (record.qualities) {

        for (const auto q : *record.qualities) {

            buffer += static_cast<char>(q + 33);
        }

    } else {

        buffer.append(
            record.sequence.size(),
            static_cast<char>(
                *missing_quality_fill + 33
            )
        );
    }

    buffer += '\n';

}


void append_fastq_payload(
    std::string& buffer,
    std::string_view name,
    std::string_view sequence,
    const std::optional<std::vector<std::uint8_t>>& qualities,
    std::optional<std::uint8_t> missing_quality_fill
)
{
    if (missing_quality_fill && *missing_quality_fill > 93)
        throw std::invalid_argument(
            "Invalid missing-quality fill value"
        );

    if (name.empty())
        throw std::runtime_error(
            "Output read name is empty"
        );

    for (unsigned char c : name)
        if (c <= 32 || c >= 127)
            throw std::runtime_error(
                "Invalid output read name"
            );

    if (sequence.empty())
        throw std::runtime_error(
            "Cannot write an empty output sequence"
        );

    static constexpr auto allowed = [] {
        std::array<bool, 256> table {};

        for (unsigned char c :
            std::string_view("ACGTNMRWSYKVHDB"))
            table[c] = true;

        return table;
    }();

    for (unsigned char c : sequence)
        if (!allowed[c])
            throw std::runtime_error(
                "Invalid output nucleotide"
            );

    if (qualities) {

        if (qualities->size() != sequence.size())
            throw std::runtime_error(
                "Output sequence and quality lengths differ"
            );

        for (const auto q : *qualities)
            if (q > 93)
                throw std::runtime_error(
                    "Invalid output Phred quality"
                );

    } else if (!missing_quality_fill) {

        throw std::runtime_error(
            "FASTQ output requires base qualities"
        );
    }

    const auto extra =
        name.size() + sequence.size() * 2 + 6;

    // Grow geometrically to avoid per-record reallocations.
    if (extra > buffer.capacity() - buffer.size()) {

        const auto required = buffer.size() + extra;

        const auto grown =
            buffer.capacity() + buffer.capacity() / 2;

        buffer.reserve(
            grown > required ? grown : required
        );
    }

    buffer += '@';
    buffer.append(name);
    buffer += '\n';
    buffer.append(sequence);
    buffer += "\n+\n";

    if (qualities) {

        const auto offset = buffer.size();

        buffer.resize(offset + sequence.size());

        auto* dest = buffer.data() + offset;

        const auto* source = qualities->data();

        for (std::size_t i=0; i<sequence.size(); ++i)
            dest[i] = static_cast<char>(source[i] + 33);

    } else {

        buffer.append(
            sequence.size(),
            static_cast<char>(*missing_quality_fill + 33)
        );
    }

    buffer += '\n';
}

} // namespace unidex
