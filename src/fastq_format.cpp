#include "unidex/fastq_format.hpp"
#include <stdexcept>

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

} // namespace unidex
