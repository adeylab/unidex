#include "unidex/output_record.hpp"

#include <stdexcept>

namespace unidex {

void validate_output_record(
    const OutputRecord& record
)
{
    if (record.name.empty()) {

        throw std::runtime_error(
            "Output read name is empty"
        );
    }

    for (const unsigned char c : record.name) {

        if (c <= 32 || c >= 127) {

            throw std::runtime_error(
                "Invalid output read name"
            );
        }
    }

    if (record.sequence.empty()) {

        throw std::runtime_error(
            "Cannot write an empty output sequence"
        );
    }

    const std::string allowed =
        "ACGTNMRWSYKVHDB";

    for (const char base : record.sequence) {

        if (allowed.find(base) == std::string::npos) {

            throw std::runtime_error(
                "Invalid output nucleotide"
            );
        }
    }

    if (record.qualities) {

        if (
            record.qualities->size()
            != record.sequence.size()
        ) {

            throw std::runtime_error(
                "Output sequence and quality lengths differ"
            );
        }

        for (const auto q : *record.qualities) {

            if (q > 93) {

                throw std::runtime_error(
                    "Invalid output Phred quality"
                );
            }
        }
    }
}

}  // namespace unidex
