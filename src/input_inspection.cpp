#include "unidex/input_inspection.hpp"

#include <htslib/sam.h>

#include <chrono>
#include <map>
#include <string>

namespace unidex {

nlohmann::json inspect_alignment(
    const std::filesystem::path& input,
    std::uint64_t record_limit,
    const AlignmentReaderOptions& options
)
{
    using Clock = std::chrono::steady_clock;

    const auto start = Clock::now();

    AlignmentReader reader(input, options);

    SequencingRecord record;

    std::uint64_t records = 0;
    std::uint64_t bases = 0;
    std::uint64_t quality_bases = 0;
    std::uint64_t quality_sum = 0;

    std::uint64_t missing_quality = 0;
    std::uint64_t missing_rg = 0;

    std::uint64_t unmapped = 0;
    std::uint64_t secondary = 0;
    std::uint64_t supplementary = 0;
    std::uint64_t paired = 0;
    std::uint64_t reverse = 0;

    bool reached_eof = false;

    std::map<
        std::string,
        std::uint64_t
    > read_groups;

    std::map<
        std::string,
        std::uint64_t
    > length_counts;

    std::map<
        std::string,
        std::uint64_t
    > base_counts;

    while (records < record_limit) {

        if (!reader.next(record)) {

            reached_eof = true;
            break;
        }

        ++records;

        bases += record.sequence.size();

        ++length_counts[
            std::to_string(record.sequence.size())
        ];

        if (record.read_group) {

            ++read_groups[
                *record.read_group
            ];

        } else {

            ++missing_rg;
        }

        for (const char base : record.sequence) {

            ++base_counts[
                std::string(1, base)
            ];
        }

        if (record.qualities) {

            quality_bases +=
                record.qualities->size();

            for (
                const auto quality
                : *record.qualities
            ) {

                quality_sum += quality;
            }

        } else {

            ++missing_quality;
        }

        const auto flags =
            record.alignment_flags;

        if (flags & BAM_FUNMAP) {
            ++unmapped;
        }

        if (flags & BAM_FSECONDARY) {
            ++secondary;
        }

        if (flags & BAM_FSUPPLEMENTARY) {
            ++supplementary;
        }

        if (flags & BAM_FPAIRED) {
            ++paired;
        }

        if (flags & BAM_FREVERSE) {
            ++reverse;
        }
    }

    const double elapsed =
        std::chrono::duration<double>(
            Clock::now() - start
        ).count();

    nlohmann::json mean_quality = nullptr;

    if (quality_bases > 0) {

        mean_quality =
            static_cast<double>(quality_sum)
            / quality_bases;
    }

    nlohmann::json mean_length = nullptr;

    if (records > 0) {

        mean_length =
            static_cast<double>(bases)
            / records;
    }

    return {

        {"input", input.string()},

        {"requested_records", record_limit},

        {"records", records},

        {"reached_eof", reached_eof},

        {"total_bases", bases},

        {"mean_read_length", mean_length},

        {"mean_base_quality", mean_quality},

        {"missing_quality_records", missing_quality},

        {"missing_rg_records", missing_rg},

        {"read_groups", read_groups},

        {"read_length_counts", length_counts},

        {"base_counts", base_counts},

        {"unmapped_records", unmapped},

        {"secondary_records", secondary},

        {"supplementary_records", supplementary},

        {"paired_records", paired},

        {"reverse_flag_records", reverse},

        {"reader_threads", options.threads},

        {"elapsed_seconds", elapsed},

        {"records_per_second",
            elapsed > 0
                ? records / elapsed
                : 0.0}
    };
}

}  // namespace unidex
