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


namespace unidex {

nlohmann::json inspect_fastq_streams(
    const std::vector<InputStreamSpec>& streams,
    std::uint64_t record_limit
)
{
    using Clock =
        std::chrono::steady_clock;

    const auto start =
        Clock::now();

    BundleReader reader(streams);

    SequencingBundle bundle;

    struct Statistics {

        std::uint64_t records = 0;

        std::uint64_t bases = 0;

        std::uint64_t quality_sum = 0;

        std::uint64_t quality_bases = 0;

        std::uint64_t missing_quality = 0;

        std::map<
            std::string,
            std::uint64_t
        > lengths;
    };

    std::map<
        std::string,
        Statistics
    > statistics;

    for (const auto& stream : streams) {

        statistics.try_emplace(
            stream.name
        );
    }

    bool reached_eof = false;

    std::uint64_t bundles = 0;

    while (bundles < record_limit) {

        if (!reader.next(bundle)) {

            reached_eof = true;

            break;
        }

        ++bundles;

        for (
            const auto& [name, record]
            : bundle.streams
        ) {

            auto& stats =
                statistics.at(name);

            ++stats.records;

            stats.bases +=
                record.sequence.size();

            ++stats.lengths[
                std::to_string(
                    record.sequence.size()
                )
            ];

            if (record.qualities) {

                stats.quality_bases +=
                    record.qualities->size();

                for (
                    const auto quality
                    : *record.qualities
                ) {

                    stats.quality_sum += quality;
                }

            } else {

                ++stats.missing_quality;
            }
        }
    }

    const double elapsed =
        std::chrono::duration<double>(
            Clock::now() - start
        ).count();

    nlohmann::json details =
        nlohmann::json::object();

    for (const auto& stream : streams) {

        const auto& stats =
            statistics.at(stream.name);

        nlohmann::json mean_length =
            nullptr;

        nlohmann::json mean_quality =
            nullptr;

        if (stats.records > 0) {

            mean_length =
                static_cast<double>(stats.bases)
                / stats.records;
        }

        if (stats.quality_bases > 0) {

            mean_quality =
                static_cast<double>(
                    stats.quality_sum
                )
                / stats.quality_bases;
        }

        details[stream.name] = {

            {"input", stream.path.string()},

            {"records", stats.records},

            {"total_bases", stats.bases},

            {"mean_read_length", mean_length},

            {"mean_base_quality", mean_quality},

            {"missing_quality_records",
                stats.missing_quality},

            {"read_length_counts",
                stats.lengths}
        };
    }

    return {

        {"requested_bundles", record_limit},

        {"bundles", bundles},

        {"physical_records",
            bundles * streams.size()},

        {"stream_count", streams.size()},

        {"read_name_validation", true},

        {"inspected_prefix_synchronized", true},

        {"reached_eof", reached_eof},

        {"streams", details},

        {"elapsed_seconds", elapsed},

        {"bundles_per_second",
            elapsed > 0
                ? bundles / elapsed
                : 0.0}
    };
}

}  // namespace unidex
