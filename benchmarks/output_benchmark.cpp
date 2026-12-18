#include "unidex/alignment_reader.hpp"
#include "unidex/alignment_writer.hpp"
#include "unidex/fastq_writer.hpp"

#include <htslib/sam.h>
#include <nlohmann/json.hpp>

#include <chrono>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

using Clock = std::chrono::steady_clock;

using Json = nlohmann::json;


template<class Writer>
Json benchmark_writer(
    const std::string& format,
    const fs::path& path,
    Writer& writer,
    const std::vector<unidex::OutputRecord>& records
)
{
    const auto start = Clock::now();

    for (const auto& record : records) {
        writer.write(record);
    }

    writer.close();

    const double seconds =
        std::chrono::duration<double>(
            Clock::now() - start
        ).count();

    return {

        {"format", format},

        {"path", path.string()},

        {"records", records.size()},

        {"bytes", fs::file_size(path)},

        {"seconds", seconds},

        {"records_per_second",
            seconds > 0
                ? records.size() / seconds
                : 0.0},

        {"bytes_per_record",
            records.empty()
                ? 0.0
                : double(fs::file_size(path))
                    / records.size()}
    };
}


int main(int argc, char** argv)
{
    if (argc != 5) {

        std::cerr
            << "Usage: unidex_output_benchmark "
            << "INPUT.cram OUTPUT_DIR RECORDS THREADS\n";

        return 1;
    }

    try {

        const fs::path input = argv[1];

        const fs::path directory = argv[2];

        const auto limit =
            std::stoull(argv[3]);

        const int threads =
            std::stoi(argv[4]);

        if (!limit || threads < 1) {

            throw std::runtime_error(
                "Invalid record or thread count"
            );
        }

        fs::create_directories(directory);

        std::vector<unidex::OutputRecord> records;

        records.reserve(limit);

        unidex::AlignmentReaderOptions reader_options;

        reader_options.threads = threads;

        unidex::AlignmentReader reader(
            input,
            reader_options
        );

        unidex::AlignmentWriterOptions options;

        options.threads = threads;

        options.compression_level = 2;

        unidex::SequencingRecord source;

        std::uint64_t excluded = 0;

        const auto load_start =
            Clock::now();

        while (
            records.size() < limit
            && reader.next(source)
        ) {

            if (
                !(source.alignment_flags & BAM_FUNMAP)

                || (
                    source.alignment_flags
                    & (
                        BAM_FSECONDARY
                        | BAM_FSUPPLEMENTARY
                        | BAM_FPAIRED
                    )
                )

                || source.sequence.empty()

                || !source.qualities

                || !source.read_group
            ) {

                ++excluded;

                continue;
            }

            unidex::OutputRecord record;

            record.name =
                *source.read_group
                + "-ACGTTAAGAC-GAACCGCG:"
                + std::to_string(records.size() + 1);

            record.sequence =
                source.sequence;

            record.qualities =
                source.qualities;

            record.read_group =
                source.read_group;

            // Synthetic tags for writer testing only.
            // No actual barcode recognition is performed.

            record.string_tags = {
                {"ba", "ACGTTAAGAC"},
                {"bb", "GAACCGCG"}
            };

            options.read_groups[
                *source.read_group
            ] = *source.read_group;

            records.push_back(
                std::move(record)
            );
        }

        if (records.empty()) {

            throw std::runtime_error(
                "No eligible benchmark records"
            );
        }

        const double load_seconds =
            std::chrono::duration<double>(
                Clock::now() - load_start
            ).count();

        Json results = Json::array();

        {
            const auto path =
                directory / "benchmark.fastq.gz";

            unidex::FastqWriterOptions fastq_options;

            fastq_options.compression_level = 2;

            unidex::FastqWriter writer(
                path,
                fastq_options
            );

            results.push_back(
                benchmark_writer(
                    "fastq.gz",
                    path,
                    writer,
                    records
                )
            );
        }

        {
            const auto path =
                directory / "benchmark.bam";

            options.format =
                unidex::AlignmentOutputFormat::Bam;

            unidex::AlignmentWriter writer(
                path,
                options
            );

            results.push_back(
                benchmark_writer(
                    "bam",
                    path,
                    writer,
                    records
                )
            );
        }

        {
            const auto path =
                directory / "benchmark.cram";

            options.format =
                unidex::AlignmentOutputFormat::Cram;

            unidex::AlignmentWriter writer(
                path,
                options
            );

            results.push_back(
                benchmark_writer(
                    "cram",
                    path,
                    writer,
                    records
                )
            );
        }

        std::cout << Json({

            {"input", input.string()},

            {"records", records.size()},

            {"excluded_input_records", excluded},

            {"threads", threads},

            {"compression_level", 2},

            {"load_seconds", load_seconds},

            {"synthetic_barcode_metadata", true},

            {"results", results}

        }).dump(4) << '\n';

        return 0;

    } catch (const std::exception& error) {

        std::cerr
            << "ERROR: "
            << error.what()
            << '\n';

        return 1;
    }
}
