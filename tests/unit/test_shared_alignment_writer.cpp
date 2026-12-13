#include "unidex/alignment_writer.hpp"
#include "unidex/alignment_reader.hpp"

#include <catch2/catch_test_macros.hpp>

#include <htslib/thread_pool.h>

#include <cstdlib>
#include <filesystem>
#include <future>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace unidex;

namespace {

struct SharedWriterFixture {

    std::filesystem::path root;

    SharedWriterFixture()
    {
        auto pattern = (
            std::filesystem::temp_directory_path()
            / "unidex-shared-writer-XXXXXX"
        ).string();

        const auto directory =
            ::mkdtemp(pattern.data());

        if (!directory)
            throw std::runtime_error(
                "Cannot create shared writer fixture"
            );

        root = directory;
    }

    ~SharedWriterFixture()
    {
        std::error_code error;

        std::filesystem::remove_all(
            root, error
        );
    }
};


OutputRecord make_output(
    std::size_t index
)
{
    OutputRecord record;

    record.name =
        "barcode:" + std::to_string(index);

    record.sequence =
        std::string(100, "ACGT"[index % 4]);

    if (index % 7 != 0) {

        record.qualities.emplace(
            100,
            static_cast<std::uint8_t>(
                index % 40
            )
        );
    }

    record.read_group = "Z0001";

    record.string_tags["ba"] = "ACGT";

    record.string_tags["bb"] = "TGCA";

    return record;
}

} // namespace


TEST_CASE(
    "Multiple alignment writers share codec resources",
    "[output][alignment][codec_pool]"
)
{
    SharedWriterFixture fixture;

    AlignmentWriterOptions options;

    options.read_groups = {
        {"Z0001", "sample"}
    };

    std::string extension;

    SECTION("BAM") {

        options.format =
            AlignmentOutputFormat::Bam;

        extension = ".bam";
    }

    SECTION("CRAM") {

        options.format =
            AlignmentOutputFormat::Cram;

        extension = ".cram";
    }

    options.codec_pool =
        std::shared_ptr<hts_tpool>(
            hts_tpool_init(4),
            hts_tpool_destroy
        );

    REQUIRE(options.codec_pool);

    constexpr std::size_t groups = 4;

    constexpr std::size_t records = 10000;

    std::vector<
        std::future<std::uint64_t>
    > tasks;

    for (std::size_t group = 0; group < groups; ++group) {

        tasks.push_back(
            std::async(
                std::launch::async,
                [&, group]() {

                    const auto path =
                        fixture.root
                        / (
                            std::to_string(group)
                            + extension
                        );

                    AlignmentWriter writer(
                        path,
                        options
                    );

                    for (
                        std::size_t i = 0;
                        i < records;
                        ++i
                    ) {

                        writer.write(
                            make_output(i)
                        );
                    }

                    writer.close();

                    return writer.records_written();
                }
            )
        );
    }

    for (auto& task : tasks)
        REQUIRE(task.get() == records);

    // All files must be readable after the shared
    // encoding resources have been released.

    options.codec_pool.reset();

    for (std::size_t group = 0; group < groups; ++group) {

        AlignmentReader reader(
            fixture.root
            / (
                std::to_string(group)
                + extension
            )
        );

        SequencingRecord observed;

        for (
            std::size_t i = 0;
            i < records;
            ++i
        ) {

            const auto expected =
                make_output(i);

            REQUIRE(reader.next(observed));

            REQUIRE(
                observed.name
                == expected.name
            );

            REQUIRE(
                observed.sequence
                == expected.sequence
            );

            REQUIRE(
                observed.qualities
                == expected.qualities
            );

            REQUIRE(
                observed.read_group
                == expected.read_group
            );

            REQUIRE(
                observed.alignment_flags == 4
            );
        }

        REQUIRE_FALSE(reader.next(observed));
    }
}


TEST_CASE(
    "Alignment writer rejects conflicting codec allocations",
    "[output][alignment][codec_pool]"
)
{
    SharedWriterFixture fixture;

    AlignmentWriterOptions options;

    options.codec_pool =
        std::shared_ptr<hts_tpool>(
            hts_tpool_init(2),
            hts_tpool_destroy
        );

    REQUIRE(options.codec_pool);

    SECTION("Independent threads and shared pool") {

        options.threads = 2;

        REQUIRE_THROWS(
            AlignmentWriter(
                fixture.root / "invalid.bam",
                options
            )
        );
    }

    SECTION("Invalid queue size") {

        options.codec_queue_size = 0;

        REQUIRE_THROWS(
            AlignmentWriter(
                fixture.root / "invalid.bam",
                options
            )
        );
    }
}
