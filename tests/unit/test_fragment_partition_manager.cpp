#include "unidex/partition_manager.hpp"
#include "unidex/fastq_fragment.hpp"
#include "unidex/fastq_reader.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

using namespace unidex;

namespace {

namespace fs = std::filesystem;

struct Fixture {

    fs::path root;

    Fixture()
    {
        auto pattern = (
            fs::temp_directory_path()
            / "unidex-fragment-partitions-XXXXXX"
        ).string();

        const auto path = ::mkdtemp(pattern.data());

        if (!path)
            throw std::runtime_error(
                "Cannot create test directory"
            );

        root = path;
    }

    ~Fixture()
    {
        std::error_code error;

        fs::remove_all(root, error);
    }
};


PartitionDestination destination_for(
    const fs::path& directory,
    unsigned partition,
    bool paired,
    bool compressed
)
{
    PartitionDestination destination;

    destination.mode = "custom_mode";

    destination.identity = {
        "custom_mode",
        std::to_string(partition)
    };

    destination.format = OutputFormat::Fastq;

    destination.layout =
        paired
        ? OutputLayout::PairedEnd
        : OutputLayout::SingleEnd;

    const auto prefix =
        "partition_" + std::to_string(partition);

    const std::string extension =
        compressed ? ".fastq.gz" : ".fastq";

    if (paired) {

        destination.files = {
            directory / (prefix + ".R1" + extension),
            directory / (prefix + ".R2" + extension)
        };

    } else {

        destination.files = {
            directory / (prefix + extension)
        };
    }

    return destination;
}


EncodedFastqBundle make_fragment(
    const UnifiedOutputOptions& options,
    unsigned partition,
    unsigned batch
)
{
    FastqFragmentBuffer first(options.fastq);

    FastqFragmentBuffer second(options.fastq);

    const bool paired =
        options.layout == OutputLayout::PairedEnd;

    for (unsigned i = 0; i < 25; ++i) {

        OutputRecord record;

        record.name =
            "cell"
            + std::to_string(partition)
            + ":"
            + std::to_string(batch * 25 + i + 1);

        record.sequence = "ACGTACGT";

        record.qualities.emplace(8, 30);

        record.mate =
            paired
            ? OutputMate::First
            : OutputMate::Single;

        first.append(record);

        if (paired) {

            record.sequence = "TGCATGCA";

            record.mate = OutputMate::Second;

            second.append(record);
        }
    }

    FastqFragmentEncoder encoder(options.fastq);

    EncodedFastqBundle fragment;

    fragment.first = encoder.encode(
        first.data(),
        first.records()
    );

    if (paired) {

        fragment.second = encoder.encode(
            second.data(),
            second.records()
        );
    }

    return fragment;
}

} // namespace


TEST_CASE(
    "FASTQ fragments support many destinations with bounded open files",
    "[output][partition][fragment]"
)
{
    Fixture fixture;

    bool paired = false;
    bool compressed = true;

    SECTION("Single-end gzip") {}

    SECTION("Paired-end gzip") {
        paired = true;
    }

    SECTION("Single-end plain FASTQ") {
        compressed = false;
    }

    SECTION("Paired-end plain FASTQ") {
        paired = true;
        compressed = false;
    }

    PartitionManagerOptions manager_options;

    manager_options.output_directory =
        fixture.root / "published";

    manager_options.maximum_open_files = 2;

    UnifiedOutputOptions output_options;

    output_options.format = OutputFormat::Fastq;

    output_options.layout =
        paired
        ? OutputLayout::PairedEnd
        : OutputLayout::SingleEnd;

    output_options.fastq.compressed = compressed;

    PartitionManager manager(manager_options);

    manager.register_mode(
        "custom_mode",
        output_options
    );

    constexpr unsigned partitions = 12;

    // Deliberately not original input order.

    const std::vector<unsigned> order{
        3, 1, 4, 0, 2
    };

    for (const auto batch : order) {

        for (
            unsigned partition = 0;
            partition < partitions;
            ++partition
        ) {

            const auto destination = destination_for(
                manager_options.output_directory,
                partition,
                paired,
                compressed
            );

            auto fragment = make_fragment(
                output_options,
                partition,
                batch
            );

            manager.write_fastq_fragment(
                destination,
                fragment
            );

            REQUIRE(manager.open_files() == 0);
        }
    }

    REQUIRE(
        manager.partition_count() == partitions
    );

    REQUIRE(
        manager.peak_open_files() <= 2
    );

    manager.finalize();

    manager.validate_outputs();

    manager.publish();

    REQUIRE(manager.published());

    for (
        unsigned partition = 0;
        partition < partitions;
        ++partition
    ) {

        const auto destination = destination_for(
            manager_options.output_directory,
            partition,
            paired,
            compressed
        );

        FastqReader first(destination.files.at(0));

        SequencingRecord a;

        std::unique_ptr<FastqReader> second;

        if (paired) {

            second = std::make_unique<FastqReader>(
                destination.files.at(1)
            );
        }

        SequencingRecord b;

        for (const auto batch : order) {

            for (unsigned i = 0; i < 25; ++i) {

                const auto expected =
                    "cell"
                    + std::to_string(partition)
                    + ":"
                    + std::to_string(
                        batch * 25 + i + 1
                    );

                REQUIRE(first.next(a));

                REQUIRE(a.name == expected);

                REQUIRE(a.sequence == "ACGTACGT");

                REQUIRE(
                    a.qualities ==
                    std::vector<std::uint8_t>(8, 30)
                );

                if (paired) {

                    REQUIRE(second->next(b));

                    REQUIRE(b.name == a.name);

                    REQUIRE(b.sequence == "TGCATGCA");

                    REQUIRE(b.qualities == a.qualities);
                }
            }
        }

        REQUIRE_FALSE(first.next(a));

        if (paired)
            REQUIRE_FALSE(second->next(b));
    }
}


TEST_CASE(
    "Fragment manager rejects inconsistent paired output",
    "[output][partition][fragment]"
)
{
    Fixture fixture;

    PartitionManagerOptions manager_options;

    manager_options.output_directory =
        fixture.root / "published";

    UnifiedOutputOptions options;

    options.format = OutputFormat::Fastq;

    options.layout = OutputLayout::PairedEnd;

    PartitionManager manager(manager_options);

    manager.register_mode("custom_mode", options);

    const auto destination = destination_for(
        manager_options.output_directory,
        0,
        true,
        true
    );

    auto fragment = make_fragment(options, 0, 0);

    SECTION("Missing mate") {

        fragment.second.reset();
    }

    SECTION("Unequal mate counts") {

        ++fragment.second->records;
    }

    SECTION("Inconsistent compression") {

        fragment.first.compressed = false;
    }

    REQUIRE_THROWS(
        manager.write_fastq_fragment(
            destination,
            fragment
        )
    );

    REQUIRE(manager.failed());

    REQUIRE_FALSE(manager.published());

    REQUIRE_THROWS(manager.finalize());
}


TEST_CASE(
    "Fragment destinations cannot be reopened after retirement",
    "[output][partition][fragment]"
)
{
    Fixture fixture;

    PartitionManagerOptions manager_options;

    manager_options.output_directory =
        fixture.root / "published";

    UnifiedOutputOptions options;

    PartitionManager manager(manager_options);

    manager.register_mode("custom_mode", options);

    const auto destination = destination_for(
        manager_options.output_directory,
        0,
        false,
        true
    );

    auto fragment = make_fragment(options, 0, 0);

    manager.write_fastq_fragment(
        destination,
        fragment
    );

    manager.retire(destination.identity);

    REQUIRE(
        manager.retired_partition_count() == 1
    );

    REQUIRE_THROWS(
        manager.write_fastq_fragment(
            destination,
            fragment
        )
    );

    REQUIRE(manager.failed());
}
