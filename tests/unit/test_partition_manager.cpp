#include <catch2/catch_test_macros.hpp>

#include "unidex/partition_manager.hpp"
#include "unidex/alignment_reader.hpp"
#include "unidex/fastq_reader.hpp"

#include <cstdlib>
#include <fstream>
#include <vector>

namespace {

using namespace unidex;

namespace fs = std::filesystem;

struct TempDirectory {

    fs::path path;

    TempDirectory()
    {
        auto pattern = (
            fs::temp_directory_path()
            / "unidex-partition-XXXXXX"
        ).string();

        std::vector<char> buffer(
            pattern.begin(),
            pattern.end()
        );

        buffer.push_back('\0');

        const char* created =
            ::mkdtemp(buffer.data());

        REQUIRE(created != nullptr);

        path = created;
    }

    ~TempDirectory()
    {
        std::error_code error;

        fs::remove_all(path, error);
    }
};

OutputBundle make_bundle(
    const std::string& name,
    bool paired = false
)
{
    OutputBundle bundle;

    bundle.first.name = name;

    bundle.first.sequence = "ACGTACGT";

    bundle.first.qualities.emplace(8, 30);

    bundle.first.read_group = "Z0018";

    bundle.first.string_tags = {
        {"ba", "ACGT"}
    };

    if (paired) {

        bundle.second = bundle.first;

        bundle.first.mate =
            OutputMate::First;

        bundle.second->mate =
            OutputMate::Second;

        bundle.second->sequence =
            "TTGGCCAA";
    }

    return bundle;
}

UnifiedOutputOptions settings(
    OutputFormat format,
    bool paired = false
)
{
    UnifiedOutputOptions options;

    options.format = format;

    options.layout =
        paired
        ? OutputLayout::PairedEnd
        : OutputLayout::SingleEnd;

    options.fastq.compressed = true;

    options.fastq.compression_level = 2;

    options.alignment.compression_level = 2;

    options.alignment.threads = 1;

    options.alignment.read_groups = {
        {"Z0018", "Z0018"}
    };

    return options;
}

PartitionDestination destination(
    const fs::path& directory,
    const std::string& key,
    OutputFormat format,
    bool paired = false
)
{
    PartitionDestination result;

    result.identity = {"test_mode", key};

    result.mode = "test_mode";

    result.format = format;

    result.layout =
        paired
        ? OutputLayout::PairedEnd
        : OutputLayout::SingleEnd;

    if (format == OutputFormat::Fastq) {

        result.files.push_back(
            directory / (key + ".R1.fastq.gz")
        );

        if (paired) {

            result.files.push_back(
                directory / (key + ".R2.fastq.gz")
            );
        }

    } else {

        result.files.push_back(
            directory / (
                key
                + (
                    format == OutputFormat::Bam
                    ? ".bam"
                    : ".cram"
                )
            )
        );
    }

    return result;
}

} // anonymous namespace

TEST_CASE(
    "Partition manager writes interleaved CRAM partitions",
    "[partition_manager]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 2});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    const auto a = destination(
        final, "A", OutputFormat::Cram
    );

    const auto b = destination(
        final, "B", OutputFormat::Cram
    );

    manager.write(a, make_bundle("A:1"));

    manager.write(b, make_bundle("B:1"));

    manager.write(a, make_bundle("A:2"));

    CHECK(manager.open_files() == 2);

    CHECK(manager.partition_count() == 2);

    CHECK_FALSE(fs::exists(final));

    manager.finalize();

    CHECK(manager.finalized());

    CHECK(manager.open_files() == 0);

    CHECK_FALSE(fs::exists(final));

    const auto report = manager.summary();

    CHECK(report.at("bundles_written") == 3);

    CHECK(report.at("records_written") == 3);

    CHECK(report.at("file_count") == 2);

    CHECK(report.at("published") == false);

    const auto stage =
        manager.staging_directory();

    CHECK(fs::exists(
        stage / "_unidex_output_manifest.json"
    ));

    AlignmentReader reader(stage / "A.cram");

    SequencingRecord record;

    REQUIRE(reader.next(record));

    CHECK(record.name == "A:1");

    CHECK(record.sequence == "ACGTACGT");

    REQUIRE(reader.next(record));

    CHECK(record.name == "A:2");

    CHECK_FALSE(reader.next(record));

    AlignmentReader second(stage / "B.cram");

    REQUIRE(second.next(record));

    CHECK(record.name == "B:1");

    CHECK_FALSE(second.next(record));
}

TEST_CASE(
    "Partition manager writes paired FASTQ files",
    "[partition_manager]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 2});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Fastq, true)
    );

    const auto dest = destination(
        final, "A", OutputFormat::Fastq, true
    );

    manager.write(dest, make_bundle("A:1", true));

    manager.write(dest, make_bundle("A:2", true));

    CHECK(manager.open_files() == 2);

    manager.finalize();

    const auto report = manager.summary();

    CHECK(report.at("bundles_written") == 2);

    CHECK(report.at("records_written") == 4);

    const auto stage =
        manager.staging_directory();

    FastqReader r1(stage / "A.R1.fastq.gz");

    FastqReader r2(stage / "A.R2.fastq.gz");

    SequencingRecord a;
    SequencingRecord b;

    REQUIRE(r1.next(a));
    REQUIRE(r2.next(b));

    CHECK(a.name == b.name);

    CHECK(a.sequence == "ACGTACGT");

    CHECK(b.sequence == "TTGGCCAA");

    REQUIRE(r1.next(a));
    REQUIRE(r2.next(b));

    CHECK(a.name == "A:2");

    CHECK(a.name == b.name);

    CHECK_FALSE(r1.next(a));
    CHECK_FALSE(r2.next(b));
}

TEST_CASE(
    "Partition manager writes paired BAM records",
    "[partition_manager]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 1});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Bam, true)
    );

    const auto dest = destination(
        final, "A", OutputFormat::Bam, true
    );

    manager.write(dest, make_bundle("A:1", true));

    manager.finalize();

    AlignmentReader reader(
        manager.staging_directory() / "A.bam"
    );

    SequencingRecord record;

    REQUIRE(reader.next(record));

    CHECK(record.name == "A:1");

    CHECK(record.alignment_flags == 77);

    REQUIRE(reader.next(record));

    CHECK(record.name == "A:1");

    CHECK(record.alignment_flags == 141);

    CHECK_FALSE(reader.next(record));
}

TEST_CASE(
    "Partition manager enforces physical file budget",
    "[partition_manager]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 1});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Fastq, true)
    );

    const auto dest = destination(
        final, "A", OutputFormat::Fastq, true
    );

    CHECK_THROWS(
        manager.write(
            dest, make_bundle("A:1", true)
        )
    );

    CHECK(manager.failed());

    CHECK(manager.open_files() == 0);

    CHECK_THROWS(manager.finalize());

    CHECK_FALSE(fs::exists(final));
}

TEST_CASE(
    "Partition manager rejects conflicting destinations",
    "[partition_manager]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 2});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    auto dest = destination(
        final, "A", OutputFormat::Cram
    );

    manager.write(dest, make_bundle("A:1"));

    dest.identity = {"test_mode", "B"};

    CHECK_THROWS(
        manager.write(dest, make_bundle("B:1"))
    );

    CHECK(manager.failed());

    CHECK_THROWS(manager.finalize());

    CHECK_FALSE(fs::exists(final));
}

TEST_CASE(
    "Finalized partition managers reject additional writes",
    "[partition_manager]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 1});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    const auto dest = destination(
        final, "A", OutputFormat::Cram
    );

    manager.write(dest, make_bundle("A:1"));

    manager.finalize();

    CHECK_NOTHROW(manager.finalize());

    CHECK_THROWS(
        manager.write(dest, make_bundle("A:2"))
    );
}

TEST_CASE(
    "Empty output runs can be finalized",
    "[partition_manager]"
)
{
    TempDirectory temp;

    PartitionManager manager({
        temp.path / "output", 1
    });

    manager.finalize();

    const auto report = manager.summary();

    CHECK(report.at("partition_count") == 0);

    CHECK(report.at("records_written") == 0);

    CHECK(report.at("status") == "staged_complete");
}

TEST_CASE(
    "Partition manager rejects destinations outside output root",
    "[partition_manager]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 1});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    auto dest = destination(
        temp.path, "A", OutputFormat::Cram
    );

    CHECK_THROWS(
        manager.write(dest, make_bundle("A:1"))
    );

    CHECK(manager.failed());
}


TEST_CASE(
    "Partition outputs are independently validated",
    "[partition_manager][publication]"
)
{
    for (auto format : {

        OutputFormat::Fastq,

        OutputFormat::Bam,

        OutputFormat::Cram
    }) {

        for (bool paired : {false, true}) {

            TempDirectory temp;

            const auto final = temp.path / "output";

            PartitionManager manager({final, 2});

            manager.register_mode(
                "test_mode",
                settings(format, paired)
            );

            const auto dest =
                destination(
                    final, "A", format, paired
                );

            manager.write(
                dest, make_bundle("A:1", paired)
            );

            manager.write(
                dest, make_bundle("A:2", paired)
            );

            manager.finalize();

            CHECK_NOTHROW(
                manager.validate_outputs()
            );
        }
    }
}


TEST_CASE(
    "Finalized outputs are atomically published",
    "[partition_manager][publication]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 2});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    const auto dest =
        destination(
            final, "A", OutputFormat::Cram
        );

    manager.write(dest, make_bundle("A:1"));

    CHECK_THROWS(manager.publish());

    manager.finalize();

    manager.validate_outputs();

    const auto staging =
        manager.staging_directory();

    CHECK_FALSE(fs::exists(final));

    manager.publish();

    CHECK(manager.published());

    CHECK_FALSE(fs::exists(staging));

    CHECK(fs::exists(final / "A.cram"));

    CHECK(fs::exists(
        final / "_unidex_output_manifest.json"
    ));

    CHECK_NOTHROW(manager.validate_outputs());

    CHECK_NOTHROW(manager.publish());

    const auto summary = manager.summary();

    CHECK(summary.at("published") == true);

    CHECK(summary.at("status") == "complete");

    CHECK(
        summary.at("output_bytes")
            .get<std::uint64_t>() > 0
    );
}


TEST_CASE(
    "Publication never overwrites existing directories",
    "[partition_manager][publication]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 1});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    manager.write(

        destination(
            final, "A", OutputFormat::Cram
        ),

        make_bundle("A:1")
    );

    manager.finalize();

    fs::create_directory(final);

    {
        std::ofstream sentinel(final / "existing.txt");

        sentinel << "retain existing data\n";
    }

    CHECK_THROWS(manager.publish());

    CHECK_FALSE(manager.published());

    CHECK(manager.failed());

    CHECK(fs::exists(final / "existing.txt"));

    CHECK_FALSE(fs::exists(final / "A.cram"));

    CHECK(fs::exists(
        manager.staging_directory() / "A.cram"
    ));
}


TEST_CASE(
    "Publication protects existing empty directories",
    "[partition_manager][publication]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 1});

    manager.finalize();

    fs::create_directory(final);

    CHECK_THROWS(manager.publish());

    CHECK(fs::is_directory(final));

    CHECK(fs::is_empty(final));
}


TEST_CASE(
    "Independent validation detects missing physical outputs",
    "[partition_manager][publication]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 1});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    manager.write(

        destination(
            final, "A", OutputFormat::Cram
        ),

        make_bundle("A:1")
    );

    manager.finalize();

    fs::remove(
        manager.staging_directory() / "A.cram"
    );

    CHECK_THROWS(manager.validate_outputs());
}
