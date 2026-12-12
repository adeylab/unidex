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

    // Finalization alone must not permit publication.
    CHECK_THROWS(manager.publish());

    CHECK_FALSE(manager.published());
    CHECK_FALSE(manager.failed());
    CHECK_FALSE(fs::exists(final));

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

    CHECK_THROWS(manager.validate_outputs());

    CHECK_NOTHROW(manager.publish());

    const auto summary = manager.summary();

    CHECK(summary.at("published") == true);

    CHECK(summary.at("validated") == true);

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

    manager.validate_outputs();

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

    manager.validate_outputs();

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

    CHECK(manager.failed());

    CHECK_FALSE(manager.published());

    CHECK_THROWS(manager.publish());

    CHECK_FALSE(fs::exists(final));
}


TEST_CASE(
    "Reserved directory publication installs validated outputs",
    "[partition_manager][publication][nfs]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({
        final,
        2,
        true
    });

    CHECK(
        std::string(manager.publication_backend_name())
        == "reserved_directory_hardlinks"
    );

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

    const auto staging =
        manager.staging_directory();

    manager.finalize();

    CHECK_THROWS(manager.publish());

    CHECK_FALSE(fs::exists(final));

    manager.validate_outputs();

    manager.publish();

    REQUIRE(manager.published());

    CHECK(fs::exists(final / "A.cram"));

    CHECK(fs::exists(
        final / "_unidex_output_manifest.json"
    ));

    CHECK_FALSE(fs::exists(staging));

    CHECK(
        manager.summary().at("validated") == true
    );
}


TEST_CASE(
    "Reserved directory publication protects existing destinations",
    "[partition_manager][publication][nfs]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({
        final,
        2,
        true
    });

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

    manager.validate_outputs();

    fs::create_directory(final);

    CHECK_THROWS(manager.publish());

    CHECK_FALSE(manager.published());

    CHECK(manager.failed());

    CHECK(fs::is_empty(final));

    CHECK(fs::exists(
        manager.staging_directory() / "A.cram"
    ));
}


TEST_CASE(
    "Reserved directory publication rejects failed validation",
    "[partition_manager][publication][nfs]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({
        final,
        2,
        true
    });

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

    CHECK(manager.failed());

    CHECK_THROWS(manager.publish());

    CHECK_FALSE(fs::exists(final));
}


TEST_CASE(
    "Retirement releases output capacity without losing counts",
    "[partition_manager][retirement]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 1});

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

    manager.write(a, make_bundle("A:2"));

    REQUIRE(manager.open_files() == 1);

    manager.retire(a.identity);

    CHECK(manager.open_files() == 0);

    CHECK(manager.retired_partition_count() == 1);

    // Repeated retirement is harmless.

    manager.retire(a.identity);

    CHECK(manager.retired_partition_count() == 1);

    manager.write(b, make_bundle("B:1"));

    CHECK(manager.open_files() == 1);

    CHECK(manager.peak_open_files() == 1);

    manager.retire(b.identity);

    CHECK(manager.open_files() == 0);

    CHECK(manager.partition_count() == 2);

    CHECK(manager.retired_partition_count() == 2);

    manager.finalize();

    manager.validate_outputs();

    manager.publish();

    CHECK(manager.published());

    CHECK(fs::exists(final / "A.cram"));

    CHECK(fs::exists(final / "B.cram"));

    const auto summary = manager.summary();

    CHECK(summary.at("bundles_written") == 3);

    CHECK(summary.at("records_written") == 3);

    CHECK(summary.at("peak_open_files") == 1);

    CHECK(summary.at("retired_partition_count") == 2);

    for (const auto& partition : summary.at("partitions")) {

        CHECK(partition.at("writer_closed") == true);

        CHECK(partition.at("retired") == true);
    }
}


TEST_CASE(
    "Writing to a retired partition permanently fails execution",
    "[partition_manager][retirement]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManager manager({final, 1});

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    const auto a = destination(
        final, "A", OutputFormat::Cram
    );

    manager.write(a, make_bundle("A:1"));

    manager.retire(a.identity);

    CHECK_THROWS(
        manager.write(a, make_bundle("A:2"))
    );

    CHECK(manager.failed());

    CHECK_THROWS(manager.finalize());

    CHECK_THROWS(manager.publish());

    CHECK_FALSE(fs::exists(final));
}


TEST_CASE(
    "Interleaved partitions can retire independently",
    "[partition_manager][retirement]"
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

    const auto c = destination(
        final, "C", OutputFormat::Cram
    );

    manager.write(a, make_bundle("A:1"));

    manager.write(b, make_bundle("B:1"));

    manager.write(a, make_bundle("A:2"));

    REQUIRE(manager.open_files() == 2);

    manager.retire(a.identity);

    REQUIRE(manager.open_files() == 1);

    manager.write(c, make_bundle("C:1"));

    manager.write(b, make_bundle("B:2"));

    manager.retire(b.identity);

    manager.write(c, make_bundle("C:2"));

    manager.retire(c.identity);

    CHECK(manager.open_files() == 0);

    CHECK(manager.peak_open_files() == 2);

    CHECK(manager.retired_partition_count() == 3);

    manager.finalize();

    manager.validate_outputs();

    manager.publish();

    const auto summary = manager.summary();

    CHECK(summary.at("records_written") == 6);

    CHECK(summary.at("partition_count") == 3);

    CHECK(summary.at("published") == true);
}


TEST_CASE(
    "Finalization handles retired and active partitions together",
    "[partition_manager][retirement]"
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

    manager.retire(a.identity);

    manager.write(b, make_bundle("B:1"));

    manager.finalize();

    CHECK(manager.open_files() == 0);

    CHECK(manager.retired_partition_count() == 1);

    manager.validate_outputs();

    manager.publish();

    CHECK(manager.summary().at("records_written") == 2);

    CHECK(manager.published());
}


TEST_CASE(
    "Partition manager protects internal filenames",
    "[partition_manager][publication]"
)
{
    for (const auto* name : {
        "_unidex_output_manifest.json",
        "_unidex_execution_summary.json",
        "_unidex_cell_counts.json",
        "_unidex_reserved.cram"
    }) {

        TempDirectory temp;

        const auto final = temp.path / "output";

        PartitionManager manager({final, 1});

        manager.register_mode(
            "test_mode",
            settings(OutputFormat::Cram)
        );

        auto dest = destination(
            final, "A", OutputFormat::Cram
        );

        dest.files = {final / name};

        CHECK_THROWS(
            manager.write(
                dest,
                make_bundle("A:1")
            )
        );

        CHECK(manager.failed());

        CHECK(manager.open_files() == 0);

        CHECK_FALSE(fs::exists(final));
    }
}


TEST_CASE(
    "Buffered partitions preserve molecular records",
    "[partition_manager][buffered_spool]"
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

            const std::size_t budget =
                paired && format == OutputFormat::Fastq
                ? 2 : 1;

            PartitionManagerOptions options;

            options.output_directory = final;

            options.maximum_open_files = budget;

            options.writer_strategy =
                WriterManagementStrategy::BufferedSpool;

            options.buffer_memory_bytes = 2048;

            options.partition_buffer_bytes = 512;

            PartitionManager manager(options);

            manager.register_mode(
                "test_mode",
                settings(format, paired)
            );

            const auto stage =
                manager.staging_directory();

            const auto spool_dir =
                stage / "_unidex_spool";

            REQUIRE(fs::is_directory(spool_dir));

            // Ten heavily interleaved partitions.
            // The file budget permits only one active
            // physical output partition.

            for (unsigned i = 0; i < 200; ++i) {

                const auto key =
                    "P" + std::to_string(i % 10);

                const auto dest =
                    destination(
                        final, key, format, paired
                    );

                manager.write(
                    dest,
                    make_bundle(
                        key + ":"
                        + std::to_string(i / 10 + 1),
                        paired
                    )
                );

                CHECK(manager.open_files() == 0);
            }

            CHECK(manager.partition_count() == 10);

            CHECK(
                manager.summary().at("spool")
                    .at("pressure_flush_count")
                    .get<unsigned>() > 0
            );

            manager.finalize();

            CHECK(manager.open_files() == 0);

            CHECK(manager.peak_open_files() == budget);

            CHECK_FALSE(fs::exists(spool_dir));

            manager.validate_outputs();

            manager.publish();

            REQUIRE(manager.published());

            const auto report = manager.summary();

            CHECK(report.at("bundles_written") == 200);

            CHECK(
                report.at("records_written")
                == (paired ? 400 : 200)
            );

            CHECK(
                report.at("spool")
                    .at("released_partitions")
                == 10
            );

            CHECK(
                report.at("spool")
                    .at("peak_buffered_bytes")
                    .get<std::size_t>() <= 2048
            );

            CHECK(
                report.at("spool")
                    .at("disk_bytes_written")
                == report.at("spool")
                    .at("disk_bytes_read")
            );

            for (unsigned p = 0; p < 10; ++p) {

                const auto key =
                    "P" + std::to_string(p);

                const auto dest =
                    destination(
                        final, key, format, paired
                    );

                if (format == OutputFormat::Fastq) {

                    FastqReader first(dest.files.at(0));

                    SequencingRecord record;

                    for (
                        unsigned i = 1;
                        i <= 20;
                        ++i
                    ) {

                        REQUIRE(first.next(record));

                        CHECK(
                            record.name
                            == key + ":"
                                + std::to_string(i)
                        );

                        CHECK(
                            record.sequence
                            == "ACGTACGT"
                        );
                    }

                    CHECK_FALSE(first.next(record));

                    if (paired) {

                        FastqReader second(
                            dest.files.at(1)
                        );

                        for (
                            unsigned i = 1;
                            i <= 20;
                            ++i
                        ) {

                            REQUIRE(
                                second.next(record)
                            );

                            CHECK(
                                record.name
                                == key + ":"
                                    + std::to_string(i)
                            );

                            CHECK(
                                record.sequence
                                == "TTGGCCAA"
                            );
                        }

                        CHECK_FALSE(
                            second.next(record)
                        );
                    }

                } else {

                    AlignmentReader reader(
                        dest.files.at(0)
                    );

                    SequencingRecord record;

                    for (
                        unsigned i = 1;
                        i <= 20;
                        ++i
                    ) {

                        REQUIRE(reader.next(record));

                        CHECK(
                            record.name
                            == key + ":"
                                + std::to_string(i)
                        );

                        CHECK(
                            record.sequence
                            == "ACGTACGT"
                        );

                        CHECK(
                            record.alignment_flags
                            == (paired ? 77 : 4)
                        );

                        if (paired) {

                            REQUIRE(reader.next(record));

                            CHECK(
                                record.name
                                == key + ":"
                                    + std::to_string(i)
                            );

                            CHECK(
                                record.sequence
                                == "TTGGCCAA"
                            );

                            CHECK(
                                record.alignment_flags
                                == 141
                            );
                        }
                    }

                    CHECK_FALSE(reader.next(record));
                }
            }
        }
    }
}


TEST_CASE(
    "Buffered partitions support early retirement",
    "[partition_manager][buffered_spool][retirement]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManagerOptions options;

    options.output_directory = final;

    options.maximum_open_files = 1;

    options.writer_strategy =
        WriterManagementStrategy::BufferedSpool;

    options.buffer_memory_bytes = 4096;

    options.partition_buffer_bytes = 1024;

    PartitionManager manager(options);

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    const auto a =
        destination(final, "A", OutputFormat::Cram);

    const auto b =
        destination(final, "B", OutputFormat::Cram);

    for (unsigned i = 0; i < 20; ++i) {

        manager.write(
            a,
            make_bundle(
                "A:" + std::to_string(i+1)
            )
        );

        manager.write(
            b,
            make_bundle(
                "B:" + std::to_string(i+1)
            )
        );
    }

    manager.retire(a.identity);

    CHECK(manager.open_files() == 0);

    CHECK(manager.retired_partition_count() == 1);

    CHECK(
        manager.summary().at("spool")
            .at("released_partitions")
        == 1
    );

    CHECK(
        fs::exists(
            manager.staging_directory() / "A.cram"
        )
    );

    CHECK_FALSE(
        fs::exists(
            manager.staging_directory() / "B.cram"
        )
    );

    for (unsigned i = 20; i < 40; ++i) {

        manager.write(
            b,
            make_bundle(
                "B:" + std::to_string(i+1)
            )
        );
    }

    manager.retire(b.identity);

    CHECK(manager.open_files() == 0);

    CHECK(manager.retired_partition_count() == 2);

    manager.finalize();

    manager.validate_outputs();

    manager.publish();

    CHECK(manager.published());

    CHECK(
        manager.summary().at("bundles_written")
        == 60
    );

    CHECK(manager.peak_open_files() == 1);
}


TEST_CASE(
    "Buffered partitions replay directly from memory",
    "[partition_manager][buffered_spool]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManagerOptions options;

    options.output_directory = final;

    options.maximum_open_files = 2;

    options.writer_strategy =
        WriterManagementStrategy::BufferedSpool;

    options.buffer_memory_bytes = 65536;

    options.partition_buffer_bytes = 16384;

    PartitionManager manager(options);

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Fastq, true)
    );

    for (unsigned i = 0; i < 50; ++i) {

        const auto key =
            "P" + std::to_string(i % 5);

        manager.write(
            destination(
                final,
                key,
                OutputFormat::Fastq,
                true
            ),
            make_bundle(
                key + ":" + std::to_string(i/5+1),
                true
            )
        );
    }

    manager.finalize();

    manager.validate_outputs();

    manager.publish();

    const auto report = manager.summary();

    CHECK(
        report.at("spool").at("disk_bytes_written")
        == 0
    );

    CHECK(
        report.at("spool").at("disk_bytes_read")
        == 0
    );

    CHECK(
        report.at("spool").at("memory_only_partitions")
        == 5
    );

    CHECK(
        report.at("spool").at("buffered_bytes")
        == 0
    );

    CHECK(manager.peak_open_files() == 2);

    CHECK(report.at("bundles_written") == 50);
}


TEST_CASE(
    "Buffered output enforces minimum physical file budget",
    "[partition_manager][buffered_spool]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManagerOptions options;

    options.output_directory = final;

    options.maximum_open_files = 1;

    options.writer_strategy =
        WriterManagementStrategy::BufferedSpool;

    PartitionManager manager(options);

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Fastq, true)
    );

    CHECK_THROWS(
        manager.write(
            destination(
                final,
                "A",
                OutputFormat::Fastq,
                true
            ),
            make_bundle("A:1", true)
        )
    );

    CHECK(manager.failed());

    CHECK_THROWS(manager.finalize());

    CHECK_THROWS(manager.publish());

    CHECK_FALSE(fs::exists(final));
}


TEST_CASE(
    "Buffered output retains corrupt spools on failure",
    "[partition_manager][buffered_spool][publication]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManagerOptions options;

    options.output_directory = final;

    options.maximum_open_files = 1;

    options.writer_strategy =
        WriterManagementStrategy::BufferedSpool;

    options.buffer_memory_bytes = 1024;

    options.partition_buffer_bytes = 64;

    PartitionManager manager(options);

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    manager.write(
        destination(
            final,
            "A",
            OutputFormat::Cram
        ),
        make_bundle("A:1")
    );

    const auto spool_file =
        manager.staging_directory()
        / "_unidex_spool"
        / "partition_1.spool";

    REQUIRE(fs::exists(spool_file));

    const auto size = fs::file_size(spool_file);

    REQUIRE(size > 1);

    fs::resize_file(spool_file, size - 1);

    CHECK_THROWS(manager.finalize());

    CHECK(manager.failed());

    CHECK_THROWS(manager.publish());

    CHECK_FALSE(fs::exists(final));

    CHECK(fs::exists(spool_file));
}


TEST_CASE(
    "Buffered partitions preserve filename ownership",
    "[partition_manager][buffered_spool]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManagerOptions options;

    options.output_directory = final;

    options.maximum_open_files = 1;

    options.writer_strategy =
        WriterManagementStrategy::BufferedSpool;

    PartitionManager manager(options);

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
    "Buffered output rejects writes after partition retirement",
    "[partition_manager][buffered_spool][retirement]"
)
{
    TempDirectory temp;

    const auto final = temp.path / "output";

    PartitionManagerOptions options;

    options.output_directory = final;

    options.maximum_open_files = 1;

    options.writer_strategy =
        WriterManagementStrategy::BufferedSpool;

    PartitionManager manager(options);

    manager.register_mode(
        "test_mode",
        settings(OutputFormat::Cram)
    );

    const auto dest = destination(
        final, "A", OutputFormat::Cram
    );

    manager.write(dest, make_bundle("A:1"));

    manager.retire(dest.identity);

    CHECK_THROWS(
        manager.write(dest, make_bundle("A:2"))
    );

    CHECK(manager.failed());

    CHECK_THROWS(manager.publish());

    CHECK_FALSE(fs::exists(final));
}


TEST_CASE(
    "Empty buffered output runs can be published",
    "[partition_manager][buffered_spool][publication]"
)
{
    TempDirectory temp;

    PartitionManagerOptions options;

    options.output_directory =
        temp.path / "output";

    options.writer_strategy =
        WriterManagementStrategy::BufferedSpool;

    PartitionManager manager(options);

    manager.finalize();

    manager.validate_outputs();

    manager.publish();

    const auto report = manager.summary();

    CHECK(manager.published());

    CHECK(report.at("partition_count") == 0);

    CHECK(report.at("records_written") == 0);

    CHECK(report.at("spool").at("finished") == true);
}
