#include "unidex/physical_group_batch_reader.hpp"
#include "unidex/sequencing_batch_pool.hpp"

#include <catch2/catch_test_macros.hpp>

#include <htslib/thread_pool.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <future>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace unidex;

namespace {

namespace fs = std::filesystem;

struct BatchInputFixture {

    fs::path root;

    BatchInputFixture()
    {
        auto pattern =
            (
                fs::temp_directory_path()
                / "unidex-batch-input-XXXXXX"
            ).string();

        const auto directory =
            ::mkdtemp(pattern.data());

        if (!directory)
            throw std::runtime_error(
                "Cannot create batch input fixture"
            );

        root = directory;
    }

    ~BatchInputFixture()
    {
        std::error_code error;

        fs::remove_all(root, error);
    }

    fs::path fastq(
        const std::string& filename,
        std::size_t count,
        const std::string& suffix = "",
        std::size_t mismatch_at = 0
    )
    {
        auto path = root / filename;

        std::ofstream output(path);

        for (std::size_t i = 1; i <= count; ++i) {

            output
                << "@"
                << (
                    i == mismatch_at
                    ? "mismatch"
                    : "cluster"
                   )
                << i
                << suffix
                << " comment\n"
                << "ACGTNACGT\n"
                << "+\n"
                << "IIIIIIIII\n";
        }

        if (!output)
            throw std::runtime_error(
                "Cannot write FASTQ fixture"
            );

        return path;
    }

    fs::path sam()
    {
        auto path = root / "input.sam";

        std::ofstream output(path);

        output
            << "@HD\tVN:1.6\tSO:unsorted\n"
            << "@RG\tID:Z0001\tSM:test\n"
            << "read1/1\t4\t*\t0\t0\t*\t*\t0\t0\t"
            << "ACGTN\tIIIII\tRG:Z:Z0001\n"
            << "read2\t4\t*\t0\t0\t*\t*\t0\t0\t"
            << "TGCA\t!+5?\n"
            << "read3\t4\t*\t0\t0\t*\t*\t0\t0\t"
            << "AAAA\t*\tRG:Z:Z0001\n";

        if (!output)
            throw std::runtime_error(
                "Cannot write alignment fixture"
            );

        return path;
    }
};


void compare_record(
    const SequencingRecord& a,
    const SequencingRecord& b
)
{
    REQUIRE(a.ordinal == b.ordinal);
    REQUIRE(a.name == b.name);
    REQUIRE(a.header_comment == b.header_comment);
    REQUIRE(a.sequence == b.sequence);
    REQUIRE(a.qualities == b.qualities);
    REQUIRE(a.read_group == b.read_group);
    REQUIRE(a.alignment_flags == b.alignment_flags);
}


GroupBatchResult parallel_fill(
    PhysicalGroupBatchReader& reader,
    SequencingBatch& batch,
    std::uint64_t global
)
{
    if (!reader.begin_batch(batch, global)) {

        return {
            0,
            reader.completion()
        };
    }

    std::vector<std::future<StreamFillResult>>
        futures;

    for (
        StreamId stream = 0;
        stream < reader.layout()->size();
        ++stream
    ) {

        futures.push_back(
            std::async(
                std::launch::async,
                [&, stream]() {

                    return reader.fill_stream(
                        stream,
                        batch
                    );
                }
            )
        );
    }

    // Join every task even when one fails.

    std::exception_ptr error;

    for (auto& future : futures) {

        try {

            future.get();

        } catch (...) {

            if (!error)
                error = std::current_exception();
        }
    }

    if (error) {

        reader.fail();

        std::rethrow_exception(error);
    }

    return reader.finish_batch(batch);
}

} // anonymous namespace


TEST_CASE(
    "Batch reader reproduces synchronized FASTQ records",
    "[batch_reader][input][differential]"
)
{
    BatchInputFixture fixture;

    std::vector<InputStreamSpec> specs{
        {
            "genomicA",
            fixture.fastq("r1.fq", 37, "/1")
        },
        {
            "genomicB",
            fixture.fastq("r2.fq", 37, "/2")
        },
        {
            "indexA",
            fixture.fastq("i1.fq", 37)
        },
        {
            "indexB",
            fixture.fastq("i2.fq", 37)
        }
    };

    std::uint64_t limit = 0;

    bool parallel = false;

    SECTION("Synchronous uncapped") {}

    SECTION("Parallel uncapped") {
        parallel = true;
    }

    SECTION("Parallel capped within a batch") {
        parallel = true;
        limit = 23;
    }

    SECTION("Parallel capped at a batch boundary") {
        parallel = true;
        limit = 16;
    }

    SECTION("Limit equals input length") {
        limit = 37;
    }

    BundleReader reference(specs);

    PhysicalGroupBatchReader reader(
        specs, 2, {}, limit
    );

    SequencingBatchPool pool(
        reader.layout(), 8, 2
    );

    std::uint64_t observed = 0;

    std::uint64_t batch_ordinal = 0;

    while (true) {

        auto lease = pool.acquire();

        REQUIRE(lease.has_value());

        auto& batch = **lease;

        auto result = parallel

            ? parallel_fill(
                reader,
                batch,
                observed + 1001
              )

            : reader.next(
                batch,
                observed + 1001
              );

        if (!result.records)
            break;

        REQUIRE(batch.sealed());

        REQUIRE(
            batch.position().batch_ordinal
            == batch_ordinal++
        );

        REQUIRE(
            batch.position().input_group_index == 2
        );

        for (
            std::size_t i = 0;
            i < batch.size();
            ++i
        ) {

            SequencingBundle expected;

            REQUIRE(reference.next(expected));

            const auto view = batch.view(i);

            REQUIRE(view.identity() == expected.identity);

            REQUIRE(
                view.group_ordinal()
                == expected.ordinal
            );

            REQUIRE(
                view.global_ordinal().value()
                == expected.ordinal + 1000
            );

            for (
                StreamId id = 0;
                id < view.layout().size();
                ++id
            ) {

                compare_record(
                    view.record(id),
                    expected.streams.at(
                        view.layout().name(id)
                    )
                );
            }

            ++observed;
        }

        if (
            result.completion
            != GroupReadCompletion::Reading
        ) {
            break;
        }
    }

    REQUIRE(
        observed == (limit ? limit : 37)
    );

    REQUIRE(reader.bundles_read() == observed);

    if (limit) {

        REQUIRE(
            reader.completion()
            == GroupReadCompletion::LimitReached
        );

    } else {

        REQUIRE(
            reader.completion()
            == GroupReadCompletion::Eof
        );
    }
}


TEST_CASE(
    "Batch reader rejects FASTQ synchronization defects",
    "[batch_reader][input]"
)
{
    BatchInputFixture fixture;

    std::size_t second_count = 20;

    std::size_t mismatch = 0;

    SECTION("Unequal stream counts") {

        second_count = 18;
    }

    SECTION("Mismatched read identity") {

        mismatch = 13;
    }

    std::vector<InputStreamSpec> specs{
        {
            "R1",
            fixture.fastq("r1.fq", 20)
        },
        {
            "R2",
            fixture.fastq(
                "r2.fq",
                second_count,
                "",
                mismatch
            )
        }
    };

    PhysicalGroupBatchReader reader(specs, 0);

    SequencingBatch batch(
        reader.layout(), 8
    );

    REQUIRE(
        parallel_fill(reader, batch, 1).records
        == 8
    );

    REQUIRE_THROWS([&]() {

        while (
            parallel_fill(
                reader,
                batch,
                reader.bundles_read() + 1
            ).records
        ) {}
    }());

    REQUIRE(
        reader.completion()
        == GroupReadCompletion::Failed
    );
}


TEST_CASE(
    "Batch reader preserves configurable identity handling",
    "[batch_reader][input]"
)
{
    BatchInputFixture fixture;

    std::vector<InputStreamSpec> specs{
        {
            "R1",
            fixture.fastq("r1.fq", 4, "/1")
        },
        {
            "R2",
            fixture.fastq("r2.fq", 4, "/2")
        }
    };

    BundleReaderOptions options;

    options.strip_mate_suffix = false;

    SECTION("Strict names reject unequal suffixes") {

        PhysicalGroupBatchReader reader(
            specs, 0, options
        );

        SequencingBatch batch(
            reader.layout(), 4
        );

        REQUIRE_THROWS(reader.next(batch));
    }

    SECTION("Name validation disabled") {

        options.validate_read_names = false;

        PhysicalGroupBatchReader reader(
            specs, 0, options
        );

        SequencingBatch batch(
            reader.layout(), 4
        );

        REQUIRE(reader.next(batch).records == 4);

        REQUIRE(batch.identity(0) == "cluster1/1");
    }
}


TEST_CASE(
    "Batch alignment reader preserves physical metadata",
    "[batch_reader][alignment][differential]"
)
{
    BatchInputFixture fixture;

    std::vector<InputStreamSpec> specs{
        {
            "custom_alignment",
            fixture.sam(),
            InputRecordFormat::Alignment
        }
    };

    BundleReader reference(specs);

    PhysicalGroupBatchReader reader(specs, 0);

    // Capacity one forces reuse of the same physical
    // record slot across present and missing metadata.

    SequencingBatchPool pool(
        reader.layout(), 1, 1
    );

    std::size_t records = 0;

    while (true) {

        auto lease = pool.acquire();

        REQUIRE(lease.has_value());

        auto result = reader.next(**lease);

        if (!result.records)
            break;

        SequencingBundle expected;

        REQUIRE(reference.next(expected));

        const auto view = (*lease)->view(0);

        REQUIRE(view.identity() == expected.identity);

        compare_record(
            view.record(0),
            expected.streams.at("custom_alignment")
        );

        if (records == 0) {

            REQUIRE(view.identity() == "read1/1");
        }

        ++records;
    }

    REQUIRE(records == 3);

    REQUIRE(
        reader.completion()
        == GroupReadCompletion::Eof
    );
}


TEST_CASE(
    "Physical group batch reader validates input layout",
    "[batch_reader][input]"
)
{
    BatchInputFixture fixture;

    auto file = fixture.fastq("r1.fq", 3);

    REQUIRE_THROWS(
        PhysicalGroupBatchReader(
            {
                {"R1", file},
                {"R2", file}
            },
            0
        )
    );

    PhysicalGroupBatchReader reader(
        {{"R1", file}},
        0
    );

    auto wrong_layout =
        std::make_shared<const BatchStreamLayout>(
            std::vector<std::string>{"other"}
        );

    SequencingBatch wrong(wrong_layout, 4);

    REQUIRE_THROWS(reader.begin_batch(wrong));

    SequencingBatch correct(reader.layout(), 4);

    REQUIRE(reader.begin_batch(correct) == 4);

    REQUIRE_THROWS(reader.begin_batch(correct));

    REQUIRE_THROWS(reader.finish_batch(correct));

    REQUIRE(reader.fill_stream(0, correct).records == 3);

    REQUIRE_THROWS(reader.fill_stream(0, correct));

    REQUIRE(reader.finish_batch(correct).records == 3);
}


TEST_CASE(
    "Alignment reader rejects conflicting codec allocations",
    "[alignment][codec_pool]"
)
{
    BatchInputFixture fixture;

    auto path = fixture.sam();

    AlignmentReaderOptions options;

    options.codec_pool =
        std::shared_ptr<hts_tpool>(
            hts_tpool_init(2),
            hts_tpool_destroy
        );

    REQUIRE(options.codec_pool);

    SECTION("Independent threads and shared pool") {

        options.threads = 2;

        REQUIRE_THROWS(
            AlignmentReader(path, options)
        );
    }

    SECTION("Invalid queue capacity") {

        options.codec_queue_size = 0;

        REQUIRE_THROWS(
            AlignmentReader(path, options)
        );
    }
}
