#include <catch2/catch_test_macros.hpp>

#include "unidex/alignment_reader.hpp"
#include "unidex/input_preflight.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace {

namespace fs = std::filesystem;

class AlignmentFixture {

public:

    AlignmentFixture()
    {
        std::string pattern =
            (fs::temp_directory_path()
                / "unidex-alignment-XXXXXX").string();

        char* directory =
            ::mkdtemp(pattern.data());

        if (!directory) {

            throw std::runtime_error(
                "Cannot create alignment test directory"
            );
        }

        root = directory;

        input = root / "test.sam";

        std::ofstream output(input);

        output
            << "@HD\tVN:1.6\tSO:unsorted\n"
            << "@RG\tID:Z0018\tSM:test\n"
            << "read1\t4\t*\t0\t0\t*\t*\t0\t0\t"
            << "ACGTN\tIIIII\tRG:Z:Z0018\n"
            << "read2\t4\t*\t0\t0\t*\t*\t0\t0\t"
            << "TGCA\t!+5?\n"
            << "read3\t4\t*\t0\t0\t*\t*\t0\t0\t"
            << "AAAA\t*\tRG:Z:Z0018\n";

        if (!output) {

            throw std::runtime_error(
                "Cannot create synthetic SAM"
            );
        }
    }

    ~AlignmentFixture()
    {
        std::error_code error;
        fs::remove_all(root, error);
    }

    fs::path root;
    fs::path input;
};

}  // anonymous namespace


TEST_CASE(
    "Alignment reader preserves sequence and identity",
    "[alignment][input]"
)
{
    AlignmentFixture temp;

    unidex::AlignmentReader reader(temp.input);

    unidex::SequencingRecord record;

    REQUIRE(reader.next(record));

    REQUIRE(record.ordinal == 1);

    REQUIRE(record.name == "read1");

    REQUIRE(record.sequence == "ACGTN");

    REQUIRE(record.alignment_flags == 4);

    REQUIRE(record.read_group.has_value());

    REQUIRE(record.read_group.value() == "Z0018");

    REQUIRE(record.qualities.has_value());

    REQUIRE(record.qualities->size() == 5);

    REQUIRE(record.qualities->at(0) == 40);
}


TEST_CASE(
    "Alignment reader resets missing metadata",
    "[alignment][input]"
)
{
    AlignmentFixture temp;

    unidex::AlignmentReader reader(temp.input);

    unidex::SequencingRecord record;

    REQUIRE(reader.next(record));

    REQUIRE(record.read_group.has_value());

    REQUIRE(reader.next(record));

    REQUIRE(record.name == "read2");

    REQUIRE(record.ordinal == 2);

    REQUIRE_FALSE(record.read_group.has_value());

    REQUIRE(record.sequence == "TGCA");

    REQUIRE(record.qualities.has_value());

    REQUIRE(record.qualities->at(0) == 0);
    REQUIRE(record.qualities->at(1) == 10);
    REQUIRE(record.qualities->at(2) == 20);
    REQUIRE(record.qualities->at(3) == 30);
}


TEST_CASE(
    "Alignment reader supports missing base qualities",
    "[alignment][input]"
)
{
    AlignmentFixture temp;

    unidex::AlignmentReader reader(temp.input);

    unidex::SequencingRecord record;

    REQUIRE(reader.next(record));
    REQUIRE(reader.next(record));
    REQUIRE(reader.next(record));

    REQUIRE(record.name == "read3");

    REQUIRE(record.sequence == "AAAA");

    REQUIRE_FALSE(record.qualities.has_value());

    REQUIRE(record.read_group.value() == "Z0018");

    REQUIRE_FALSE(reader.next(record));

    REQUIRE(reader.records_read() == 3);
}


TEST_CASE(
    "Alignment reader rejects missing input",
    "[alignment][input]"
)
{
    AlignmentFixture temp;

    REQUIRE_THROWS(
        unidex::AlignmentReader(
            temp.root / "missing.cram"
        )
    );
}


TEST_CASE(
    "Alignment reader rejects invalid thread counts",
    "[alignment][input]"
)
{
    AlignmentFixture temp;

    unidex::AlignmentReaderOptions options;

    options.threads = 0;

    REQUIRE_THROWS(
        unidex::AlignmentReader(
            temp.input,
            options
        )
    );
}


TEST_CASE(
    "Alignment header read groups are available",
    "[alignment][input]"
)
{
    AlignmentFixture temp;

    unidex::AlignmentReader reader(temp.input);

    const auto groups =
        reader.header_read_groups();

    REQUIRE(groups.size() == 1);

    REQUIRE(groups.front() == "Z0018");

    REQUIRE(reader.records_read() == 0);
}


TEST_CASE(
    "Alignment preflight validates eligible records",
    "[alignment][input][preflight]"
)
{
    AlignmentFixture temp;

    int mapped_flag = 2048;

    bool include_supplementary = false;

    bool expected_pass = true;

    SECTION("Excluded mapped supplementary record") {

        mapped_flag = 2048;
    }

    SECTION("Excluded mapped secondary record") {

        mapped_flag = 256;
    }

    SECTION("Mapped primary record remains fatal") {

        mapped_flag = 0;

        expected_pass = false;
    }

    SECTION("Included mapped supplementary record is fatal") {

        mapped_flag = 2048;

        include_supplementary = true;

        expected_pass = false;
    }

    {
        std::ofstream output(temp.input);

        output
            << "@HD\tVN:1.6\tSO:unsorted\n"
            << "@SQ\tSN:chr1\tLN:1000\n"
            << "@RG\tID:Z0018\tSM:test\n"

            << "unaligned\t4\t*\t0\t0\t*\t*\t0\t0\t"
            << "ACGT\tIIII\tRG:Z:Z0018\n"

            << "mapped\t"
            << mapped_flag
            << "\tchr1\t1\t60\t4M\t*\t0\t0\t"
            << "ACGT\tIIII\tRG:Z:Z0018\n";
    }

    unidex::MergedRun run;

    run.name = "alignment_policy_test";

    run.installation_root = temp.root;

    unidex::MergedMode mode;

    mode.name = "test";

    mode.configuration = {

        {"input", {

            {"layout", "single_end"},

            {"alignment", {

                {"require_unaligned", true},

                {"include_secondary", false},

                {"include_supplementary",
                    include_supplementary}
            }}
        }}
    };

    run.modes.push_back(mode);

    unidex::InputManifest manifest;

    manifest.run = run.name;

    manifest.format = "sam";

    unidex::InputGroup group;

    group.id = "test_alignment";

    group.files.push_back({

        {
            "R1",
            temp.input,
            unidex::InputRecordFormat::Alignment
        },

        fs::file_size(temp.input)
    });

    manifest.groups.push_back(group);

    unidex::InputPreflightOptions options;

    options.records_per_group = 10;

    options.workers = 1;

    const auto report =
        unidex::preflight_input(
            run,
            manifest,
            options
        );

    INFO(report.dump(2));

    REQUIRE(
        report["passed"].get<bool>()
        == expected_pass
    );

    const auto& result = report["groups"][0];

    // Raw statistics always retain both records.

    REQUIRE(
        result["streams"]["R1"]["records"] == 2
    );

    REQUIRE(
        result["streams"]["R1"]["mapped_records"] == 1
    );

    if (expected_pass) {

        REQUIRE(
            result["alignment_filtered_records"] == 1
        );

        REQUIRE(
            result["eligible_streams"]["R1"]
                ["mapped_records"] == 0
        );

    } else {

        REQUIRE(
            result["eligible_streams"]["R1"]
                ["mapped_records"] == 1
        );
    }
}

TEST_CASE("Alignment reader captures selected native auxiliary tags", "[alignment][p12]")
{
    AlignmentFixture temp;
    {
        std::ofstream out(temp.input);
        out << "@HD\tVN:1.6\tSO:unsorted\n"
            << "first\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRX:Z:ACGT\tZZ:i:123456\tXY:B:i,1,-2,3\n"
            << "second\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n";
    }
    unidex::AlignmentReaderOptions options;
    options.retain_input_tags.tags = {"RX", "XY"};
    unidex::AlignmentReader reader(temp.input, options);
    unidex::SequencingRecord record;
    REQUIRE(reader.next(record));
    REQUIRE(record.inherited_tags);
    REQUIRE(record.inherited_tags->size() == 2);
    CHECK(record.inherited_tags->at(0).name == "RX");
    CHECK(record.inherited_tags->at(0).typed_payload == std::string("ZACGT\0", 6));
    CHECK(record.inherited_tags->at(1).name == "XY");
    CHECK(record.inherited_tags->at(1).typed_payload.front() == 'B');
    REQUIRE(reader.next(record));
    CHECK_FALSE(record.inherited_tags);
}
