#include <catch2/catch_test_macros.hpp>

#include "unidex/alignment_reader.hpp"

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
