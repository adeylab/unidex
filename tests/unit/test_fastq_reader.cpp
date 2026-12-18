#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>

#include "unidex/fastq_reader.hpp"
#include "unidex/sequencing_bundle.hpp"
#include "unidex/manifest_reader.hpp"

#include <zlib.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace {

namespace fs = std::filesystem;


class FastqFixture {

public:

    FastqFixture()
    {
        std::string pattern =
            (fs::temp_directory_path()
                / "unidex-fastq-XXXXXX").string();

        char* directory =
            ::mkdtemp(pattern.data());

        if (!directory) {
            throw std::runtime_error(
                "Cannot create temporary directory"
            );
        }

        root = directory;
    }

    ~FastqFixture()
    {
        std::error_code error;

        fs::remove_all(root, error);
    }

    fs::path write(
        const std::string& filename,
        const std::string& contents
    )
    {
        const auto path = root / filename;

        std::ofstream output(
            path,
            std::ios::binary
        );

        output << contents;

        if (!output) {
            throw std::runtime_error(
                "Cannot write synthetic FASTQ"
            );
        }

        return path;
    }

    fs::path write_gzip(
        const std::string& filename,
        const std::string& contents
    )
    {
        const auto path =
            root / filename;

        auto file =
            gzopen(path.c_str(), "wb");

        if (!file) {
            throw std::runtime_error(
                "Cannot create gzip fixture"
            );
        }

        const auto written = gzwrite(
            file,
            contents.data(),
            static_cast<unsigned int>(
                contents.size()
            )
        );

        const auto status =
            gzclose(file);

        if (
            written != static_cast<int>(
                contents.size()
            )
            || status != Z_OK
        ) {

            throw std::runtime_error(
                "Cannot write gzip fixture"
            );
        }

        return path;
    }

    fs::path root;
};


const std::string FASTQ_R1 =
    "@cluster1 1:N:0:ACGT\n"
    "acgtn\n"
    "+\n"
    "IIIII\n"
    "@cluster2 1:N:0:TGCA\n"
    "TGCA\n"
    "+\n"
    "!+5?\n";


const std::string FASTQ_R2 =
    "@cluster1 2:N:0:ACGT\n"
    "AAAA\n"
    "+\n"
    "IIII\n"
    "@cluster2 2:N:0:TGCA\n"
    "CCCC\n"
    "+\n"
    "IIII\n";


const std::string FASTQ_I1 =
    "@cluster1 3:N:0:ACGT\n"
    "GAACCGCG\n"
    "+\n"
    "IIIIIIII\n"
    "@cluster2 3:N:0:TGCA\n"
    "AGGTTATA\n"
    "+\n"
    "IIIIIIII\n";

}  // anonymous namespace


TEST_CASE(
    "FASTQ decoding supports plain and gzip input",
    "[fastq][input]"
)
{
    FastqFixture temp;

    fs::path input;

    SECTION("Plain FASTQ") {

        input = temp.write(
            "test.fastq",
            FASTQ_R1
        );
    }

    SECTION("Gzip FASTQ") {

        input = temp.write_gzip(
            "test.fastq.gz",
            FASTQ_R1
        );
    }

    unidex::FastqReader reader(input);

    unidex::SequencingRecord record;

    REQUIRE(reader.next(record));

    REQUIRE(record.ordinal == 1);

    REQUIRE(record.name == "cluster1");

    REQUIRE(record.header_comment == "1:N:0:ACGT");

    REQUIRE(record.sequence == "ACGTN");

    REQUIRE(record.qualities.has_value());

    REQUIRE(record.qualities->at(0) == 40);

    REQUIRE(reader.next(record));

    REQUIRE(record.ordinal == 2);

    REQUIRE(record.name == "cluster2");

    REQUIRE(record.sequence == "TGCA");

    REQUIRE(record.qualities->at(0) == 0);
    REQUIRE(record.qualities->at(1) == 10);
    REQUIRE(record.qualities->at(2) == 20);
    REQUIRE(record.qualities->at(3) == 30);

    REQUIRE_FALSE(reader.next(record));

    REQUIRE(reader.records_read() == 2);
}


TEST_CASE(
    "FASTQ supports CRLF and missing final newline",
    "[fastq][input]"
)
{
    FastqFixture temp;

    const auto path = temp.write(
        "test.fastq",
        "@read1\r\nACGT\r\n+read1\r\nIIII"
    );

    unidex::FastqReader reader(path);

    unidex::SequencingRecord record;

    REQUIRE(reader.next(record));

    REQUIRE(record.sequence == "ACGT");

    REQUIRE(record.qualities->size() == 4);

    REQUIRE_FALSE(reader.next(record));
}


TEST_CASE(
    "Malformed FASTQ records are rejected",
    "[fastq][input]"
)
{
    FastqFixture temp;

    std::string contents;

    SECTION("Missing header marker") {

        contents =
            "read1\nACGT\n+\nIIII\n";
    }

    SECTION("Truncated record") {

        contents =
            "@read1\nACGT\n+\n";
    }

    SECTION("Different sequence and quality lengths") {

        contents =
            "@read1\nACGT\n+\nIII\n";
    }

    SECTION("Invalid separator") {

        contents =
            "@read1\nACGT\n-\nIIII\n";
    }

    SECTION("Invalid nucleotide") {

        contents =
            "@read1\nACGX\n+\nIIII\n";
    }

    SECTION("Invalid quality character") {

        contents =
            "@read1\nACGT\n+\n III\n";
    }

    SECTION("Mismatched separator identifier") {

        contents =
            "@read1\nACGT\n+read2\nIIII\n";
    }

    unidex::FastqReader reader(
        temp.write("invalid.fastq", contents)
    );

    unidex::SequencingRecord record;

    REQUIRE_THROWS(reader.next(record));
}


TEST_CASE(
    "FASTQ reader detects truncated gzip streams",
    "[fastq][input]"
)
{
    FastqFixture temp;

    const auto path =
        temp.write_gzip(
            "truncated.fastq.gz",
            FASTQ_R1
        );

    fs::resize_file(
        path,
        fs::file_size(path) - 8
    );

    unidex::FastqReader reader(path);

    unidex::SequencingRecord record;

    REQUIRE_THROWS(
        [&]() {
            while (reader.next(record)) {}
        }()
    );
}


TEST_CASE(
    "FASTQ read identity normalization",
    "[fastq][bundle]"
)
{
    REQUIRE(
        unidex::normalize_read_identity("read1/1")
        == "read1"
    );

    REQUIRE(
        unidex::normalize_read_identity("read1/2")
        == "read1"
    );

    REQUIRE(
        unidex::normalize_read_identity("read1")
        == "read1"
    );

    REQUIRE(
        unidex::normalize_read_identity("read1/3")
        == "read1/3"
    );
}


TEST_CASE(
    "FASTQ streams synchronize into logical bundles",
    "[bundle][input]"
)
{
    FastqFixture temp;

    const auto r1 =
        temp.write_gzip(
            "R1.fastq.gz",
            FASTQ_R1
        );

    const auto r2 =
        temp.write_gzip(
            "R2.fastq.gz",
            FASTQ_R2
        );

    const auto i1 =
        temp.write_gzip(
            "I1.fastq.gz",
            FASTQ_I1
        );

    unidex::BundleReader reader({
        {"R1", r1},
        {"I1", i1},
        {"R2", r2}
    });

    unidex::SequencingBundle bundle;

    REQUIRE(reader.next(bundle));

    REQUIRE(bundle.ordinal == 1);

    REQUIRE(bundle.identity == "cluster1");

    REQUIRE(bundle.streams.size() == 3);

    REQUIRE(
        bundle.streams.at("R1").sequence
        == "ACGTN"
    );

    REQUIRE(
        bundle.streams.at("I1").sequence
        == "GAACCGCG"
    );

    REQUIRE(
        bundle.streams.at("R2").sequence
        == "AAAA"
    );

    REQUIRE(reader.next(bundle));

    REQUIRE(bundle.identity == "cluster2");

    REQUIRE(bundle.ordinal == 2);

    REQUIRE_FALSE(reader.next(bundle));

    REQUIRE(reader.bundles_read() == 2);
}


TEST_CASE(
    "Different mate suffixes remain synchronized",
    "[bundle][input]"
)
{
    FastqFixture temp;

    const auto r1 = temp.write(
        "R1.fastq",
        "@read1/1\nACGT\n+\nIIII\n"
    );

    const auto r2 = temp.write(
        "R2.fastq",
        "@read1/2\nTGCA\n+\nIIII\n"
    );

    unidex::BundleReader reader({
        {"R1", r1},
        {"R2", r2}
    });

    unidex::SequencingBundle bundle;

    REQUIRE(reader.next(bundle));

    REQUIRE(bundle.identity == "read1");

    REQUIRE(
        bundle.streams.at("R1").name
        == "read1/1"
    );

    REQUIRE(
        bundle.streams.at("R2").name
        == "read1/2"
    );
}


TEST_CASE(
    "Out-of-order reads are rejected",
    "[bundle][input]"
)
{
    FastqFixture temp;

    const auto r1 = temp.write(
        "R1.fastq",
        FASTQ_R1
    );

    const auto r2 = temp.write(
        "R2.fastq",
        "@cluster2\nAAAA\n+\nIIII\n"
    );

    unidex::BundleReader reader({
        {"R1", r1},
        {"R2", r2}
    });

    unidex::SequencingBundle bundle;

    REQUIRE_THROWS_WITH(
        reader.next(bundle),
        "Read synchronization failure at bundle 1: "
        "R1=cluster1, R2=cluster2"
    );
}


TEST_CASE(
    "Premature stream termination is rejected",
    "[bundle][input]"
)
{
    FastqFixture temp;

    const auto r1 = temp.write(
        "R1.fastq",
        FASTQ_R1
    );

    const auto r2 = temp.write(
        "R2.fastq",
        "@cluster1\nAAAA\n+\nIIII\n"
    );

    unidex::BundleReader reader({
        {"R1", r1},
        {"R2", r2}
    });

    unidex::SequencingBundle bundle;

    REQUIRE(reader.next(bundle));

    REQUIRE_THROWS(reader.next(bundle));
}


TEST_CASE(
    "Alignment input uses the same bundle interface",
    "[bundle][input]"
)
{
    FastqFixture temp;

    const auto sam = temp.write(
        "test.sam",
        "@HD\tVN:1.6\tSO:unsorted\n"
        "@RG\tID:Z0018\tSM:test\n"
        "read1\t4\t*\t0\t0\t*\t*\t0\t0\t"
        "ACGT\tIIII\tRG:Z:Z0018\n"
    );

    unidex::BundleReader reader({
        {
            "R1",
            sam,
            unidex::InputRecordFormat::Alignment
        }
    });

    unidex::SequencingBundle bundle;

    REQUIRE(reader.next(bundle));

    REQUIRE(bundle.identity == "read1");

    REQUIRE(bundle.streams.size() == 1);

    REQUIRE(
        bundle.streams.at("R1").sequence
        == "ACGT"
    );

    REQUIRE(
        bundle.streams.at("R1").read_group.value()
        == "Z0018"
    );

    REQUIRE_FALSE(reader.next(bundle));
}


TEST_CASE(
    "Manifest reader advances through ordered input groups",
    "[manifest][input]"
)
{
    FastqFixture temp;

    const auto first = temp.write(
        "first.fastq",
        "@first1\nACGT\n+\nIIII\n"
        "@first2\nTGCA\n+\nIIII\n"
    );

    const auto second = temp.write(
        "second.fastq",
        "@second1\nAAAA\n+\nIIII\n"
    );

    unidex::InputManifest manifest;

    unidex::InputGroup a;

    a.id = "L001_001";

    a.files.push_back({
        {"R1", first},
        fs::file_size(first)
    });

    unidex::InputGroup b;

    b.id = "L002_001";

    b.files.push_back({
        {"R1", second},
        fs::file_size(second)
    });

    manifest.groups = {a, b};

    unidex::ManifestReader reader(manifest);

    unidex::ManifestBundle output;

    REQUIRE(reader.next(output));

    REQUIRE(output.global_ordinal == 1);

    REQUIRE(output.group_ordinal == 1);

    REQUIRE(output.input_group_id == "L001_001");

    REQUIRE(output.bundle.identity == "first1");

    REQUIRE(reader.next(output));

    REQUIRE(output.global_ordinal == 2);

    REQUIRE(output.group_ordinal == 2);

    REQUIRE(reader.next(output));

    REQUIRE(output.global_ordinal == 3);

    REQUIRE(output.bundle.ordinal == 3);

    REQUIRE(output.group_ordinal == 1);

    REQUIRE(output.input_group_id == "L002_001");

    REQUIRE(output.bundle.identity == "second1");

    REQUIRE_FALSE(reader.next(output));

    REQUIRE(reader.bundles_read() == 3);

    REQUIRE(reader.completed_groups() == 2);
}


TEST_CASE(
    "Manifest reader skips valid empty input groups",
    "[manifest][input]"
)
{
    FastqFixture temp;

    const auto empty = temp.write_gzip(
        "empty.fastq.gz", ""
    );

    const auto valid = temp.write(
        "valid.fastq",
        "@read1\nACGT\n+\nIIII\n"
    );

    unidex::InputManifest manifest;

    unidex::InputGroup a;

    a.id = "empty";

    a.files.push_back({
        {"R1", empty},
        fs::file_size(empty)
    });

    unidex::InputGroup b;

    b.id = "valid";

    b.files.push_back({
        {"R1", valid},
        fs::file_size(valid)
    });

    manifest.groups = {a, b};

    unidex::ManifestReader reader(manifest);

    unidex::ManifestBundle output;

    REQUIRE(reader.next(output));

    REQUIRE(output.input_group_id == "valid");

    REQUIRE(output.global_ordinal == 1);

    REQUIRE_FALSE(reader.next(output));

    REQUIRE(reader.completed_groups() == 2);
}

#include <htslib/bgzf.h>
#include <htslib/thread_pool.h>

TEST_CASE(
    "BGZF FASTQ preserves complete records across backends",
    "[fastq][bgzf][differential]"
)
{
    FastqFixture temp;

    std::string contents;

    // Force records to span numerous compressed blocks
    // and the existing 1 MiB reader buffer.
    for (int i = 0; i < 15000; ++i) {

        const auto name =
            "cluster" + std::to_string(i);

        contents +=
            "@" + name + " 1:N:0:ACGT\r\n"
            "acgtnMRWSYKVHDBACGTACGTACGTACGT\r\n"
            "+" + name + "\r\n"
            + std::string(31, 'I') + "\r\n";
    }

    // Derive quality length from the actual sequence,
    // rather than relying on a manually counted value.
    contents.clear();

    const std::string sequence =
        "acgtnMRWSYKVHDBACGTACGTACGTACGT";

    for (int i = 0; i < 15000; ++i) {

        const auto name =
            "cluster" + std::to_string(i);

        contents +=
            "@" + name + " 1:N:0:ACGT\r\n"
            + sequence + "\r\n"
            + "+" + name + "\r\n"
            + std::string(sequence.size(), 'I')
            + "\r\n";
    }

    const auto path = temp.root / "test.bgzf";

    auto* file = bgzf_open(
        path.c_str(), "w"
    );

    REQUIRE(file != nullptr);

    const auto written = bgzf_write(
        file,
        contents.data(),
        contents.size()
    );

    const auto close_status = bgzf_close(file);

    REQUIRE(
        written ==
        static_cast<decltype(written)>(
            contents.size()
        )
    );

    REQUIRE(close_status == 0);

    unidex::FastqReaderOptions reference_options;

    reference_options.backend =
        unidex::FastqBackend::Zlib;

    unidex::FastqReaderOptions test_options;

    test_options.backend =
        unidex::FastqBackend::Bgzf;

    SECTION("Serial BGZF") {
    }

    SECTION("Parallel BGZF") {

        test_options.codec_pool =
            std::shared_ptr<hts_tpool>(
                hts_tpool_init(4),
                hts_tpool_destroy
            );

        REQUIRE(test_options.codec_pool != nullptr);
    }

    SECTION("Automatic BGZF detection") {

        test_options.backend =
            unidex::FastqBackend::Automatic;
    }

    unidex::FastqReader reference(
        path, reference_options
    );

    unidex::FastqReader test(
        path, test_options
    );

    unidex::SequencingRecord a;
    unidex::SequencingRecord b;

    std::size_t count = 0;

    while (reference.next(a)) {

        REQUIRE(test.next(b));

        REQUIRE(a.ordinal == b.ordinal);
        REQUIRE(a.name == b.name);
        REQUIRE(a.header_comment == b.header_comment);
        REQUIRE(a.sequence == b.sequence);
        REQUIRE(a.qualities == b.qualities);
        REQUIRE(a.read_group == b.read_group);
        REQUIRE(a.alignment_flags == b.alignment_flags);

        ++count;
    }

    REQUIRE_FALSE(test.next(b));
    REQUIRE(count == 15000);
}


TEST_CASE(
    "Automatic FASTQ backend retains plain and gzip support",
    "[fastq][bgzf]"
)
{
    FastqFixture temp;

    auto path = temp.write(
        "plain.fastq", FASTQ_R1
    );

    SECTION("Conventional gzip") {

        path = temp.write_gzip(
            "normal.fastq.gz", FASTQ_R1
        );
    }

    unidex::FastqReaderOptions options;

    options.backend =
        unidex::FastqBackend::Automatic;

    unidex::FastqReader reader(path, options);

    unidex::SequencingRecord record;

    REQUIRE(reader.next(record));
    REQUIRE(record.sequence == "ACGTN");

    REQUIRE(reader.next(record));
    REQUIRE(record.sequence == "TGCA");

    REQUIRE_FALSE(reader.next(record));

    options.backend =
        unidex::FastqBackend::Bgzf;

    REQUIRE_THROWS(
        unidex::FastqReader(path, options)
    );
}
