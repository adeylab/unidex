#include <catch2/catch_test_macros.hpp>

#include "unidex/output_record.hpp"
#include "unidex/unified_output_writer.hpp"
#include "unidex/sequencing_bundle.hpp"
#include "unidex/fastq_writer.hpp"
#include "unidex/alignment_writer.hpp"
#include "unidex/fastq_reader.hpp"
#include "unidex/alignment_reader.hpp"

#include <htslib/sam.h>

#include <cstdlib>
#include <filesystem>
#include <memory>
#include <stdexcept>

namespace {

namespace fs = std::filesystem;

class OutputFixture {

public:

    OutputFixture()
    {
        std::string pattern =
            (fs::temp_directory_path()
                / "unidex-output-XXXXXX").string();

        auto* directory =
            ::mkdtemp(pattern.data());

        if (!directory) {

            throw std::runtime_error(
                "Cannot create output test directory"
            );
        }

        root = directory;
    }

    ~OutputFixture()
    {
        std::error_code error;

        fs::remove_all(root, error);
    }

    fs::path root;
};


unidex::OutputRecord example_record()
{
    unidex::OutputRecord record;

    record.name =
        "Z0018-ACGTTAAGAC-GAACCGCG:1";

    record.sequence =
        "ACGTNNGATTACA";

    record.qualities =
        std::vector<std::uint8_t>{
            0, 10, 20, 30, 40, 2,
            15, 25, 35, 40, 40, 41, 42
        };

    record.read_group =
        "Z0018";

    record.string_tags = {
        {"ba", "ACGTTAAGAC"},
        {"bb", "GAACCGCG"},
        {"RX", "GATC"}
    };

    return record;
}

}  // anonymous namespace


TEST_CASE(
    "FASTQ output round trips without information loss",
    "[output][fastq]"
)
{
    OutputFixture temp;

    unidex::FastqWriterOptions options;

    SECTION("Plain FASTQ") {

        options.compressed = false;
    }

    SECTION("Gzip FASTQ") {

        options.compressed = true;
    }

    const auto path =
        temp.root / (
            options.compressed
            ? "test.fastq.gz"
            : "test.fastq"
        );

    const auto expected =
        example_record();

    unidex::FastqWriter writer(path, options);

    writer.write(expected);

    writer.close();

    REQUIRE(writer.records_written() == 1);

    unidex::FastqReader reader(path);

    unidex::SequencingRecord observed;

    REQUIRE(reader.next(observed));

    REQUIRE(observed.name == expected.name);

    REQUIRE(observed.sequence == expected.sequence);

    REQUIRE(observed.qualities == expected.qualities);

    REQUIRE_FALSE(reader.next(observed));
}


TEST_CASE(
    "FASTQ missing-quality policy is explicit",
    "[output][fastq]"
)
{
    OutputFixture temp;

    auto record = example_record();

    record.qualities.reset();

    unidex::FastqWriterOptions options;

    SECTION("Reject missing qualities") {

        unidex::FastqWriter writer(
            temp.root / "reject.fastq.gz",
            options
        );

        REQUIRE_THROWS(writer.write(record));

        writer.close();
    }

    SECTION("Explicit quality substitution") {

        options.missing_quality_fill = 2;

        const auto path =
            temp.root / "fill.fastq.gz";

        unidex::FastqWriter writer(
            path, options
        );

        writer.write(record);

        writer.close();

        unidex::FastqReader reader(path);

        unidex::SequencingRecord observed;

        REQUIRE(reader.next(observed));

        REQUIRE(observed.qualities.has_value());

        for (auto q : *observed.qualities) {
            REQUIRE(q == 2);
        }
    }
}


TEST_CASE(
    "BAM and CRAM output round trip",
    "[output][alignment]"
)
{
    OutputFixture temp;

    unidex::AlignmentWriterOptions options;

    options.read_groups = {
        {"Z0018", "sample1"}
    };

    SECTION("BAM") {

        options.format =
            unidex::AlignmentOutputFormat::Bam;
    }

    SECTION("Reference-free CRAM") {

        options.format =
            unidex::AlignmentOutputFormat::Cram;
    }

    const auto path =
        temp.root / (
            options.format
                == unidex::AlignmentOutputFormat::Bam
            ? "test.bam"
            : "test.cram"
        );

    auto expected =
        example_record();

    auto missing_quality =
        expected;

    missing_quality.name += "_missing_quality";

    missing_quality.qualities.reset();

    unidex::AlignmentWriter writer(
        path, options
    );

    writer.write(expected);

    writer.write(missing_quality);

    writer.close();

    REQUIRE(writer.records_written() == 2);

    unidex::AlignmentReader reader(path);

    const auto groups =
        reader.header_read_groups();

    REQUIRE(groups.size() == 1);

    REQUIRE(groups.front() == "Z0018");

    unidex::SequencingRecord observed;

    REQUIRE(reader.next(observed));

    REQUIRE(observed.name == expected.name);

    REQUIRE(observed.sequence == expected.sequence);

    REQUIRE(observed.qualities == expected.qualities);

    REQUIRE(observed.read_group == expected.read_group);

    REQUIRE(observed.alignment_flags == 4);

    REQUIRE(reader.next(observed));

    REQUIRE(observed.name == missing_quality.name);

    REQUIRE_FALSE(observed.qualities.has_value());

    REQUIRE_FALSE(reader.next(observed));
}


TEST_CASE(
    "Alignment output preserves auxiliary barcode tags",
    "[output][alignment]"
)
{
    OutputFixture temp;

    unidex::AlignmentWriterOptions options;

    options.read_groups = {
        {"Z0018", "sample1"}
    };

    SECTION("BAM tags") {

        options.format =
            unidex::AlignmentOutputFormat::Bam;
    }

    SECTION("CRAM tags") {

        options.format =
            unidex::AlignmentOutputFormat::Cram;
    }

    const auto path =
        temp.root / (
            options.format
                == unidex::AlignmentOutputFormat::Bam
            ? "tags.bam"
            : "tags.cram"
        );

    const auto expected =
        example_record();

    unidex::AlignmentWriter writer(
        path, options
    );

    writer.write(expected);

    writer.close();

    auto file = std::unique_ptr<
        htsFile,
        decltype(&hts_close)
    >(
        sam_open(path.c_str(), "r"),
        &hts_close
    );

    REQUIRE(file != nullptr);

    auto header = std::unique_ptr<
        sam_hdr_t,
        decltype(&sam_hdr_destroy)
    >(
        sam_hdr_read(file.get()),
        &sam_hdr_destroy
    );

    REQUIRE(header != nullptr);

    auto record = std::unique_ptr<
        bam1_t,
        decltype(&bam_destroy1)
    >(
        bam_init1(),
        &bam_destroy1
    );

    REQUIRE(record != nullptr);

    REQUIRE(
        sam_read1(
            file.get(),
            header.get(),
            record.get()
        ) >= 0
    );

    for (
        const auto& [tag, expected_value]
        : expected.string_tags
    ) {

        auto* aux = bam_aux_get(
            record.get(),
            tag.c_str()
        );

        REQUIRE(aux != nullptr);

        REQUIRE(*aux == 'Z');

        REQUIRE(
            std::string(bam_aux2Z(aux))
            == expected_value
        );
    }
}


TEST_CASE(
    "Unaligned paired-end flags are preserved",
    "[output][alignment]"
)
{
    OutputFixture temp;

    auto first = example_record();

    first.mate =
        unidex::OutputMate::First;

    auto second = first;

    second.mate =
        unidex::OutputMate::Second;

    second.sequence =
        "TGCANNCATGTAC";

    unidex::AlignmentWriterOptions options;

    options.read_groups = {
        {"Z0018", "sample1"}
    };

    SECTION("Paired BAM") {

        options.format =
            unidex::AlignmentOutputFormat::Bam;
    }

    SECTION("Paired CRAM") {

        options.format =
            unidex::AlignmentOutputFormat::Cram;
    }

    const auto path =
        temp.root / (
            options.format
                == unidex::AlignmentOutputFormat::Bam
            ? "paired.bam"
            : "paired.cram"
        );

    unidex::AlignmentWriter writer(
        path, options
    );

    writer.write(first);

    writer.write(second);

    writer.close();

    unidex::AlignmentReader reader(path);

    unidex::SequencingRecord observed;

    REQUIRE(reader.next(observed));

    REQUIRE(observed.name == first.name);

    REQUIRE(observed.sequence == first.sequence);

    REQUIRE(observed.alignment_flags == 77);

    REQUIRE(reader.next(observed));

    REQUIRE(observed.name == second.name);

    REQUIRE(observed.sequence == second.sequence);

    REQUIRE(observed.alignment_flags == 141);

    REQUIRE_FALSE(reader.next(observed));
}


TEST_CASE(
    "Invalid output records are rejected",
    "[output]"
)
{
    auto record = example_record();

    SECTION("Empty sequence") {

        record.sequence.clear();
    }

    SECTION("Invalid nucleotide") {

        record.sequence[0] = 'X';
    }

    SECTION("Invalid read name") {

        record.name += " invalid";
    }

    SECTION("Mismatched quality length") {

        record.qualities->pop_back();
    }

    SECTION("Invalid Phred value") {

        record.qualities->at(0) = 255;
    }

    REQUIRE_THROWS(
        unidex::validate_output_record(record)
    );
}


TEST_CASE(
    "Alignment writer rejects invalid metadata",
    "[output][alignment]"
)
{
    OutputFixture temp;

    unidex::AlignmentWriterOptions options;

    options.read_groups = {
        {"Z0018", "sample1"}
    };

    unidex::AlignmentWriter writer(
        temp.root / "invalid.bam",
        options
    );

    auto record = example_record();

    SECTION("Undeclared read group") {

        record.read_group = "unknown";
    }

    SECTION("Invalid tag") {

        record.string_tags["INVALID"] = "value";
    }

    SECTION("Duplicated RG definition") {

        record.string_tags["RG"] = "other";
    }

    SECTION("Excessive name length") {

        record.name = std::string(255, 'A');
    }

    REQUIRE_THROWS(writer.write(record));

    REQUIRE(writer.records_written() == 0);

    writer.close();
}


TEST_CASE(
    "Writers refuse existing output files",
    "[output]"
)
{
    OutputFixture temp;

    SECTION("FASTQ") {

        const auto path =
            temp.root / "existing.fastq.gz";

        unidex::FastqWriter first(path);

        first.close();

        REQUIRE_THROWS(
            unidex::FastqWriter(path)
        );
    }

    SECTION("BAM") {

        const auto path =
            temp.root / "existing.bam";

        unidex::AlignmentWriter first(path);

        first.close();

        REQUIRE_THROWS(
            unidex::AlignmentWriter(path)
        );
    }
}


TEST_CASE(
    "Closed writers reject further records",
    "[output]"
)
{
    OutputFixture temp;

    auto record = example_record();

    SECTION("FASTQ") {

        unidex::FastqWriter writer(
            temp.root / "closed.fastq.gz"
        );

        writer.close();

        writer.close();

        REQUIRE_THROWS(writer.write(record));
    }

    SECTION("BAM") {

        unidex::AlignmentWriter writer(
            temp.root / "closed.bam"
        );

        writer.close();

        writer.close();

        REQUIRE_THROWS(writer.write(record));
    }
}


TEST_CASE(
    "Unified output supports all single-end formats",
    "[output][unified]"
)
{
    OutputFixture temp;

    unidex::UnifiedOutputOptions options;

    options.alignment.read_groups = {
        {"Z0018", "sample1"}
    };

    SECTION("FASTQ") {

        options.format =
            unidex::OutputFormat::Fastq;
    }

    SECTION("BAM") {

        options.format =
            unidex::OutputFormat::Bam;
    }

    SECTION("CRAM") {

        options.format =
            unidex::OutputFormat::Cram;
    }

    unidex::UnifiedOutputWriter writer(
        temp.root / "single",
        options
    );

    unidex::OutputBundle bundle;

    bundle.first = example_record();

    writer.write(bundle);

    writer.close();

    REQUIRE_FALSE(writer.failed());

    REQUIRE(writer.bundles_written() == 1);

    REQUIRE(writer.records_written() == 1);

    REQUIRE(writer.output_paths().size() == 1);

    unidex::SequencingRecord observed;

    if (options.format == unidex::OutputFormat::Fastq) {

        unidex::FastqReader reader(
            writer.output_paths().front()
        );

        REQUIRE(reader.next(observed));

        REQUIRE_FALSE(reader.next(observed));

        // Read again because EOF behavior may reset
        // the supplied physical record.

        unidex::FastqReader verify(
            writer.output_paths().front()
        );

        REQUIRE(verify.next(observed));

    } else {

        unidex::AlignmentReader reader(
            writer.output_paths().front()
        );

        REQUIRE(reader.next(observed));

        REQUIRE(observed.alignment_flags == 4);

        REQUIRE(
            observed.read_group
            == bundle.first.read_group
        );
    }

    REQUIRE(observed.name == bundle.first.name);

    REQUIRE(
        observed.sequence
        == bundle.first.sequence
    );

    REQUIRE(
        observed.qualities
        == bundle.first.qualities
    );
}


TEST_CASE(
    "Unified output preserves synchronized read pairs",
    "[output][unified]"
)
{
    OutputFixture temp;

    unidex::UnifiedOutputOptions options;

    options.layout =
        unidex::OutputLayout::PairedEnd;

    options.alignment.read_groups = {
        {"Z0018", "sample1"}
    };

    SECTION("Paired FASTQ") {

        options.format =
            unidex::OutputFormat::Fastq;
    }

    SECTION("Paired BAM") {

        options.format =
            unidex::OutputFormat::Bam;
    }

    SECTION("Paired CRAM") {

        options.format =
            unidex::OutputFormat::Cram;
    }

    unidex::UnifiedOutputWriter writer(
        temp.root / "paired",
        options
    );

    unidex::OutputBundle bundle;

    bundle.first = example_record();

    bundle.first.mate =
        unidex::OutputMate::First;

    bundle.second = bundle.first;

    bundle.second->mate =
        unidex::OutputMate::Second;

    bundle.second->sequence =
        "TGCANNCATGTAC";

    for (int i = 1; i <= 10; ++i) {

        bundle.first.name =
            "pair:" + std::to_string(i);

        bundle.second->name =
            bundle.first.name;

        writer.write(bundle);
    }

    writer.close();

    REQUIRE(writer.bundles_written() == 10);

    REQUIRE(writer.records_written() == 20);

    REQUIRE_FALSE(writer.failed());

    if (options.format == unidex::OutputFormat::Fastq) {

        REQUIRE(writer.output_paths().size() == 2);

        unidex::BundleReader reader({

            {"R1", writer.output_paths().at(0)},

            {"R2", writer.output_paths().at(1)}
        });

        unidex::SequencingBundle observed;

        for (int i = 1; i <= 10; ++i) {

            REQUIRE(reader.next(observed));

            REQUIRE(
                observed.identity
                == "pair:" + std::to_string(i)
            );

            REQUIRE(
                observed.streams.at("R1").sequence
                == bundle.first.sequence
            );

            REQUIRE(
                observed.streams.at("R2").sequence
                == bundle.second->sequence
            );
        }

        REQUIRE_FALSE(reader.next(observed));

    } else {

        REQUIRE(writer.output_paths().size() == 1);

        unidex::AlignmentReader reader(
            writer.output_paths().front()
        );

        unidex::SequencingRecord observed;

        for (int i = 1; i <= 10; ++i) {

            const auto name =
                "pair:" + std::to_string(i);

            REQUIRE(reader.next(observed));

            REQUIRE(observed.name == name);

            REQUIRE(observed.alignment_flags == 77);

            REQUIRE(
                observed.sequence
                == bundle.first.sequence
            );

            REQUIRE(reader.next(observed));

            REQUIRE(observed.name == name);

            REQUIRE(observed.alignment_flags == 141);

            REQUIRE(
                observed.sequence
                == bundle.second->sequence
            );
        }

        REQUIRE_FALSE(reader.next(observed));
    }
}


TEST_CASE(
    "Unified writer validates both mates before writing",
    "[output][unified]"
)
{
    OutputFixture temp;

    unidex::UnifiedOutputOptions options;

    options.layout =
        unidex::OutputLayout::PairedEnd;

    unidex::UnifiedOutputWriter writer(
        temp.root / "invalid",
        options
    );

    unidex::OutputBundle bundle;

    bundle.first = example_record();

    bundle.first.mate =
        unidex::OutputMate::First;

    bundle.second = bundle.first;

    bundle.second->mate =
        unidex::OutputMate::Second;

    SECTION("Missing second mate") {

        bundle.second.reset();
    }

    SECTION("Different mate names") {

        bundle.second->name += "_different";
    }

    SECTION("Different read groups") {

        bundle.second->read_group = "Z0019";
    }

    SECTION("Invalid second mate designation") {

        bundle.second->mate =
            unidex::OutputMate::First;
    }

    SECTION("Invalid second sequence") {

        bundle.second->sequence.clear();
    }

    SECTION("Missing second mate qualities") {

        bundle.second->qualities.reset();
    }

    REQUIRE_THROWS(writer.write(bundle));

    REQUIRE(writer.records_written() == 0);

    REQUIRE(writer.bundles_written() == 0);

    writer.close();

    for (const auto& path : writer.output_paths()) {

        unidex::FastqReader reader(path);

        unidex::SequencingRecord observed;

        REQUIRE_FALSE(reader.next(observed));
    }
}


TEST_CASE(
    "Unified writer rejects writes after closure",
    "[output][unified]"
)
{
    OutputFixture temp;

    unidex::UnifiedOutputWriter writer(
        temp.root / "closed"
    );

    writer.close();

    writer.close();

    unidex::OutputBundle bundle;

    bundle.first = example_record();

    REQUIRE_THROWS(writer.write(bundle));
}


TEST_CASE(
    "Unified writer refuses incomplete output replacement",
    "[output][unified]"
)
{
    OutputFixture temp;

    unidex::UnifiedOutputOptions options;

    options.layout =
        unidex::OutputLayout::PairedEnd;

    const auto prefix = temp.root / "existing";

    const auto second_path =
        temp.root / "existing.R2.fastq.gz";

    unidex::FastqWriter existing(second_path);

    existing.close();

    REQUIRE_THROWS(
        unidex::UnifiedOutputWriter(prefix, options)
    );

    REQUIRE_FALSE(
        fs::exists(
            temp.root / "existing.R1.fastq.gz"
        )
    );
}
