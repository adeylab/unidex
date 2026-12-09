#include <catch2/catch_test_macros.hpp>

#include "unidex/executable_assay.hpp"

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace unidex;


ReadComponent bc(
    const std::string& id,
    const std::string& reference,
    std::vector<std::size_t> lengths
)
{
    AdaptiveMatcherOptions options;

    options.matching = {
        BarcodeDistanceMetric::Edit,
        1
    };

    ReadComponent component;

    component.id = id;

    component.type =
        ReadComponentType::Barcode;

    component.observed_lengths =
        std::move(lengths);

    component.barcode_matcher =
        std::make_shared<AdaptiveBarcodeMatcher>(
            std::vector<std::string>{reference},
            options
        );

    return component;
}


ReadComponent ad(
    const std::string& id,
    const std::string& reference
)
{
    AdapterMatcherOptions options;

    options.maximum_distance = 1;

    options.minimum_overlap =
        reference.size();

    ReadComponent component;

    component.id = id;

    component.type =
        ReadComponentType::Adapter;

    component.adapter_matcher =
        std::make_shared<AdapterMatcher>(
            std::vector<std::string>{reference},
            options
        );

    return component;
}


ReadComponent ins()
{
    ReadComponent component;

    component.id = "insert";

    component.type =
        ReadComponentType::Insert;

    component.minimum_length = 1;

    return component;
}


std::shared_ptr<const JointReadParser>
make_parser(
    std::vector<ReadComponent> components
)
{
    return std::make_shared<JointReadParser>(
        std::move(components)
    );
}


std::shared_ptr<const ReadTrimmer>
make_trimmer(
    std::size_t minimum = 1,
    std::size_t trim_3prime = 0
)
{
    ReadTrimOptions options;

    options.minimum_length = minimum;

    options.trim_3prime = trim_3prime;

    return std::make_shared<ReadTrimmer>(
        options
    );
}


SequencingRecord record(
    const std::string& sequence
)
{
    SequencingRecord result;

    result.name = "physical_read";

    result.sequence = sequence;

    result.ordinal = 1;

    result.qualities.emplace();

    for (
        std::size_t i = 0;
        i < sequence.size();
        ++i
    ) {

        result.qualities->push_back(
            static_cast<std::uint8_t>(i % 41)
        );
    }

    return result;
}


const std::string prefix =
    "AAGCAGAAGACGGCATACGAGAT";

const std::string ligation =
    "ACGTTAAGAC";

const std::string internal =
    "GTGACTGGAGTTCAGAGTGTGCTCTTCCGATCT";

const std::string tn5 =
    "GAACCGCG";

const std::string mosaic =
    "AGATGTGTATAAGAGATAG";

const std::string genomic =
    "CTGACTGACCTGCTACGATGTCCTAGTCCATCGTACGTCC";


CompiledAssayDefinition ultima_definition()
{
    CompiledAssayDefinition definition;

    definition.name =
        "synthetic_ultima";

    definition.streams.push_back({

        "R1",

        make_parser({

            ad("prefix", prefix),

            bc("ligation", ligation, {9, 10, 11}),

            ad("internal", internal),

            bc("tn5", tn5, {7, 8, 9}),

            ad("mosaic", mosaic),

            ins()
        })
    });

    definition.barcode_bindings = {

        {"LIG", "R1", "ligation"},

        {"TN5", "R1", "tn5"}
    };

    definition.metadata_barcodes = {

        {"PCR", "R1", "RG", {"Z0018", "Z0042"}}
    };

    definition.output_reads = {

        {"R1", "R1", "insert", make_trimmer(25, 10)}
    };

    return definition;
}


SequencingBundle ultima_bundle()
{
    SequencingBundle bundle;

    bundle.ordinal = 1;

    bundle.identity = "physical_read";

    auto observed_ligation =
        ligation;

    observed_ligation.erase(4, 1);

    auto r1 = record(

        prefix

        + observed_ligation

        + internal

        + tn5

        + mosaic

        + genomic
    );

    r1.read_group = "Z0018";

    r1.alignment_flags = 4;

    bundle.streams.emplace(
        "R1",
        std::move(r1)
    );

    return bundle;
}


CompiledAssayDefinition illumina_definition()
{
    CompiledAssayDefinition definition;

    definition.name =
        "synthetic_illumina";

    definition.streams = {

        {
            "I1",

            make_parser({

                bc("i7", "ACGTACGTAC", {10})
            })
        },

        {
            "I2",

            make_parser({

                bc("i5", "GATTACAGAT", {10})
            })
        },

        {
            "R1",

            make_parser({ins()})
        },

        {
            "R2",

            make_parser({

                bc("tn5", tn5, {7, 8, 9}),

                ad("mosaic", mosaic),

                ins()
            })
        }
    };

    definition.barcode_bindings = {

        {"index1", "I1", "i7"},

        {"index2", "I2", "i5"},

        {"index3", "R2", "tn5"}
    };

    definition.output_reads = {

        {"R1", "R1", "insert", make_trimmer(25)},

        {"R2", "R2", "insert", make_trimmer(25)}
    };

    return definition;
}


SequencingBundle illumina_bundle()
{
    SequencingBundle bundle;

    bundle.ordinal = 1;

    bundle.identity = "physical_read";

    bundle.streams = {

        {"I1", record("ACGTACGTAA")},

        {"I2", record("GATTACAGAT")},

        {"R1", record(genomic)},

        {"R2", record(tn5 + mosaic + genomic)}
    };

    return bundle;
}

} // anonymous namespace


TEST_CASE(
    "Complete Ultima assay produces all assigned barcode roles",
    "[assay][ultima]"
)
{
    ExecutableAssay assay(
        ultima_definition()
    );

    const auto bundle =
        ultima_bundle();

    const auto result =
        assay.process(bundle);

    REQUIRE(result.assigned());

    REQUIRE(result.barcodes.size() == 3);

    REQUIRE(result.output_reads.size() == 1);

    REQUIRE(
        result.barcodes.at("PCR").matching_sequence
        == "Z0018"
    );

    REQUIRE(result.barcodes.at("PCR").metadata);

    REQUIRE(
        result.barcodes.at("LIG").matching_sequence
        == ligation
    );

    REQUIRE(
        result.barcodes.at("LIG").distance == 1
    );

    REQUIRE(
        result.barcodes.at("LIG")
            .observed_sequence.size() == 9
    );

    REQUIRE(
        result.barcodes.at("TN5").matching_sequence
        == tn5
    );

    REQUIRE(
        result.barcodes.at("TN5").distance == 0
    );

    REQUIRE(
        result.output_reads.at("R1").sequence
        == genomic.substr(
            0, genomic.size() - 10
        )
    );

    const auto& retained =
        result.trim_results.at("R1").retained;

    const auto& original =
        bundle.streams.at("R1");

    const auto& output =
        result.output_reads.at("R1");

    REQUIRE(
        output.qualities->size()
        == output.sequence.size()
    );

    REQUIRE(
        output.qualities->front()
        == original.qualities->at(retained.begin)
    );
}


TEST_CASE(
    "Ultima metadata requirements are enforced",
    "[assay][ultima]"
)
{
    ExecutableAssay assay(
        ultima_definition()
    );

    auto bundle =
        ultima_bundle();

    SECTION("Missing read group") {

        bundle.streams.at("R1")
            .read_group.reset();

        const auto result =
            assay.process(bundle);

        REQUIRE(
            result.status
            == AssayStatus::MissingMetadata
        );

        REQUIRE(result.barcodes.empty());

        REQUIRE(result.output_reads.empty());
    }

    SECTION("Unrecognized read group") {

        bundle.streams.at("R1")
            .read_group = "Z9999";

        const auto result =
            assay.process(bundle);

        REQUIRE(
            result.status
            == AssayStatus::UnrecognizedMetadata
        );

        REQUIRE(result.barcodes.empty());

        REQUIRE(result.output_reads.empty());
    }
}


TEST_CASE(
    "Complete Illumina assay combines all four physical streams",
    "[assay][illumina]"
)
{
    ExecutableAssay assay(
        illumina_definition()
    );

    const auto result =
        assay.process(
            illumina_bundle()
        );

    REQUIRE(result.assigned());

    REQUIRE(result.stream_results.size() == 4);

    REQUIRE(result.barcodes.size() == 3);

    REQUIRE(result.output_reads.size() == 2);

    REQUIRE(
        result.barcodes.at("index1")
            .matching_sequence
        == "ACGTACGTAC"
    );

    REQUIRE(
        result.barcodes.at("index1").distance
        == 1
    );

    REQUIRE(
        result.barcodes.at("index2").distance
        == 0
    );

    REQUIRE(
        result.barcodes.at("index3")
            .matching_sequence
        == tn5
    );

    REQUIRE(
        result.output_reads.at("R1").sequence
        == genomic
    );

    REQUIRE(
        result.output_reads.at("R2").sequence
        == genomic
    );
}


TEST_CASE(
    "Illumina assay requires every physical stream",
    "[assay][illumina]"
)
{
    ExecutableAssay assay(
        illumina_definition()
    );

    auto bundle =
        illumina_bundle();

    bundle.streams.erase("I2");

    const auto result =
        assay.process(bundle);

    REQUIRE(
        result.status
        == AssayStatus::MissingStream
    );

    REQUIRE(result.failed_stream == "I2");

    REQUIRE(result.barcodes.empty());

    REQUIRE(result.output_reads.empty());
}


TEST_CASE(
    "Invalid index read prevents complete assignment",
    "[assay][illumina]"
)
{
    ExecutableAssay assay(
        illumina_definition()
    );

    auto bundle =
        illumina_bundle();

    bundle.streams.at("I2") =
        record("CCCCCCCCCC");

    const auto result =
        assay.process(bundle);

    REQUIRE(
        result.status
        == AssayStatus::InvalidArchitecture
    );

    REQUIRE(result.failed_stream == "I2");

    REQUIRE(result.barcodes.empty());

    REQUIRE(result.output_reads.empty());
}


TEST_CASE(
    "Missing required mosaic end prevents assignment",
    "[assay][illumina]"
)
{
    ExecutableAssay assay(
        illumina_definition()
    );

    auto bundle =
        illumina_bundle();

    bundle.streams.at("R2") =
        record(tn5 + genomic);

    const auto result =
        assay.process(bundle);

    REQUIRE(
        result.status
        == AssayStatus::InvalidArchitecture
    );

    REQUIRE(result.failed_stream == "R2");

    REQUIRE(result.output_reads.empty());
}


TEST_CASE(
    "Failed second mate trimming does not publish a partial pair",
    "[assay][illumina]"
)
{
    ExecutableAssay assay(
        illumina_definition()
    );

    auto bundle =
        illumina_bundle();

    bundle.streams.at("R2") =
        record(tn5 + mosaic + "ACGT");

    const auto result =
        assay.process(bundle);

    REQUIRE(
        result.status
        == AssayStatus::TrimmingFailed
    );

    REQUIRE(result.failed_stream == "R2");

    REQUIRE(result.trim_results.size() == 2);

    REQUIRE(
        result.trim_results.at("R1").passed()
    );

    REQUIRE(
        result.trim_results.at("R2").status
        == TrimStatus::TooShort
    );

    REQUIRE(result.barcodes.empty());

    REQUIRE(result.output_reads.empty());
}


TEST_CASE(
    "Executable assay rejects unsupported definitions",
    "[assay]"
)
{
    auto definition =
        ultima_definition();

    SECTION("Unknown output component") {

        definition.output_reads[0].component =
            "nonexistent";
    }

    SECTION("Unsupported metadata tag") {

        definition.metadata_barcodes[0].tag =
            "XY";
    }

    SECTION("Duplicate barcode role") {

        definition.barcode_bindings[0].role =
            "PCR";
    }

    SECTION("Unbound barcode component") {

        definition.barcode_bindings.pop_back();
    }

    SECTION("Unknown stream") {

        definition.output_reads[0].stream =
            "R2";
    }

    REQUIRE_THROWS(
        ExecutableAssay{definition}
    );
}
