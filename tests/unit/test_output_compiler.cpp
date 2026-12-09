#include <catch2/catch_test_macros.hpp>

#include "unidex/output_compiler.hpp"

namespace {

using namespace unidex;

ResolvedMode make_compiler_mode()
{
    ResolvedMode mode;

    mode.name = "test";

    ResolvedBarcode role;

    role.role = "PCR";

    role.source_type = "alignment_tag";

    role.configuration = {
        {"output_representation", "id"}
    };

    mode.barcodes.emplace("PCR", role);

    auto& config = mode.configuration;

    config["read_names"] = {

        {"style", "custom"},

        {"barcode_order", {"PCR"}},

        {"barcode_separator", "-"},

        {"counter_scope", "mode"},

        {"template", "{barcodes}:{counter}"}
    };

    config["output_reads"]["R1"] = {
        {"components", {"insert"}}
    };

    config["output"] = {

        {"format", "cram"},

        {"partition_by", {"PCR"}},

        {"cram", {
            {"reference_free", true},
            {"compression_level", 3}
        }},

        {"alignment_tags", {
            {"RG", {
                {"source", "barcode"},
                {"id", "PCR"},
                {"representation", "id"}
            }}
        }}
    };

    return mode;
}

} // anonymous namespace

TEST_CASE(
    "Output compiler derives metadata read groups",
    "[output_compiler]"
)
{
    auto mode = make_compiler_mode();

    OutputCompilerOptions options;

    options.metadata_values["PCR"] = {
        "Z0018",
        "Z0042",
        "Z0043"
    };

    const auto compiled =
        compile_output_options(mode, options);

    CHECK(compiled.format == OutputFormat::Cram);

    CHECK(compiled.layout == OutputLayout::SingleEnd);

    CHECK(compiled.alignment.compression_level == 3);

    CHECK(compiled.alignment.threads == 1);

    CHECK(compiled.alignment.read_groups.size() == 3);

    CHECK(
        compiled.alignment.read_groups.at("Z0018")
        == "Z0018"
    );
}

TEST_CASE(
    "Output compiler requires applicable metadata values",
    "[output_compiler]"
)
{
    CHECK_THROWS(
        compile_output_options(
            make_compiler_mode()
        )
    );
}

TEST_CASE(
    "Output compiler supports constant read groups",
    "[output_compiler]"
)
{
    auto mode = make_compiler_mode();

    mode.configuration["output"]
        ["alignment_tags"]["RG"] = {

            {"source", "constant"},

            {"value", "sample1"}
        };

    const auto compiled =
        compile_output_options(mode);

    CHECK(compiled.alignment.read_groups.size() == 1);

    CHECK(
        compiled.alignment.read_groups.at("sample1")
        == "sample1"
    );
}

TEST_CASE(
    "Output compiler supports paired FASTQ",
    "[output_compiler]"
)
{
    auto mode = make_compiler_mode();

    mode.configuration["output_reads"]["R2"] = {
        {"components", {"insert2"}}
    };

    mode.configuration["output"]["format"] =
        "fastq";

    mode.configuration["output"]["fastq"] = {

        {"compression", "none"},

        {"compression_level", 0}
    };

    const auto compiled =
        compile_output_options(mode);

    CHECK(compiled.format == OutputFormat::Fastq);

    CHECK(compiled.layout == OutputLayout::PairedEnd);

    CHECK_FALSE(compiled.fastq.compressed);
}

TEST_CASE(
    "Output compiler limits read group expansion",
    "[output_compiler]"
)
{
    auto mode = make_compiler_mode();

    OutputCompilerOptions options;

    options.metadata_values["PCR"] = {
        "Z0018",
        "Z0042"
    };

    options.maximum_read_groups = 1;

    CHECK_THROWS(
        compile_output_options(mode, options)
    );
}

TEST_CASE(
    "Output compiler supports sequence-derived read groups",
    "[output_compiler]"
)
{
    auto mode = make_compiler_mode();

    auto& role = mode.barcodes.at("PCR");

    role.source_type = "sequence";

    role.configuration["output_representation"] =
        "sequence";

    BarcodeSet whitelist;

    whitelist.entries = {

        {"ACGT", "ACGT", {{"plate", "A01", 1}}},

        {"TGCA", "TGCA", {{"plate", "A02", 2}}}
    };

    role.whitelist = whitelist;

    mode.configuration["output"]
        ["alignment_tags"]["RG"]
        ["representation"] = "sequence";

    const auto compiled =
        compile_output_options(mode);

    CHECK(compiled.alignment.read_groups.size() == 2);

    CHECK(compiled.alignment.read_groups.contains("ACGT"));

    CHECK(compiled.alignment.read_groups.contains("TGCA"));
}
