#include <catch2/catch_test_macros.hpp>

#include "unidex/output_assembler.hpp"

namespace {

using namespace unidex;
using Json = nlohmann::json;

ResolvedBarcode make_sequence_role(
    const std::string& role,
    const std::string& canonical,
    const std::string& matching
)
{
    ResolvedBarcode resolved;

    resolved.role = role;

    resolved.source_type = "sequence";

    resolved.configuration = {
        {"output_representation", "sequence"}
    };

    BarcodeSet set;

    set.entries = {
        {
            canonical,
            matching,
            {{"plate1", "A01", 1}}
        }
    };

    resolved.whitelist = set;

    return resolved;
}

ResolvedMode make_mode(bool paired = false)
{
    ResolvedMode mode;

    mode.name = "test_mode";

    mode.barcodes.emplace(
        "LIG",
        make_sequence_role(
            "LIG",
            "GTCTTAACGT",
            "ACGTTAAGAC"
        )
    );

    mode.barcodes.emplace(
        "TN5",
        make_sequence_role(
            "TN5",
            "GAACCGCG",
            "GAACCGCG"
        )
    );

    ResolvedBarcode pcr;

    pcr.role = "PCR";

    pcr.source_type = "alignment_tag";

    pcr.configuration = {
        {"output_representation", "id"}
    };

    mode.barcodes.emplace("PCR", pcr);

    auto& config = mode.configuration;

    config["output_reads"]["R1"] = {
        {"components", {"insert_R1"}}
    };

    if (paired) {

        config["output_reads"]["R2"] = {
            {"components", {"insert_R2"}}
        };
    }

    config["read_names"] = {

        {"style", "custom"},

        {"barcode_order", {"PCR", "LIG", "TN5"}},

        {"barcode_separator", "-"},

        {"counter_scope", "barcode_combination"},

        {"template", "{barcodes}:{counter}"},

        {"preserve_original_name", false}
    };

    config["output"]["partition_by"] = {"PCR"};

    config["output"]["alignment_tags"] = {

        {"RG", {
            {"source", "barcode"},
            {"id", "PCR"},
            {"representation", "id"}
        }},

        {"ba", {
            {"source", "barcode"},
            {"id", "LIG"},
            {"representation", "sequence"}
        }},

        {"bb", {
            {"source", "barcode"},
            {"id", "TN5"},
            {"representation", "sequence"}
        }}
    };

    return mode;
}

AssignedBarcode make_barcode(
    const std::string& role,
    const std::string& observed,
    const std::string& matching,
    bool metadata = false
)
{
    AssignedBarcode barcode;

    barcode.role = role;
    barcode.stream = "R1";

    barcode.observed_sequence = observed;

    barcode.matching_sequence = matching;

    barcode.metadata = metadata;

    return barcode;
}

AssayResult make_result(bool paired = false)
{
    AssayResult result;

    result.status = AssayStatus::Assigned;

    result.identity = "original_read_001";

    result.barcodes.emplace(

        "PCR",

        make_barcode(
            "PCR", "Z0018", "Z0018", true
        )
    );

    result.barcodes.emplace(

        "LIG",

        make_barcode(
            "LIG", "ACGTTAAGAT", "ACGTTAAGAC"
        )
    );

    result.barcodes.emplace(

        "TN5",

        make_barcode(
            "TN5", "GAACCGCG", "GAACCGCG"
        )
    );

    SequencingRecord read;

    read.name = result.identity;

    read.sequence = "ACGTACGTACGT";

    read.qualities.emplace(
        read.sequence.size(), 30
    );

    result.output_reads.emplace("R1", read);

    if (paired) {

        read.sequence = "TTGGCCAATTGG";

        result.output_reads.emplace("R2", read);
    }

    return result;
}

} // anonymous namespace


TEST_CASE(
    "Generic output assembly reproduces Ultima naming",
    "[output_assembler]"
)
{
    OutputAssembler assembler(
        "test_run",
        make_mode()
    );

    OutputCounterManager counters;

    const auto result = make_result();

    const auto output =
        assembler.assemble(result, counters);

    CHECK(
        output.bundle.first.name
        == "Z0018-ACGTTAAGAC-GAACCGCG:1"
    );

    CHECK(output.counter == 1);

    CHECK_FALSE(output.bundle.second);

    CHECK(
        output.bundle.first.mate
        == OutputMate::Single
    );

    CHECK(
        output.bundle.first.read_group
        == std::optional<std::string>("Z0018")
    );

    CHECK(
        output.bundle.first.string_tags.at("ba")
        == "ACGTTAAGAC"
    );

    CHECK(
        output.bundle.first.string_tags.at("bb")
        == "GAACCGCG"
    );

    CHECK(
        output.bundle.first.sequence
        == result.output_reads.at("R1").sequence
    );

    CHECK(
        output.bundle.first.qualities
        == result.output_reads.at("R1").qualities
    );

    REQUIRE(output.partition_key.size() == 1);

    CHECK(output.partition_key[0] == "Z0018");

    CHECK(
        output.partition_values.at("PCR")
        == "Z0018"
    );
}


TEST_CASE(
    "Output counters use corrected molecular identity",
    "[output_assembler]"
)
{
    OutputAssembler assembler(
        "test_run",
        make_mode()
    );

    OutputCounterManager counters;

    auto result = make_result();

    const auto first =
        assembler.assemble(result, counters);

    result.barcodes.at("LIG")
        .observed_sequence = "ACGTTAAG";

    const auto second =
        assembler.assemble(result, counters);

    CHECK(first.barcode_identity ==
          second.barcode_identity);

    CHECK(first.counter == 1);

    CHECK(second.counter == 2);

    CHECK(counters.key_count() == 1);
}


TEST_CASE(
    "Paired output uses one shared molecular counter",
    "[output_assembler]"
)
{
    OutputAssembler assembler(
        "test_run",
        make_mode(true)
    );

    OutputCounterManager counters;

    const auto result = make_result(true);

    const auto output =
        assembler.assemble(result, counters);

    REQUIRE(output.bundle.second);

    CHECK(
        output.bundle.first.name
        == output.bundle.second->name
    );

    CHECK(
        output.bundle.first.mate
        == OutputMate::First
    );

    CHECK(
        output.bundle.second->mate
        == OutputMate::Second
    );

    CHECK(
        output.bundle.second->sequence
        == "TTGGCCAATTGG"
    );

    CHECK(output.counter == 1);

    CHECK(
        assembler.assemble(result, counters)
            .counter == 2
    );
}


TEST_CASE(
    "Run counters are shared across output modes",
    "[output_assembler]"
)
{
    auto first_mode = make_mode();

    first_mode.configuration["read_names"]
        ["counter_scope"] = "run";

    auto second_mode = first_mode;

    second_mode.name = "other_mode";

    OutputAssembler first("run", first_mode);

    OutputAssembler second("run", second_mode);

    OutputCounterManager counters;

    const auto result = make_result();

    CHECK(
        first.assemble(result, counters)
            .counter == 1
    );

    CHECK(
        second.assemble(result, counters)
            .counter == 2
    );

    CHECK(
        first.assemble(result, counters)
            .counter == 3
    );
}


TEST_CASE(
    "Mode counters remain independent",
    "[output_assembler]"
)
{
    auto first_mode = make_mode();

    first_mode.configuration["read_names"]
        ["counter_scope"] = "mode";

    auto second_mode = first_mode;

    second_mode.name = "other_mode";

    OutputAssembler first("run", first_mode);

    OutputAssembler second("run", second_mode);

    OutputCounterManager counters;

    const auto result = make_result();

    CHECK(first.assemble(result, counters).counter == 1);

    CHECK(second.assemble(result, counters).counter == 1);

    CHECK(first.assemble(result, counters).counter == 2);
}


TEST_CASE(
    "Output assembly supports configured tag representations",
    "[output_assembler]"
)
{
    auto mode = make_mode();

    auto& tags =
        mode.configuration["output"]
            ["alignment_tags"];

    tags["bc"] = {
        {"source", "barcode_combination"},
        {"barcodes", {"LIG", "TN5"}},
        {"representation", "canonical_sequence"},
        {"separator", "+"}
    };

    tags["zz"] = {
        {"source", "constant"},
        {"value", "test_value"}
    };

    tags["bo"] = {
        {"source", "barcode"},
        {"id", "LIG"},
        {"representation", "observed_sequence"}
    };

    OutputAssembler assembler("run", mode);

    OutputCounterManager counters;

    const auto output =
        assembler.assemble(
            make_result(), counters
        );

    CHECK(
        output.bundle.first.string_tags.at("bc")
        == "GTCTTAACGT+GAACCGCG"
    );

    CHECK(
        output.bundle.first.string_tags.at("zz")
        == "test_value"
    );

    CHECK(
        output.bundle.first.string_tags.at("bo")
        == "ACGTTAAGAT"
    );
}


TEST_CASE(
    "Read naming templates preserve original identities",
    "[output_assembler]"
)
{
    auto mode = make_mode();

    auto& names =
        mode.configuration["read_names"];

    names["template"] =
        "{run}.{mode}.{original_name}.{counter}";

    names["counter_scope"] = "run";

    names["preserve_original_name"] = true;

    OutputAssembler assembler("run01", mode);

    OutputCounterManager counters;

    const auto output =
        assembler.assemble(
            make_result(), counters
        );

    CHECK(
        output.bundle.first.name
        == "run01.test_mode.original_read_001.1"
    );
}


TEST_CASE(
    "Invalid output results do not consume counters",
    "[output_assembler]"
)
{
    OutputAssembler assembler(
        "run", make_mode()
    );

    OutputCounterManager counters;

    auto result = make_result();

    result.output_reads.at("R1")
        .sequence.clear();

    CHECK_THROWS(
        assembler.assemble(result, counters)
    );

    CHECK(counters.key_count() == 0);

    CHECK(
        assembler.assemble(
            make_result(), counters
        ).counter == 1
    );
}


TEST_CASE(
    "Unsupported output policies fail at initialization",
    "[output_assembler]"
)
{
    {
        auto mode = make_mode();

        mode.configuration["read_names"]
            ["counter_scope"] = "sample";

        CHECK_THROWS(
            OutputAssembler("run", mode)
        );
    }

    {
        auto mode = make_mode();

        mode.configuration["read_names"]
            ["template"] = "{unknown}:{counter}";

        CHECK_THROWS(
            OutputAssembler("run", mode)
        );
    }

    {
        auto mode = make_mode();

        mode.configuration["output"]
            ["alignment_tags"]["RX"] = {
                {"source", "umi"},
                {"id", "UMI1"}
            };

        CHECK_THROWS(
            OutputAssembler("run", mode)
        );
    }

    {
        auto mode = make_mode();

        mode.configuration["output"]
            ["partition_by"] = {"unknown"};

        CHECK_THROWS(
            OutputAssembler("run", mode)
        );
    }
}


TEST_CASE(
    "Output templates reject malformed placeholders",
    "[output_assembler]"
)
{
    const std::set<std::string> allowed = {
        "counter"
    };

    CHECK_THROWS(
        OutputTemplate("{counter", allowed)
    );

    CHECK_THROWS(
        OutputTemplate("counter}", allowed)
    );

    CHECK_THROWS(
        OutputTemplate("{unknown}", allowed)
    );

    OutputTemplate pattern(
        "read:{counter}", allowed
    );

    CHECK(
        pattern.render({{"counter", "12"}})
        == "read:12"
    );
}
