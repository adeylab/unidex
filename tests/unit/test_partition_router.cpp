#include <catch2/catch_test_macros.hpp>

#include "unidex/partition_router.hpp"

namespace {

using namespace unidex;

ResolvedMode make_mode(
    const std::string& name = "test_mode",
    bool paired = false,
    const std::string& format = "cram"
)
{
    ResolvedMode mode;

    mode.name = name;

    ResolvedBarcode barcode;

    barcode.role = "PCR";
    barcode.source_type = "alignment_tag";

    barcode.configuration = {
        {"output_representation", "id"}
    };

    mode.barcodes.emplace(
        "PCR", barcode
    );

    auto& config = mode.configuration;

    config["output_reads"]["R1"] = {
        {"components", {"insert_R1"}}
    };

    if (paired) {

        config["output_reads"]["R2"] = {
            {"components", {"insert_R2"}}
        };
    }

    config["output"] = {

        {"directory", "/tmp/unidex_partition_test"},

        {"format", format},

        {"partition_by", {"PCR"}},

        {"filename_template",
            "{run}.{PCR}.{extension}"},

        {"fastq", {
            {"compression", "gzip"}
        }}
    };

    return mode;
}


AssembledOutput make_output(
    const std::string& mode = "test_mode",
    const std::string& pcr = "Z0018",
    bool paired = false
)
{
    AssembledOutput output;

    output.mode = mode;

    output.partition_key = {pcr};

    output.partition_values = {
        {"PCR", pcr}
    };

    output.bundle.first.name = "test";

    output.bundle.first.sequence = "ACGT";

    if (paired) {

        output.bundle.second =
            output.bundle.first;

        output.bundle.first.mate =
            OutputMate::First;

        output.bundle.second->mate =
            OutputMate::Second;
    }

    return output;
}

} // anonymous namespace


TEST_CASE(
    "Partition routing reproduces Ultima filenames",
    "[partition_router]"
)
{
    PartitionRouter router(
        "451697-20261130_2136",
        make_mode()
    );

    const auto destination =
        router.route(make_output());

    REQUIRE(destination.files.size() == 1);

    CHECK(
        destination.files[0].filename()
        == "451697-20261130_2136.Z0018.cram"
    );

    CHECK(destination.format == OutputFormat::Cram);

    CHECK(destination.layout == OutputLayout::SingleEnd);

    CHECK(
        destination.identity
        == PartitionIdentity{"test_mode", "Z0018"}
    );
}


TEST_CASE(
    "Repeated output partitions have stable destinations",
    "[partition_router]"
)
{
    PartitionRouter router("run", make_mode());

    PartitionRegistry registry;

    for (int i = 0; i < 100; ++i) {

        registry.register_destination(
            router.route(make_output())
        );
    }

    CHECK(registry.partition_count() == 1);

    CHECK(registry.file_count() == 1);

    registry.register_destination(

        router.route(
            make_output("test_mode", "Z0042")
        )
    );

    CHECK(registry.partition_count() == 2);

    CHECK(registry.file_count() == 2);
}


TEST_CASE(
    "Paired FASTQ routing generates two files",
    "[partition_router]"
)
{
    auto mode = make_mode(
        "test_mode", true, "fastq"
    );

    mode.configuration["output"]
        ["filename_template"] =
            "{run}.{mode}.{partition}.{read}.{extension}";

    PartitionRouter router("run", mode);

    const auto result = router.route(
        make_output("test_mode", "Z0018", true)
    );

    REQUIRE(result.files.size() == 2);

    CHECK(
        result.files[0].filename()
        == "run.test_mode.Z0018.R1.fastq.gz"
    );

    CHECK(
        result.files[1].filename()
        == "run.test_mode.Z0018.R2.fastq.gz"
    );

    PartitionRegistry registry;

    registry.register_destination(result);

    CHECK(registry.partition_count() == 1);

    CHECK(registry.file_count() == 2);
}


TEST_CASE(
    "Paired alignment output generates one file",
    "[partition_router]"
)
{
    PartitionRouter router(
        "run",
        make_mode("test_mode", true, "bam")
    );

    const auto result = router.route(
        make_output("test_mode", "Z0018", true)
    );

    REQUIRE(result.files.size() == 1);

    CHECK(
        result.files[0].filename()
        == "run.Z0018.bam"
    );
}


TEST_CASE(
    "Distinct modes cannot silently share output filenames",
    "[partition_router]"
)
{
    PartitionRouter first(
        "run", make_mode("mode_a")
    );

    PartitionRouter second(
        "run", make_mode("mode_b")
    );

    PartitionRegistry registry;

    registry.register_destination(
        first.route(make_output("mode_a"))
    );

    CHECK_THROWS(
        registry.register_destination(
            second.route(make_output("mode_b"))
        )
    );

    CHECK(registry.partition_count() == 1);

    CHECK(registry.file_count() == 1);
}


TEST_CASE(
    "Filename templates cannot omit partition identity silently",
    "[partition_router]"
)
{
    auto mode = make_mode();

    mode.configuration["output"]
        ["filename_template"] =
            "{run}.{extension}";

    PartitionRouter router("run", mode);

    PartitionRegistry registry;

    registry.register_destination(
        router.route(make_output())
    );

    CHECK_THROWS(
        registry.register_destination(
            router.route(
                make_output("test_mode", "Z0042")
            )
        )
    );

    CHECK(registry.partition_count() == 1);
}


TEST_CASE(
    "Unsafe partition filenames are rejected",
    "[partition_router]"
)
{
    PartitionRouter router("run", make_mode());

    for (
        const std::string value : {

            "../outside",

            "folder/file",

            "with space",

            "with\tcontrol",

            "folder\\file"
        }
    ) {

        CHECK_THROWS(
            router.route(
                make_output("test_mode", value)
            )
        );
    }
}


TEST_CASE(
    "Paired FASTQ templates require mate distinction",
    "[partition_router]"
)
{
    CHECK_THROWS(

        PartitionRouter(
            "run",
            make_mode("test_mode", true, "fastq")
        )
    );
}


TEST_CASE(
    "Partition destination cannot change after registration",
    "[partition_router]"
)
{
    PartitionRouter router("run", make_mode());

    PartitionRegistry registry;

    auto destination =
        router.route(make_output());

    registry.register_destination(destination);

    destination.files[0] =
        "/tmp/another.cram";

    CHECK_THROWS(
        registry.register_destination(destination)
    );

    CHECK(registry.partition_count() == 1);

    CHECK(registry.file_count() == 1);
}


TEST_CASE(
    "Mode partitioning works without barcode partition roles",
    "[partition_router]"
)
{
    auto mode = make_mode();

    mode.configuration["output"]
        ["partition_by"] = {"mode"};

    mode.configuration["output"]
        ["filename_template"] =
            "{run}.{partition}.{extension}";

    PartitionRouter router("run", mode);

    auto output = make_output();

    output.partition_key = {"test_mode"};

    output.partition_values = {
        {"mode", "test_mode"}
    };

    const auto result = router.route(output);

    REQUIRE(result.files.size() == 1);

    CHECK(
        result.files[0].filename()
        == "run.test_mode.cram"
    );
}
