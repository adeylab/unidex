#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>

#include "unidex/resolved_configuration.hpp"
#include "unidex/run_paths.hpp"
#include "unidex/configuration_validation.hpp"
#include "unidex/read_architecture.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace {

namespace fs = std::filesystem;
using Json = nlohmann::json;


class ResolutionFixture {

public:

    ResolutionFixture()
    {
        std::string pattern =
            (fs::temp_directory_path()
                / "unidex-resolve-XXXXXX").string();

        char* directory =
            ::mkdtemp(pattern.data());

        if (!directory) {

            throw std::runtime_error(
                "Cannot create test directory"
            );
        }

        root = directory;

        fs::create_directories(root / "indexes");

        fs::create_directories(root / "modes");

        write(
            "indexes/plate1.tsv",
            "id\tsequence\n" "A01\tACGT\n"
            "A02\tTGCA\n"
            "A03\tAGTC\n"
        );

        write(
            "indexes/plate2.tsv",
            "id\tsequence\n" "A01\tGGCC\n"
            "A02\tTTAA\n"
        );

        write("unidex.json", R"JSON(
        {
            "schema_version": 1,
            "paths": {
                "modes": "modes",
                "indexes": "indexes",
                "input": "fastq",
                "output": "demultiplex"
            },
            "barcode_defaults": {
                "matching": {
                    "distance_metric": "hamming",
                    "max_distance": 2
                },
                "reverse_complement": false,
                "output_representation": "sequence"
            },
            "adapter_defaults": {
                "matching": {
                    "distance_metric": "edit",
                    "max_distance": 2
                }
            },
            "trimming_defaults": {
                "trim_5prime": 0,
                "trim_3prime": 0
            }
        }
        )JSON");

        write("modes/test.json", R"JSON(
        {
            "schema_version": 1,
            "name": "test",
            "barcodes": {
                "PCR": {
                    "source": {
                        "type": "alignment_tag",
                        "tag": "RG"
                    }
                },
                "TN5": {
                    "source": {
                        "type": "sequence"
                    },
                    "indexes": ["plate1"],
                    "matching": {
                        "max_distance": 1
                    }
                }
            }
        }
        )JSON");

        write("run.json", R"JSON(
        {
            "run": "test_run",
            "mode": "test"
        }
        )JSON");
    }

    ~ResolutionFixture()
    {
        std::error_code error;

        fs::remove_all(root, error);
    }

    void write(
        const std::string& name,
        const std::string& contents
    )
    {
        std::ofstream output(root / name);

        output << contents;

        if (!output) {

            throw std::runtime_error(
                "Cannot create test file"
            );
        }
    }

    unidex::ResolvedRun resolve() const
    {
        unidex::ConfigurationPaths paths;

        paths.installation_root = root;

        unidex::ConfigurationResolver resolver(
            paths
        );

        const auto merged =
            resolver.merge_run(
                root / "run.json"
            );

        return unidex::resolve_configuration(
            merged
        );
    }

    fs::path root;
};

}  // anonymous namespace


TEST_CASE(
    "Barcode defaults are materialized",
    "[resolution]"
)
{
    ResolutionFixture temp;

    const auto run = temp.resolve();

    const auto& barcode =
        run.modes[0].barcodes.at("TN5");

    REQUIRE(
        barcode.configuration["matching"]
            ["distance_metric"] == "hamming"
    );

    REQUIRE(
        barcode.configuration["matching"]
            ["max_distance"] == 1
    );

    REQUIRE(
        barcode.configuration["output_representation"]
        == "sequence"
    );

    REQUIRE(
        barcode.configuration["reverse_complement"]
        == false
    );
}


TEST_CASE(
    "Sequence barcode whitelists are resolved",
    "[resolution]"
)
{
    ResolutionFixture temp;

    const auto run = temp.resolve();

    const auto& barcode =
        run.modes[0].barcodes.at("TN5");

    REQUIRE(barcode.whitelist.has_value());

    REQUIRE(
        barcode.whitelist->entries.size() == 3
    );

    REQUIRE(
        barcode.whitelist->length_counts.at(4)
        == 3
    );
}


TEST_CASE(
    "Alignment tag barcodes do not require whitelists",
    "[resolution]"
)
{
    ResolutionFixture temp;

    const auto run = temp.resolve();

    const auto& barcode =
        run.modes[0].barcodes.at("PCR");

    REQUIRE_FALSE(
        barcode.whitelist.has_value()
    );

    REQUIRE(
        barcode.source_type == "alignment_tag"
    );

    REQUIRE(
        barcode.configuration["matching"]
            ["distance_metric"] == "exact"
    );

    REQUIRE(
        barcode.configuration["matching"]
            ["max_distance"] == 0
    );
}


TEST_CASE(
    "Index subsets are resolved from run JSON",
    "[resolution]"
)
{
    ResolutionFixture temp;

    temp.write("run.json", R"JSON(
    {
        "run": "subset_test",
        "mode": "test",
        "barcodes": {
            "TN5": {
                "indexes": [
                    {
                        "name": "plate1",
                        "ids": ["A01", "A03"]
                    },
                    {
                        "name": "plate2",
                        "ids": ["A01"]
                    }
                ]
            }
        }
    }
    )JSON");

    const auto run = temp.resolve();

    const auto& whitelist =
        *run.modes[0].barcodes.at("TN5").whitelist;

    REQUIRE(whitelist.entries.size() == 3);

    REQUIRE(whitelist.selections.size() == 2);

    REQUIRE_FALSE(
        whitelist.has_unique_local_ids()
    );

    REQUIRE(
        whitelist.has_unique_qualified_ids()
    );
}


TEST_CASE(
    "Inline barcode overrides replace inherited sets",
    "[resolution]"
)
{
    ResolutionFixture temp;

    temp.write("run.json", R"JSON(
    {
        "run": "inline_test",
        "mode": "test",
        "barcodes": {
            "TN5": {
                "indexes": [],
                "sequences": {
                    "custom01": "ACGTTAAG"
                },
                "reverse_complement": true
            }
        }
    }
    )JSON");

    const auto run = temp.resolve();

    const auto& whitelist =
        *run.modes[0].barcodes.at("TN5").whitelist;

    REQUIRE(whitelist.entries.size() == 1);

    REQUIRE(
        whitelist.entries[0].canonical_sequence
        == "ACGTTAAG"
    );

    REQUIRE(
        whitelist.entries[0].matching_sequence
        == "CTTAACGT"
    );

    REQUIRE(
        whitelist.entries[0].origins[0]
            .id.value()
        == "custom01"
    );
}


TEST_CASE(
    "Index resolution errors include mode and barcode",
    "[resolution]"
)
{
    ResolutionFixture temp;

    temp.write("run.json", R"JSON(
    {
        "run": "invalid_test",
        "mode": "test",
        "barcodes": {
            "TN5": {
                "indexes": [
                    {
                        "name": "plate1",
                        "ids": ["Z99"]
                    }
                ]
            }
        }
    }
    )JSON");

    REQUIRE_THROWS_WITH(
        temp.resolve(),
        "Mode test, barcode TN5: "
        "Unknown selected barcode ID: plate1:Z99"
    );
}


TEST_CASE(
    "Ambiguous local identifier output is rejected",
    "[resolution]"
)
{
    ResolutionFixture temp;

    temp.write("run.json", R"JSON(
    {
        "run": "id_test",
        "mode": "test",
        "barcodes": {
            "TN5": {
                "indexes": ["plate1", "plate2"],
                "output_representation": "id"
            }
        }
    }
    )JSON");

    REQUIRE_THROWS(temp.resolve());
}


TEST_CASE(
    "Qualified identifier output works across plates",
    "[resolution]"
)
{
    ResolutionFixture temp;

    temp.write("run.json", R"JSON(
    {
        "run": "id_test",
        "mode": "test",
        "barcodes": {
            "TN5": {
                "indexes": ["plate1", "plate2"],
                "output_representation": "qualified_id"
            }
        }
    }
    )JSON");

    REQUIRE_NOTHROW(temp.resolve());
}


TEST_CASE(
    "Whitelist sequences are optional in inspection",
    "[resolution]"
)
{
    ResolutionFixture temp;

    const auto run = temp.resolve();

    const auto brief = run.summary(false);

    const auto detailed = run.summary(true);

    REQUIRE_FALSE(
        brief["modes"][0]["barcodes"]["TN5"]
            ["whitelist"].contains("entries")
    );

    REQUIRE(
        detailed["modes"][0]["barcodes"]["TN5"]
            ["whitelist"]["entries"].size() == 3
    );

    REQUIRE(
        brief["status"] == "resolved_not_validated"
    );

    REQUIRE(
        brief["execution_ready"] == false
    );
}


TEST_CASE(
    "Adapter and trimming defaults are inherited",
    "[resolution]"
)
{
    const auto input = Json::parse(R"JSON(
    {
        "adapter_defaults": {
            "matching": {
                "distance_metric": "edit",
                "max_distance": 2
            }
        },
        "adapters": {
            "prefix": {
                "sequence": "ACGTACGT",
                "matching": {
                    "max_distance": 1
                }
            }
        },
        "trimming_defaults": {
            "trim_5prime": 0,
            "trim_3prime": 0
        },
        "output_reads": ["R1"],
        "trimming": {
            "R1": {
                "trim_3prime": 10
            }
        }
    }
    )JSON");

    const auto result =
        unidex::materialize_defaults(input);

    REQUIRE(
        result["adapters"]["prefix"]["matching"]
            ["distance_metric"] == "edit"
    );

    REQUIRE(
        result["adapters"]["prefix"]["matching"]
            ["max_distance"] == 1
    );

    REQUIRE(
        result["trimming"]["R1"]["trim_5prime"]
        == 0
    );

    REQUIRE(
        result["trimming"]["R1"]["trim_3prime"]
        == 10
    );
}


TEST_CASE(
    "Named output reads inherit complete trimming defaults",
    "[resolution][trimming]"
)
{
    const auto input = Json::parse(R"JSON(
    {
        "trimming_defaults": {
            "minimum_length": 0,
            "maximum_length": null,
            "trim_5prime": 0,
            "trim_3prime": 0,
            "quality_trimming": {
                "enabled": false,
                "ends": ["3prime"],
                "method": "sliding_window",
                "minimum_quality": 20,
                "window_size": 4
            }
        },
        "output_reads": {
            "R1": {
                "components": ["insert_R1"]
            }
        },
        "trimming": {
            "R1": {
                "minimum_length": 25,
                "trim_3prime": 10,
                "quality_trimming": {
                    "enabled": false
                }
            }
        }
    }
    )JSON");

    const auto result =
        unidex::materialize_defaults(input);

    const auto& trim =
        result["trimming"]["R1"];

    REQUIRE(trim["minimum_length"] == 25);

    REQUIRE(trim["maximum_length"].is_null());

    REQUIRE(trim["trim_3prime"] == 10);

    REQUIRE(trim["trim_5prime"] == 0);

    REQUIRE(
        trim["quality_trimming"]["enabled"]
        == false
    );

    REQUIRE(
        trim["quality_trimming"]["minimum_quality"]
        == 20
    );

    REQUIRE(
        trim["quality_trimming"]["window_size"]
        == 4
    );

    REQUIRE(
        trim["quality_trimming"]["method"]
        == "sliding_window"
    );
}


namespace {

unidex::ResolvedRun validation_fixture(
    const ResolutionFixture& temp
)
{
    auto run = temp.resolve();

    auto& cfg = run.modes[0].configuration;

    const auto additions = Json::parse(R"JSON(
    {
        "input": {
            "platform": "illumina",
            "format": "fastq"
        },
        "processing": {
            "threads": 8,
            "mode_assignment": "all"
        },
        "read_structure": {
            "R1": [
                {
                    "id": "insert_R1",
                    "type": "insert"
                }
            ]
        },
        "output_reads": {
            "R1": {
                "components": ["insert_R1"]
            }
        },
        "trimming": {
            "R1": {
                "minimum_length": 25,
                "maximum_length": null,
                "trim_5prime": 0,
                "trim_3prime": 0
            }
        },
        "adapters": {
            "test_adapter": {
                "sequences": ["ACGTACGT"],
                "matching": {
                    "distance_metric": "edit",
                    "max_distance": 1,
                    "minimum_overlap": 8
                }
            }
        }
    }
    )JSON");

    cfg = unidex::merge_configurations(
        cfg,
        additions
    );

    return run;
}

}  // anonymous namespace


TEST_CASE(
    "Valid resolved configuration passes semantic checks",
    "[validation]"
)
{
    ResolutionFixture temp;

    const auto run = validation_fixture(temp);

    const auto report =
        unidex::validate_configuration(run);

    INFO(report.summary().dump(2));

    REQUIRE(report.passed());

    REQUIRE(report.error_count() == 0);

    REQUIRE(
        report.summary()["execution_ready"] == false
    );
}


TEST_CASE(
    "Invalid barcode matching parameters are rejected",
    "[validation]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& matching =
        run.modes[0].barcodes.at("TN5")
            .configuration["matching"];

    SECTION("Negative distance") {

        matching["max_distance"] = -1;
    }

    SECTION("Distance exceeds barcode length") {

        matching["max_distance"] = 4;
    }

    SECTION("Unknown distance metric") {

        matching["distance_metric"] = "unknown";
    }

    SECTION("Exact matching with nonzero distance") {

        matching["distance_metric"] = "exact";

        matching["max_distance"] = 1;
    }

    const auto report =
        unidex::validate_configuration(run);

    REQUIRE_FALSE(report.passed());
}


TEST_CASE(
    "Invalid metadata barcode extraction is rejected",
    "[validation]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& barcode =
        run.modes[0].barcodes.at("PCR");

    SECTION("Invalid alignment tag") {

        barcode.configuration["source"]["tag"] =
            "INVALID";
    }

    SECTION("Metadata error correction") {

        barcode.configuration["matching"] = {

            {"distance_metric", "edit"},

            {"max_distance", 1}
        };
    }

    const auto report =
        unidex::validate_configuration(run);

    REQUIRE_FALSE(report.passed());
}


TEST_CASE(
    "Invalid adapter definitions are rejected",
    "[validation]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& adapter =
        run.modes[0].configuration
            ["adapters"]["test_adapter"];

    SECTION("Invalid sequence") {

        adapter["sequences"] =
            Json::array({"ACGTXXXX"});
    }

    SECTION("Invalid minimum overlap") {

        adapter["matching"]["minimum_overlap"] = 9;
    }

    SECTION("Empty adapter list") {

        adapter["sequences"] = Json::array();
    }

    const auto report =
        unidex::validate_configuration(run);

    REQUIRE_FALSE(report.passed());
}


TEST_CASE(
    "Invalid output component references are rejected",
    "[validation]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& cfg =
        run.modes[0].configuration;

    SECTION("Unknown component") {

        cfg["output_reads"]["R1"]["components"] =
            Json::array({"nonexistent_insert"});
    }

    SECTION("Ambiguous component ID") {

        cfg["read_structure"]["R2"] =
            cfg["read_structure"]["R1"];
    }

    const auto report =
        unidex::validate_configuration(run);

    REQUIRE_FALSE(report.passed());
}


TEST_CASE(
    "Invalid trimming bounds are rejected",
    "[validation]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& trim =
        run.modes[0].configuration
            ["trimming"]["R1"];

    SECTION("Negative trimming") {

        trim["trim_3prime"] = -10;
    }

    SECTION("Maximum smaller than minimum") {

        trim["minimum_length"] = 25;

        trim["maximum_length"] = 10;
    }

    const auto report =
        unidex::validate_configuration(run);

    REQUIRE_FALSE(report.passed());
}


TEST_CASE(
    "Multiple compatible modes pass validation",
    "[validation]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto second = run.modes.front();

    second.name = "second_mode";

    run.modes.push_back(second);

    const auto report =
        unidex::validate_configuration(run);

    INFO(report.summary().dump(2));

    REQUIRE(report.passed());
}


TEST_CASE(
    "Incompatible multi-mode settings are rejected",
    "[validation]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto second = run.modes.front();

    second.name = "second_mode";

    SECTION("Different physical platforms") {

        second.configuration["input"]["platform"] =
            "ultima";
    }

    SECTION("Different input formats") {

        second.configuration["input"]["format"] =
            "cram";
    }

    SECTION("Different thread budgets") {

        second.configuration["processing"]["threads"] =
            16;
    }

    SECTION("Different assignment policies") {

        second.configuration["processing"]
            ["mode_assignment"] = "first";
    }

    run.modes.push_back(second);

    const auto report =
        unidex::validate_configuration(run);

    REQUIRE_FALSE(report.passed());
}


TEST_CASE(
    "Validation collects multiple independent errors",
    "[validation]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& cfg =
        run.modes[0].configuration;

    cfg["processing"]["threads"] = 0;

    cfg["trimming"]["R1"]["trim_3prime"] = -1;

    cfg["output_reads"]["R1"]["components"] =
        Json::array({"missing"});

    const auto report =
        unidex::validate_configuration(run);

    REQUIRE_FALSE(report.passed());

    REQUIRE(report.error_count() >= 3);
}


TEST_CASE(
    "Architecture description preserves component order",
    "[architecture]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& cfg =
        run.modes[0].configuration;

    cfg["read_structure"] = Json::parse(R"JSON(
    {
        "R1": [
            {"id":"prefix", "type":"adapter"},
            {"id":"TN5", "type":"barcode"},
            {"id":"insert_R1", "type":"insert"}
        ],
        "I1": [
            {"id":"index1", "type":"barcode"}
        ]
    }
    )JSON");

    const auto architecture =
        unidex::describe_architecture(run);

    const auto& streams =
        architecture["modes"][0]["streams"];

    REQUIRE(streams.size() == 2);

    REQUIRE(streams[0]["name"] == "R1");

    REQUIRE(streams[1]["name"] == "I1");

    REQUIRE(
        streams[0]["components"][0]["id"]
        == "prefix"
    );

    REQUIRE(
        streams[0]["components"][1]["id"]
        == "TN5"
    );

    REQUIRE(
        streams[0]["components"][2]["id"]
        == "insert_R1"
    );

    REQUIRE(
        streams[0]["components"][2]
            ["output_membership"][0]
        == "R1"
    );
}


TEST_CASE(
    "Architecture contains resolved barcode summaries",
    "[architecture]"
)
{
    ResolutionFixture temp;

    const auto run = validation_fixture(temp);

    const auto architecture =
        unidex::describe_architecture(run);

    const auto& mode =
        architecture["modes"][0];

    REQUIRE(
        architecture["indexes_resolved"]
        == true
    );

    REQUIRE(
        mode["barcodes"]["TN5"]["whitelist"]
            ["unique_sequences"] == 3
    );

    REQUIRE(
        mode["barcodes"]["TN5"]["whitelist"]
            ["barcode_lengths"]["4"] == 3
    );

    REQUIRE(
        mode["metadata_roles"][0]["role"]
        == "PCR"
    );

    REQUIRE(
        mode["metadata_roles"][0]["source"]["tag"]
        == "RG"
    );

    REQUIRE(
        architecture["execution_ready"]
        == false
    );
}


TEST_CASE(
    "Architecture preserves joint recognition settings",
    "[architecture]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& cfg =
        run.modes[0].configuration;

    cfg["read_structure"]["R1"] =
        Json::parse(R"JSON(
        [
            {
                "id":"prefix",
                "type":"adapter",
                "joint_group":"proximal"
            },
            {
                "id":"TN5",
                "type":"barcode",
                "joint_group":"proximal"
            },
            {
                "id":"insert_R1",
                "type":"insert"
            }
        ]
        )JSON");

    const auto architecture =
        unidex::describe_architecture(run);

    const auto& components =
        architecture["modes"][0]["streams"][0]
            ["components"];

    REQUIRE(
        components[0]["definition"]["joint_group"]
        == "proximal"
    );

    REQUIRE(
        components[1]["definition"]["joint_group"]
        == "proximal"
    );
}


TEST_CASE(
    "Disconnected joint recognition groups are rejected",
    "[validation][architecture]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& cfg =
        run.modes[0].configuration;

    cfg["read_structure"]["R1"] =
        Json::parse(R"JSON(
        [
            {
                "id":"prefix",
                "type":"adapter",
                "joint_group":"proximal"
            },
            {
                "id":"middle",
                "type":"discard"
            },
            {
                "id":"TN5",
                "type":"barcode",
                "joint_group":"proximal"
            },
            {
                "id":"insert_R1",
                "type":"insert"
            }
        ]
        )JSON");

    const auto report =
        unidex::validate_configuration(run);

    REQUIRE_FALSE(report.passed());
}


TEST_CASE(
    "Unknown component types are rejected",
    "[validation][architecture]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    run.modes[0].configuration
        ["read_structure"]["R1"][0]["type"]
        = "unknown_type";

    REQUIRE_FALSE(
        unidex::validate_configuration(run).passed()
    );
}


TEST_CASE(
    "Trimming must reference an output read",
    "[validation][architecture]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& cfg =
        run.modes[0].configuration;

    cfg["trimming"]["R2"] =
        cfg["trimming"]["R1"];

    REQUIRE_FALSE(
        unidex::validate_configuration(run).passed()
    );
}


TEST_CASE(
    "Named architecture references resolve correctly",
    "[validation][references]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& cfg = run.modes[0].configuration;

    cfg["read_structure"]["R1"] = Json::parse(R"JSON(
    [
        {
            "id": "test_adapter",
            "type": "adapter"
        },
        {
            "id": "TN5",
            "type": "barcode"
        },
        {
            "type": "discard",
            "length": 5
        },
        {
            "id": "insert_R1",
            "type": "insert",
            "end": {
                "method": "adapter_or_read_end",
                "adapter": "test_adapter"
            }
        }
    ]
    )JSON");

    const auto report =
        unidex::validate_configuration(run);

    INFO(report.summary().dump(2));

    REQUIRE(report.passed());
}


TEST_CASE(
    "Invalid architecture references are rejected",
    "[validation][references]"
)
{
    ResolutionFixture temp;

    auto run = validation_fixture(temp);

    auto& cfg = run.modes[0].configuration;

    std::string expected_path;

    SECTION("Unknown barcode") {

        cfg["read_structure"]["I1"] = Json::parse(R"JSON(
        [
            {
                "id": "missing_barcode",
                "type": "barcode"
            }
        ]
        )JSON");

        expected_path = "read_structure.I1.0.id";
    }

    SECTION("Metadata role used as sequence barcode") {

        cfg["read_structure"]["I1"] = Json::parse(R"JSON(
        [
            {
                "id": "PCR",
                "type": "barcode"
            }
        ]
        )JSON");

        expected_path = "read_structure.I1.0.id";
    }

    SECTION("Unknown adapter") {

        cfg["read_structure"]["I1"] = Json::parse(R"JSON(
        [
            {
                "id": "missing_adapter",
                "type": "adapter"
            }
        ]
        )JSON");

        expected_path = "read_structure.I1.0.id";
    }

    SECTION("Unknown insert boundary adapter") {

        cfg["read_structure"]["R1"][0]["end"] = {
            {"method", "adapter_or_read_end"},
            {"adapter", "missing_adapter"}
        };

        expected_path =
            "read_structure.R1.0.end.adapter";
    }

    SECTION("Unknown cleanup adapter") {

        cfg["trimming"]["R1"]["internal_adapter_cleanup"] = {
            {"enabled", true},
            {"adapters", Json::array({"missing_adapter"})}
        };

        expected_path =
            "trimming.R1.internal_adapter_cleanup.adapters";
    }

    SECTION("Invalid UMI length") {

        cfg["read_structure"]["I1"] = Json::parse(R"JSON(
        [
            {
                "id": "UMI1",
                "type": "umi",
                "length": 0
            }
        ]
        )JSON");

        expected_path = "read_structure.I1.0.length";
    }

    const auto report =
        unidex::validate_configuration(run);

    REQUIRE_FALSE(report.passed());

    bool found = false;

    for (const auto& issue : report.issues) {

        if (
            issue.severity == "error"
            && issue.path == expected_path
        ) {
            found = true;
        }
    }

    INFO(report.summary().dump(2));

    REQUIRE(found);
}


TEST_CASE(
    "Run directories default to the run name",
    "[paths]"
)
{
    const auto cfg = Json::parse(R"JSON(
    {
        "paths": {
            "input": "/data/fastq",
            "output": "/data/demultiplex"
        }
    }
    )JSON");

    const auto paths =
        unidex::resolve_run_paths(
            cfg,
            "261208_ABC1234",
            "/installation"
        );

    REQUIRE(
        paths.input_directory
        == "/data/fastq/261208_ABC1234"
    );

    REQUIRE(
        paths.output_directory
        == "/data/demultiplex/261208_ABC1234"
    );
}


TEST_CASE(
    "Input run name can differ from output run name",
    "[paths]"
)
{
    const auto cfg = Json::parse(R"JSON(
    {
        "paths": {
            "input": "/data/fastq",
            "output": "/data/demultiplex"
        },
        "input": {
            "run_name": "original_run"
        }
    }
    )JSON");

    const auto paths =
        unidex::resolve_run_paths(
            cfg,
            "reprocessed_run",
            "/installation"
        );

    REQUIRE(
        paths.input_directory
        == "/data/fastq/original_run"
    );

    REQUIRE(
        paths.output_directory
        == "/data/demultiplex/reprocessed_run"
    );
}


TEST_CASE(
    "Explicit run directories override defaults",
    "[paths]"
)
{
    auto cfg = Json::parse(R"JSON(
    {
        "paths": {
            "input": "/data/fastq",
            "output": "/data/demultiplex"
        }
    }
    )JSON");

    SECTION("Relative directories") {

        cfg["input"]["directory"] =
            "Globus/project/run1";

        cfg["output"]["directory"] =
            "benchmarks/run1";

        const auto paths =
            unidex::resolve_run_paths(
                cfg, "run1", "/installation"
            );

        REQUIRE(
            paths.input_directory
            == "/data/fastq/Globus/project/run1"
        );

        REQUIRE(
            paths.output_directory
            == "/data/demultiplex/benchmarks/run1"
        );
    }

    SECTION("Absolute directories") {

        cfg["input"]["directory"] =
            "/scratch/input";

        cfg["output"]["directory"] =
            "/scratch/output";

        const auto paths =
            unidex::resolve_run_paths(
                cfg, "run1", "/installation"
            );

        REQUIRE(
            paths.input_directory
            == "/scratch/input"
        );

        REQUIRE(
            paths.output_directory
            == "/scratch/output"
        );
    }
}


TEST_CASE(
    "Conflicting input directory settings are rejected",
    "[paths]"
)
{
    const auto cfg = Json::parse(R"JSON(
    {
        "paths": {
            "input": "/data/fastq",
            "output": "/data/demultiplex"
        },
        "input": {
            "run_name": "run1",
            "directory": "another_run"
        }
    }
    )JSON");

    REQUIRE_THROWS(
        unidex::resolve_run_paths(
            cfg, "run1", "/installation"
        )
    );
}


TEST_CASE(
    "Input and output cannot be the same directory",
    "[paths]"
)
{
    const auto cfg = Json::parse(R"JSON(
    {
        "paths": {
            "input": "/data",
            "output": "/data"
        }
    }
    )JSON");

    REQUIRE_THROWS(
        unidex::resolve_run_paths(
            cfg, "run1", "/installation"
        )
    );
}


TEST_CASE(
    "Resolved configuration contains absolute run paths",
    "[paths][resolution]"
)
{
    ResolutionFixture temp;

    const auto run = temp.resolve();

    const auto& cfg =
        run.modes[0].configuration;

    REQUIRE(
        cfg["input"]["directory"]
        == (temp.root / "fastq/test_run").string()
    );

    REQUIRE(
        cfg["output"]["directory"]
        == (temp.root / "demultiplex/test_run").string()
    );
}


TEST_CASE(
    "Index selection supports concise full sets",
    "[configuration][index_selection]"
)
{
    nlohmann::json config = {
        {"indexes", {"plate1", "plate2"}}
    };

    const auto options =
        unidex::parse_index_options(config);

    REQUIRE(options.indexes.size() == 2);

    CHECK(options.indexes[0].set == "plate1");

    CHECK(options.indexes[1].set == "plate2");

    CHECK_FALSE(options.indexes[0].ids.has_value());
}


TEST_CASE(
    "Expanded index selections may omit IDs",
    "[configuration][index_selection]"
)
{
    nlohmann::json config = {
        {"indexes", nlohmann::json::array({
            {
                {"name", "plate1"}
            }
        })}
    };

    const auto options =
        unidex::parse_index_options(config);

    REQUIRE(options.indexes.size() == 1);

    CHECK(options.indexes[0].set == "plate1");

    CHECK_FALSE(options.indexes[0].ids.has_value());
}


TEST_CASE(
    "Full plates and well subsets can be combined",
    "[configuration][index_selection]"
)
{
    nlohmann::json config = {
        {"indexes", nlohmann::json::array({

            "plate1",

            {
                {"name", "plate2"},
                {"ids", {"A01", "B02"}}
            }
        })}
    };

    const auto options =
        unidex::parse_index_options(config);

    REQUIRE(options.indexes.size() == 2);

    CHECK_FALSE(options.indexes[0].ids.has_value());

    REQUIRE(options.indexes[1].ids.has_value());

    CHECK(
        *options.indexes[1].ids
        == std::vector<std::string>{"A01", "B02"}
    );
}


TEST_CASE(
    "Index column mappings are inherited from registry settings",
    "[configuration][index_selection]"
)
{
    nlohmann::json config = {
        {"indexes", {"plate1"}}
    };

    nlohmann::json registry = {
        {"columns", {
            {"id", "well"},
            {"sequence", "primer"}
        }}
    };

    const auto options =
        unidex::parse_index_options(
            config,
            registry
        );

    CHECK(options.columns.id == "well");

    CHECK(options.columns.sequence == "primer");
}


TEST_CASE(
    "Deprecated set selection syntax is rejected",
    "[configuration][index_selection]"
)
{
    nlohmann::json config = {
        {"indexes", nlohmann::json::array({
            {
                {"set", "plate1"},
                {"ids", {"A01"}}
            }
        })}
    };

    CHECK_THROWS(
        unidex::parse_index_options(config)
    );
}
