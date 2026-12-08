#include <catch2/catch_test_macros.hpp>

#include "unidex/configuration.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace {

namespace fs = std::filesystem;
using Json = nlohmann::json;


class TestConfiguration {

public:

    TestConfiguration()
    {
        std::string pattern =
            (fs::temp_directory_path()
                / "unidex-config-XXXXXX").string();

        char* directory =
            ::mkdtemp(pattern.data());

        if (!directory) {

            throw std::runtime_error(
                "Cannot create test directory"
            );
        }

        root = directory;

        fs::create_directories(root / "modes");

        write("unidex.json", R"JSON(
        {
            "schema_version": 1,
            "paths": {
                "modes": "modes"
            },
            "processing": {
                "threads": 8,
                "preserve_read_order": true
            },
            "output": {
                "format": "fastq"
            }
        }
        )JSON");

        write("modes/testA.json", R"JSON(
        {
            "schema_version": 1,
            "name": "testA",
            "input": {
                "platform": "illumina"
            },
            "barcodes": {
                "index1": {
                    "indexes": ["shared_plate"]
                },
                "index2": {
                    "indexes": ["plateA"],
                    "matching": {
                        "max_distance": 2
                    }
                }
            }
        }
        )JSON");

        write("modes/testB.json", R"JSON(
        {
            "schema_version": 1,
            "name": "testB",
            "input": {
                "platform": "illumina"
            },
            "barcodes": {
                "index1": {
                    "indexes": ["shared_plate"]
                },
                "index2": {
                    "indexes": ["plateB"]
                }
            }
        }
        )JSON");
    }

    ~TestConfiguration()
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
                "Cannot create test configuration"
            );
        }
    }

    unidex::ConfigurationResolver resolver() const
    {
        unidex::ConfigurationPaths paths;

        paths.installation_root = root;

        return unidex::ConfigurationResolver(
            paths
        );
    }

    fs::path root;
};

}  // anonymous namespace


TEST_CASE(
    "Recursive configuration object merge",
    "[configuration]"
)
{
    const auto base = Json::parse(R"(
    {
        "processing": {
            "threads": 8,
            "preserve_read_order": true
        }
    }
    )");

    const auto overrides = Json::parse(R"(
    {
        "processing": {
            "threads": 32
        }
    }
    )");

    const auto merged =
        unidex::merge_configurations(
            base,
            overrides
        );

    REQUIRE(
        merged["processing"]["threads"] == 32
    );

    REQUIRE(
        merged["processing"]["preserve_read_order"]
        == true
    );
}


TEST_CASE(
    "Arrays replace inherited arrays",
    "[configuration]"
)
{
    const auto base = Json::parse(R"(
    {
        "barcodes": {
            "PCR": {
                "indexes": ["plate1", "plate2"]
            }
        }
    }
    )");

    const auto overrides = Json::parse(R"(
    {
        "barcodes": {
            "PCR": {
                "indexes": []
            }
        }
    }
    )");

    const auto merged =
        unidex::merge_configurations(
            base,
            overrides
        );

    REQUIRE(
        merged["barcodes"]["PCR"]["indexes"]
            .empty()
    );
}


TEST_CASE(
    "Named inline barcode collections are replaced",
    "[configuration]"
)
{
    const auto base = Json::parse(R"(
    {
        "barcodes": {
            "PCR": {
                "sequences": {
                    "A01": "ACGT",
                    "A02": "TGCA"
                },
                "reverse_complement": true
            }
        }
    }
    )");

    const auto overrides = Json::parse(R"(
    {
        "barcodes": {
            "PCR": {
                "sequences": {
                    "B01": "GGCC"
                }
            }
        }
    }
    )");

    const auto merged =
        unidex::merge_configurations(
            base,
            overrides
        );

    const auto& barcode =
        merged["barcodes"]["PCR"];

    REQUIRE(barcode["sequences"].size() == 1);

    REQUIRE(
        barcode["sequences"]["B01"] == "GGCC"
    );

    REQUIRE_FALSE(
        barcode["sequences"].contains("A01")
    );

    REQUIRE(
        barcode["reverse_complement"] == true
    );
}


TEST_CASE(
    "Null explicitly clears inherited values",
    "[configuration]"
)
{
    const auto base =
        Json::parse(R"({"temporary": "/scratch"})");

    const auto overrides =
        Json::parse(R"({"temporary": null})");

    const auto merged =
        unidex::merge_configurations(
            base,
            overrides
        );

    REQUIRE(
        merged["temporary"].is_null()
    );
}


TEST_CASE(
    "Comments are removed recursively",
    "[configuration]"
)
{
    const auto input = Json::parse(R"(
    {
        "_comment": "Top-level comment",
        "processing": {
            "_comment_threads": "Nested comment",
            "threads": 32
        },
        "components": [
            {
                "_comment": "Array comment",
                "type": "barcode"
            }
        ]
    }
    )");

    const auto result =
        unidex::strip_comments(input);

    REQUIRE_FALSE(result.contains("_comment"));

    REQUIRE_FALSE(
        result["processing"]
            .contains("_comment_threads")
    );

    REQUIRE_FALSE(
        result["components"][0]
            .contains("_comment")
    );

    REQUIRE(
        result["processing"]["threads"] == 32
    );
}


TEST_CASE(
    "Duplicate JSON keys are rejected",
    "[configuration]"
)
{
    TestConfiguration temp;

    SECTION("Top-level duplicates") {

        temp.write(
            "invalid.json",
            R"({"threads": 8, "threads": 32})"
        );
    }

    SECTION("Nested duplicates") {

        temp.write(
            "invalid.json",
            R"({"processing":{"threads":8,"threads":32}})"
        );
    }

    REQUIRE_THROWS(
        unidex::load_json_file(
            temp.root / "invalid.json"
        )
    );
}


TEST_CASE(
    "Independent objects can reuse JSON keys",
    "[configuration]"
)
{
    TestConfiguration temp;

    temp.write(
        "valid.json",
        R"({"items":[{"name":"A"},{"name":"B"}]})"
    );

    REQUIRE_NOTHROW(
        unidex::load_json_file(
            temp.root / "valid.json"
        )
    );
}


TEST_CASE(
    "Mode discovery and loading",
    "[configuration]"
)
{
    TestConfiguration temp;

    auto resolver = temp.resolver();

    const auto modes = resolver.list_modes();

    REQUIRE(modes.size() == 2);

    REQUIRE(modes[0] == "testA");

    REQUIRE(modes[1] == "testB");

    REQUIRE(
        resolver.load_mode("testA")["name"]
        == "testA"
    );

    REQUIRE_THROWS(
        resolver.load_mode("missing")
    );

    REQUIRE_THROWS(
        resolver.load_mode("../unidex")
    );
}


TEST_CASE(
    "Single mode configuration merging",
    "[configuration]"
)
{
    TestConfiguration temp;

    temp.write("run.json", R"(
    {
        "run": "test_run",
        "mode": "testA",
        "processing": {
            "threads": 32
        },
        "barcodes": {
            "index2": {
                "matching": {
                    "max_distance": 1
                }
            }
        }
    }
    )");

    auto resolver = temp.resolver();

    const auto run = resolver.merge_run(
        temp.root / "run.json"
    );

    REQUIRE(run.name == "test_run");

    REQUIRE(run.modes.size() == 1);

    const auto& cfg =
        run.modes[0].configuration;

    REQUIRE(
        cfg["processing"]["threads"] == 32
    );

    REQUIRE(
        cfg["processing"]["preserve_read_order"]
        == true
    );

    REQUIRE(
        cfg["barcodes"]["index2"]["indexes"][0]
        == "plateA"
    );

    REQUIRE(
        cfg["barcodes"]["index2"]["matching"]
            ["max_distance"] == 1
    );

    REQUIRE(
        cfg["output"]["format"] == "fastq"
    );
}


TEST_CASE(
    "Multiple modes remain independent",
    "[configuration]"
)
{
    TestConfiguration temp;

    temp.write("run.json", R"(
    {
        "run": "mixed_run",
        "processing": {
            "threads": 40
        },
        "modes": [
            {
                "name": "testA",
                "overrides": {
                    "barcodes": {
                        "index2": {
                            "indexes": ["customA"]
                        }
                    }
                }
            },
            {
                "name": "testB"
            }
        ]
    }
    )");

    auto resolver = temp.resolver();

    const auto run = resolver.merge_run(
        temp.root / "run.json"
    );

    REQUIRE(run.modes.size() == 2);

    const auto& a =
        run.modes[0].configuration;

    const auto& b =
        run.modes[1].configuration;

    REQUIRE(
        a["barcodes"]["index1"]["indexes"][0]
        == "shared_plate"
    );

    REQUIRE(
        b["barcodes"]["index1"]["indexes"][0]
        == "shared_plate"
    );

    REQUIRE(
        a["barcodes"]["index2"]["indexes"][0]
        == "customA"
    );

    REQUIRE(
        b["barcodes"]["index2"]["indexes"][0]
        == "plateB"
    );

    REQUIRE(
        a["processing"]["threads"] == 40
    );

    REQUIRE(
        b["processing"]["threads"] == 40
    );
}


TEST_CASE(
    "CLI overrides have highest priority",
    "[configuration]"
)
{
    TestConfiguration temp;

    temp.write("run.json", R"(
    {
        "run": "test_run",
        "mode": "testA",
        "processing": {
            "threads": 32
        }
    }
    )");

    auto resolver = temp.resolver();

    Json overrides = {
        {
            "processing",
            {{"threads", 64}}
        }
    };

    const auto run = resolver.merge_run(
        temp.root / "run.json",
        overrides
    );

    REQUIRE(
        run.modes[0].configuration
            ["processing"]["threads"] == 64
    );
}


TEST_CASE(
    "Invalid mode selections are rejected",
    "[configuration]"
)
{
    TestConfiguration temp;

    SECTION("Both selection forms") {

        temp.write("run.json", R"(
        {
            "run": "invalid",
            "mode": "testA",
            "modes": [{"name":"testB"}]
        }
        )");
    }

    SECTION("Neither selection form") {

        temp.write("run.json", R"(
        {
            "run": "invalid"
        }
        )");
    }

    SECTION("Repeated modes") {

        temp.write("run.json", R"(
        {
            "run": "invalid",
            "modes": [
                {"name":"testA"},
                {"name":"testA"}
            ]
        }
        )");
    }

    SECTION("Empty mode list") {

        temp.write("run.json", R"(
        {
            "run": "invalid",
            "modes": []
        }
        )");
    }

    auto resolver = temp.resolver();

    REQUIRE_THROWS(
        resolver.merge_run(
            temp.root / "run.json"
        )
    );
}


TEST_CASE(
    "Mode filename and declared name must match",
    "[configuration]"
)
{
    TestConfiguration temp;

    temp.write("modes/testA.json", R"(
    {
        "schema_version": 1,
        "name": "wrong_name"
    }
    )");

    auto resolver = temp.resolver();

    REQUIRE_THROWS(
        resolver.load_mode("testA")
    );
}


TEST_CASE(
    "Unsupported schema versions are rejected",
    "[configuration]"
)
{
    TestConfiguration temp;

    temp.write("run.json", R"(
    {
        "schema_version": 99,
        "run": "test",
        "mode": "testA"
    }
    )");

    auto resolver = temp.resolver();

    REQUIRE_THROWS(
        resolver.merge_run(
            temp.root / "run.json"
        )
    );
}


TEST_CASE(
    "Merged configurations are not execution ready",
    "[configuration]"
)
{
    TestConfiguration temp;

    temp.write("run.json", R"(
    {
        "run": "test",
        "mode": "testA"
    }
    )");

    auto resolver = temp.resolver();

    const auto run = resolver.merge_run(
        temp.root / "run.json"
    );

    const auto summary = run.summary();

    REQUIRE(
        summary["status"]
        == "merged_not_validated"
    );

    REQUIRE(
        summary["execution_ready"] == false
    );
}
