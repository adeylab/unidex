#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>

#include "unidex/index_registry.hpp"

#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <cstdlib>

namespace {

namespace fs = std::filesystem;


// Temporary synthetic registry.

class TestRegistry {
public:

    TestRegistry()
    {
        std::string pattern =
            (fs::temp_directory_path()
                / "unidex-index-XXXXXX").string();

        char* directory =
            ::mkdtemp(pattern.data());

        if (!directory) {

            throw std::runtime_error(
                "Could not create temporary test directory"
            );
        }

        root = directory;
    }

    ~TestRegistry()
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
                "Failed to create test index file"
            );
        }
    }

    fs::path root;
};

}  // anonymous namespace


TEST_CASE(
    "Sequence normalization",
    "[indexes]"
)
{
    REQUIRE(
        unidex::normalize_sequence("acgtn")
        == "ACGTN"
    );

    REQUIRE_THROWS(
        unidex::normalize_sequence("ACGTX")
    );

    REQUIRE_THROWS(
        unidex::normalize_sequence("")
    );
}


TEST_CASE(
    "Reverse complement",
    "[indexes]"
)
{
    REQUIRE(
        unidex::reverse_complement("ACGTTAAG")
        == "CTTAACGT"
    );

    REQUIRE(
        unidex::reverse_complement("ACGTN")
        == "NACGT"
    );
}


TEST_CASE(
    "Registry discovery supports txt and tsv",
    "[indexes]"
)
{
    TestRegistry temp;

    temp.write("plate1.tsv", "id\tsequence\n" "A01\tACGT\n");

    temp.write("plate2.txt", "sequence\n" "TGCA\n");

    temp.write("README.md", "Not an index\n");

    unidex::IndexRegistry registry(temp.root);

    const auto names =
        registry.list_indexes();

    REQUIRE(names.size() == 2);

    REQUIRE(names[0] == "plate1");
    REQUIRE(names[1] == "plate2");
}


TEST_CASE(
    "Sequence-only index files",
    "[indexes]"
)
{
    TestRegistry temp;

    temp.write(
        "test.txt",
        "sequence\n" "# comment\nACGT\nTGCA\n\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"test"};

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 2);

    REQUIRE(result.length_counts.at(4) == 2);

    REQUIRE_FALSE(result.has_complete_ids());

    REQUIRE_THROWS(
        result.validate_representation("id")
    );

    REQUIRE_NOTHROW(
        result.validate_representation("sequence")
    );
}


TEST_CASE(
    "Named index files",
    "[indexes]"
)
{
    TestRegistry temp;

    temp.write(
        "plate1.tsv",
        "id\tsequence\n" "A01\tACGT\nA02\tTGCA\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"plate1"};

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 2);

    REQUIRE(result.has_complete_ids());

    REQUIRE(result.has_unique_local_ids());

    REQUIRE(result.has_unique_qualified_ids());

    REQUIRE(
        result.entries[0].origins[0].id.value()
        == "A01"
    );
}


TEST_CASE(
    "Well IDs can be repeated across plates",
    "[indexes]"
)
{
    TestRegistry temp;

    temp.write(
        "plate1.tsv",
        "id\tsequence\n" "A01\tACGT\n"
    );

    temp.write(
        "plate2.tsv",
        "id\tsequence\n" "A01\tTGCA\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {
        "plate1",
        "plate2"
    };

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 2);

    REQUIRE(result.has_complete_ids());

    REQUIRE_FALSE(
        result.has_unique_local_ids()
    );

    REQUIRE(
        result.has_unique_qualified_ids()
    );

    REQUIRE_THROWS(
        result.validate_representation("id")
    );

    REQUIRE_NOTHROW(
        result.validate_representation(
            "qualified_id"
        )
    );
}


TEST_CASE(
    "Conflicting IDs within one file are rejected",
    "[indexes]"
)
{
    TestRegistry temp;

    temp.write(
        "test.tsv",
        "id\tsequence\n" "A01\tACGT\nA01\tTGCA\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"test"};

    REQUIRE_THROWS_WITH(
        registry.load(options),
        "Conflicting barcode identifier: test:A01"
    );
}


TEST_CASE(
    "Duplicate sequences preserve source provenance",
    "[indexes]"
)
{
    TestRegistry temp;

    temp.write(
        "plate1.tsv",
        "id\tsequence\n" "A01\tACGT\n"
    );

    temp.write(
        "plate2.tsv",
        "id\tsequence\n" "B01\tACGT\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {
        "plate1",
        "plate2"
    };

    const auto result = registry.load(options);

    REQUIRE(result.input_entries == 2);

    REQUIRE(result.entries.size() == 1);

    REQUIRE(result.duplicate_entries == 1);

    REQUIRE(
        result.entries[0].origins.size() == 2
    );

    REQUIRE_FALSE(
        result.has_unique_local_ids()
    );

    REQUIRE_FALSE(
        result.has_unique_qualified_ids()
    );

    REQUIRE_NOTHROW(
        result.validate_representation("sequence")
    );
}


TEST_CASE(
    "Inline sequence arrays and variable lengths",
    "[indexes]"
)
{
    TestRegistry temp;

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.sequences =
        nlohmann::json::array({
            "ACGT",
            "TGCATG"
        });

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 2);

    REQUIRE(result.length_counts.size() == 2);

    REQUIRE(result.length_counts.at(4) == 1);
    REQUIRE(result.length_counts.at(6) == 1);
}


TEST_CASE(
    "Inline named sequences",
    "[indexes]"
)
{
    TestRegistry temp;

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.sequences = {

        {"A01", "ACGT"},

        {"A02", "TGCA"}
    };

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 2);

    REQUIRE(result.has_complete_ids());

    REQUIRE(result.has_unique_local_ids());
}


TEST_CASE(
    "Combining file and inline sequences",
    "[indexes]"
)
{
    TestRegistry temp;

    temp.write(
        "test.txt",
        "sequence\n" "ACGT\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"test"};

    options.sequences =
        nlohmann::json::array({
            "ACGT",
            "TGCA"
        });

    const auto result = registry.load(options);

    REQUIRE(result.input_entries == 3);

    REQUIRE(result.entries.size() == 2);

    REQUIRE(result.duplicate_entries == 1);
}


TEST_CASE(
    "Canonical sequence is preserved after RC",
    "[indexes]"
)
{
    TestRegistry temp;

    temp.write(
        "test.txt",
        "sequence\n" "ACGTTAAG\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"test"};

    options.reverse_complement = true;

    const auto result = registry.load(options);

    REQUIRE(
        result.entries[0].canonical_sequence
        == "ACGTTAAG"
    );

    REQUIRE(
        result.entries[0].matching_sequence
        == "CTTAACGT"
    );
}


TEST_CASE(
    "Custom index paths",
    "[indexes]"
)
{
    TestRegistry temp;

    temp.write(
        "custom.tsv",
        "id\tsequence\n" "A01\tACGT\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {
        (temp.root / "custom.tsv").string()
    };

    REQUIRE(
        registry.load(options).entries.size()
        == 1
    );

    options.allow_custom_paths = false;

    REQUIRE_THROWS(
        registry.load(options)
    );
}


TEST_CASE(
    "Missing index set produces an error",
    "[indexes]"
)
{
    TestRegistry temp;

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"missing"};

    REQUIRE_THROWS(
        registry.load(options)
    );
}


TEST_CASE(
    "Ambiguous registry filenames are rejected",
    "[indexes]"
)
{
    TestRegistry temp;

    temp.write("test.tsv", "sequence\n" "ACGT\n");

    temp.write("test.txt", "sequence\n" "TGCA\n");

    unidex::IndexRegistry registry(temp.root);

    REQUIRE_THROWS(
        registry.list_indexes()
    );

    REQUIRE_THROWS(
        registry.resolve("test")
    );
}


TEST_CASE(
    "Malformed index files are rejected",
    "[indexes]"
)
{
    TestRegistry temp;

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"test"};

    SECTION("Invalid nucleotide") {

        temp.write(
            "test.txt",
            "ACGTX\n"
        );
    }

    SECTION("Legacy three-column format") {

        temp.write(
            "test.txt",
            "A01\t1\tACGT\n"
        );
    }

    SECTION("Inconsistent column count") {

        temp.write(
            "test.txt",
            "ACGT\nA02\tTGCA\n"
        );
    }

    SECTION("Empty file") {

        temp.write(
            "test.txt",
            "# Empty whitelist\n"
        );
    }

    REQUIRE_THROWS(
        registry.load(options)
    );
}


TEST_CASE(
    "Empty resolved whitelist is rejected",
    "[indexes]"
)
{
    TestRegistry temp;

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    REQUIRE_THROWS(
        registry.load(options)
    );
}


TEST_CASE(
    "Select specific barcode IDs from an index set",
    "[indexes][selection]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "id\tsequence\n" "A01\tACGT\n"
        "A02\tTGCA\n"
        "A03\tGGCC\n"
        "A04\tTTAA\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {
        unidex::IndexSelection(
            "plate",
            {"A01", "A03"}
        )
    };

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 2);

    REQUIRE(result.entries[0].canonical_sequence == "ACGT");
    REQUIRE(result.entries[1].canonical_sequence == "GGCC");

    REQUIRE(result.selections.size() == 1);

    REQUIRE(
        result.selections[0].available_entries == 4
    );

    REQUIRE(
        result.selections[0].selected_entries == 2
    );

    REQUIRE(result.has_unique_local_ids());
}


TEST_CASE(
    "Select wells across multiple plates",
    "[indexes][selection]"
)
{
    TestRegistry temp;

    temp.write(
        "plate1.tsv",
        "id\tsequence\n" "A01\tACGT\n"
        "A02\tTGCA\n"
    );

    temp.write(
        "plate2.tsv",
        "id\tsequence\n" "A01\tGGCC\n"
        "A02\tTTAA\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {
        unidex::IndexSelection("plate1", {"A01"}),
        unidex::IndexSelection("plate2", {"A01"})
    };

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 2);

    REQUIRE_FALSE(result.has_unique_local_ids());

    REQUIRE(result.has_unique_qualified_ids());
}


TEST_CASE(
    "Combine an entire plate with a selected subset",
    "[indexes][selection]"
)
{
    TestRegistry temp;

    temp.write(
        "plate1.tsv",
        "id\tsequence\n" "A01\tACGT\n"
        "A02\tTGCA\n"
    );

    temp.write(
        "plate2.tsv",
        "id\tsequence\n" "A01\tGGCC\n"
        "A02\tTTAA\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {
        "plate1",
        unidex::IndexSelection("plate2", {"A02"})
    };

    options.sequences =
        nlohmann::json::array({"AGTC"});

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 4);
}


TEST_CASE(
    "Repeated selections from the same index file",
    "[indexes][selection]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "id\tsequence\n" "A01\tACGT\n"
        "A02\tTGCA\n"
        "A03\tGGCC\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {
        unidex::IndexSelection(
            "plate",
            {"A01", "A02"}
        ),
        unidex::IndexSelection(
            "plate",
            {"A02", "A03"}
        )
    };

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 3);

    REQUIRE(result.input_entries == 3);

    REQUIRE(result.duplicate_entries == 0);
}


TEST_CASE(
    "Selected barcodes retain orientation settings",
    "[indexes][selection]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "id\tsequence\n" "A01\tACGTTAAG\n"
        "A02\tTGCATGCA\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {
        unidex::IndexSelection("plate", {"A01"})
    };

    options.reverse_complement = true;

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 1);

    REQUIRE(
        result.entries[0].canonical_sequence
        == "ACGTTAAG"
    );

    REQUIRE(
        result.entries[0].matching_sequence
        == "CTTAACGT"
    );
}


TEST_CASE(
    "Invalid barcode subset selections are rejected",
    "[indexes][selection]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "id\tsequence\n" "A01\tACGT\n"
        "A02\tTGCA\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    SECTION("Unknown identifier") {

        options.indexes = {
            unidex::IndexSelection(
                "plate",
                {"A01", "H12"}
            )
        };

        REQUIRE_THROWS_WITH(
            registry.load(options),
            "Unknown selected barcode ID: plate:H12"
        );
    }

    SECTION("Empty selection") {

        options.indexes = {
            unidex::IndexSelection(
                "plate",
                {}
            )
        };

        REQUIRE_THROWS(registry.load(options));
    }

    SECTION("Repeated identifier") {

        options.indexes = {
            unidex::IndexSelection(
                "plate",
                {"A01", "A01"}
            )
        };

        REQUIRE_THROWS(registry.load(options));
    }

    SECTION("Sequence-only file") {

        temp.write(
            "unnamed.txt",
            "sequence\n" "ACGT\nTGCA\n"
        );

        options.indexes = {
            unidex::IndexSelection(
                "unnamed",
                {"A01"}
            )
        };

        REQUIRE_THROWS(registry.load(options));
    }

    SECTION("Identifiers are case-sensitive") {

        options.indexes = {
            unidex::IndexSelection(
                "plate",
                {"a01"}
            )
        };

        REQUIRE_THROWS(registry.load(options));
    }
}


TEST_CASE(
    "Subset selection does not hide invalid source IDs",
    "[indexes][selection]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "id\tsequence\n" "A01\tACGT\n"
        "A02\tTGCA\n"
        "A02\tGGCC\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {
        unidex::IndexSelection(
            "plate",
            {"A01"}
        )
    };

    REQUIRE_THROWS_WITH(
        registry.load(options),
        "Conflicting barcode identifier: plate:A02"
    );
}


TEST_CASE(
    "Index columns are identified by name",
    "[indexes][headers]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "sequence\tbatch\tid\tultima_id\n"
        "ACGT\tbatch one\tA01\tZ0001\n"
        "TGCA\tbatch two\tA02\tZ0002\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"plate"};

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 2);

    CHECK(
        result.entries[0].canonical_sequence
        == "ACGT"
    );

    const auto& origin =
        result.entries[0].origins[0];

    CHECK(origin.id.value() == "A01");

    CHECK(
        origin.metadata.at("ultima_id")
        == "Z0001"
    );

    CHECK(
        origin.metadata.at("batch")
        == "batch one"
    );
}


TEST_CASE(
    "Index column names can be configured",
    "[indexes][headers]"
)
{
    TestRegistry temp;

    temp.write(
        "custom.tsv",
        "vendor\twell\tprimer\n"
        "Z0001\tA01\tACGT\n"
        "Z0002\tA02\tTGCA\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {

        unidex::IndexSelection(
            "custom",
            {"A02"}
        )
    };

    options.columns.id = "well";

    options.columns.sequence = "primer";

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 1);

    CHECK(
        result.entries[0].canonical_sequence
        == "TGCA"
    );

    CHECK(
        result.entries[0].origins[0].id.value()
        == "A02"
    );

    CHECK(
        result.entries[0]
            .origins[0]
            .metadata.at("vendor")
        == "Z0002"
    );
}


TEST_CASE(
    "Optional index metadata may be empty",
    "[indexes][headers]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "id\tsequence\tbatch\tultima_id\n"
        "A01\tACGT\t\tZ0001\n"
        "A02\tTGCA\tbatch2\t\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"plate"};

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 2);

    CHECK(
        result.entries[0]
            .origins[0]
            .metadata.at("batch").empty()
    );

    CHECK(
        result.entries[1]
            .origins[0]
            .metadata.at("ultima_id").empty()
    );
}


TEST_CASE(
    "Metadata provenance survives sequence deduplication",
    "[indexes][headers]"
)
{
    TestRegistry temp;

    temp.write(
        "plate1.tsv",
        "id\tsequence\tultima_id\n"
        "A01\tACGT\tZ0001\n"
    );

    temp.write(
        "plate2.tsv",
        "id\tsequence\tultima_id\n"
        "B01\tACGT\tZ0002\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"plate1", "plate2"};

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 1);

    const auto& origins =
        result.entries[0].origins;

    REQUIRE(origins.size() == 2);

    CHECK(
        origins[0].metadata.at("ultima_id")
        == "Z0001"
    );

    CHECK(
        origins[1].metadata.at("ultima_id")
        == "Z0002"
    );
}


TEST_CASE(
    "Headerless index files are rejected",
    "[indexes][headers]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "A01\tACGT\n"
        "A02\tTGCA\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"plate"};

    CHECK_THROWS(registry.load(options));
}


TEST_CASE(
    "Duplicate index column names are rejected",
    "[indexes][headers]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "id\tsequence\tid\n"
        "A01\tACGT\tB01\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"plate"};

    CHECK_THROWS(registry.load(options));
}


TEST_CASE(
    "Conflicting metadata for one index ID is rejected",
    "[indexes][headers]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "id\tsequence\tultima_id\n"
        "A01\tACGT\tZ0001\n"
        "A01\tACGT\tZ0002\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {"plate"};

    CHECK_THROWS(registry.load(options));
}


TEST_CASE(
    "Subset selection retains index metadata and orientation",
    "[indexes][headers]"
)
{
    TestRegistry temp;

    temp.write(
        "plate.tsv",
        "ultima_id\tsequence\tid\n"
        "Z0001\tACGTTAAG\tA01\n"
        "Z0002\tTGCATGCA\tA02\n"
    );

    unidex::IndexRegistry registry(temp.root);

    unidex::IndexLoadOptions options;

    options.indexes = {

        unidex::IndexSelection(
            "plate",
            {"A01"}
        )
    };

    options.reverse_complement = true;

    const auto result = registry.load(options);

    REQUIRE(result.entries.size() == 1);

    CHECK(
        result.entries[0].canonical_sequence
        == "ACGTTAAG"
    );

    CHECK(
        result.entries[0].matching_sequence
        == "CTTAACGT"
    );

    CHECK(
        result.entries[0]
            .origins[0]
            .metadata.at("ultima_id")
        == "Z0001"
    );
}
