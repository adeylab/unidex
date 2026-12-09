#include <catch2/catch_test_macros.hpp>

#include "unidex/barcode_representation.hpp"

#include <utility>

namespace {

using namespace unidex;


ResolvedBarcode sequence_role()
{
    ResolvedBarcode role;

    role.role = "LIG";
    role.source_type = "sequence";

    role.configuration = {
        {"output_representation", "sequence"}
    };

    BarcodeSet whitelist;

    whitelist.reverse_complemented = true;

    whitelist.entries = {

        {
            "GTCTTAACGT",
            "ACGTTAAGAC",
            {
                {
                    "i7_TruLig_plate1",
                    "A01",
                    1
                }
            }
        },

        {
            "AAAAAAAAAA",
            "TTTTTTTTTT",
            {
                {
                    "i7_TruLig_plate1",
                    "A02",
                    2
                }
            }
        }
    };

    role.whitelist = std::move(whitelist);

    return role;
}


ResolvedBarcode metadata_role()
{
    ResolvedBarcode role;

    role.role = "PCR";
    role.source_type = "alignment_tag";

    role.configuration = {
        {"output_representation", "id"}
    };

    return role;
}


ResolvedMode make_mode()
{
    ResolvedMode mode;

    mode.name = "test";

    mode.barcodes.emplace(
        "LIG",
        sequence_role()
    );

    mode.barcodes.emplace(
        "PCR",
        metadata_role()
    );

    return mode;
}


AssignedBarcode lig_assignment()
{
    AssignedBarcode barcode;

    barcode.role = "LIG";
    barcode.stream = "R1";

    barcode.observed_sequence =
        "ACGTTAAGAT";

    barcode.matching_sequence =
        "ACGTTAAGAC";

    barcode.barcode_index = 0;

    barcode.distance = 1;

    return barcode;
}


AssignedBarcode pcr_assignment()
{
    AssignedBarcode barcode;

    barcode.role = "PCR";
    barcode.stream = "R1";

    barcode.observed_sequence = "Z0018";
    barcode.matching_sequence = "Z0018";

    barcode.metadata = true;

    return barcode;
}

} // anonymous namespace


TEST_CASE(
    "All sequence barcode representations are available",
    "[barcode_representation][output]"
)
{
    BarcodeRepresentationResolver resolver(
        make_mode()
    );

    const auto barcode =
        lig_assignment();

    CHECK(
        resolver.represent(barcode)
        == "ACGTTAAGAC"
    );

    CHECK(
        resolver.represent(
            barcode,
            BarcodeRepresentation::Sequence
        )
        == "ACGTTAAGAC"
    );

    CHECK(
        resolver.represent(
            barcode,
            BarcodeRepresentation::CanonicalSequence
        )
        == "GTCTTAACGT"
    );

    CHECK(
        resolver.represent(
            barcode,
            BarcodeRepresentation::ObservedSequence
        )
        == "ACGTTAAGAT"
    );

    CHECK(
        resolver.represent(
            barcode,
            BarcodeRepresentation::Id
        )
        == "A01"
    );

    CHECK(
        resolver.represent(
            barcode,
            BarcodeRepresentation::QualifiedId
        )
        == "i7_TruLig_plate1:A01"
    );

    CHECK(
        resolver.identity(barcode)
        == "GTCTTAACGT"
    );
}


TEST_CASE(
    "Metadata barcodes retain their original identifiers",
    "[barcode_representation][output]"
)
{
    BarcodeRepresentationResolver resolver(
        make_mode()
    );

    const auto barcode =
        pcr_assignment();

    CHECK(
        resolver.represent(barcode)
        == "Z0018"
    );

    CHECK(
        resolver.identity(barcode)
        == "Z0018"
    );

    CHECK_THROWS(
        resolver.represent(
            barcode,
            BarcodeRepresentation::Sequence
        )
    );

    CHECK_THROWS(
        resolver.represent(
            barcode,
            BarcodeRepresentation::QualifiedId
        )
    );
}


TEST_CASE(
    "Repeated local IDs require qualified representation",
    "[barcode_representation][output]"
)
{
    auto mode = make_mode();

    auto& entries =
        mode.barcodes.at("LIG")
            .whitelist->entries;

    entries[1].origins[0].source =
        "i7_TruLig_plate2";

    entries[1].origins[0].id =
        "A01";

    BarcodeRepresentationResolver resolver(mode);

    CHECK_THROWS(
        resolver.represent(
            lig_assignment(),
            BarcodeRepresentation::Id
        )
    );

    CHECK(
        resolver.represent(
            lig_assignment(),
            BarcodeRepresentation::QualifiedId
        )
        == "i7_TruLig_plate1:A01"
    );
}


TEST_CASE(
    "Ambiguous provenance cannot be silently assigned an ID",
    "[barcode_representation][output]"
)
{
    auto mode = make_mode();

    auto& entry =
        mode.barcodes.at("LIG")
            .whitelist->entries[0];

    entry.origins.push_back({

        "other_plate",

        "B01",

        1
    });

    BarcodeRepresentationResolver resolver(mode);

    CHECK(
        resolver.represent(lig_assignment())
        == "ACGTTAAGAC"
    );

    CHECK_THROWS(
        resolver.represent(
            lig_assignment(),
            BarcodeRepresentation::Id
        )
    );

    CHECK_THROWS(
        resolver.represent(
            lig_assignment(),
            BarcodeRepresentation::QualifiedId
        )
    );
}


TEST_CASE(
    "Sequence-only registries cannot emit barcode IDs",
    "[barcode_representation][output]"
)
{
    auto mode = make_mode();

    auto& entries =
        mode.barcodes.at("LIG")
            .whitelist->entries;

    for (auto& entry : entries) {

        for (auto& origin : entry.origins) {

            origin.id.reset();
        }
    }

    BarcodeRepresentationResolver resolver(mode);

    CHECK(
        resolver.represent(lig_assignment())
        == "ACGTTAAGAC"
    );

    CHECK_THROWS(
        resolver.represent(
            lig_assignment(),
            BarcodeRepresentation::Id
        )
    );
}


TEST_CASE(
    "Observed errors do not change corrected barcode identity",
    "[barcode_representation][output]"
)
{
    BarcodeRepresentationResolver resolver(
        make_mode()
    );

    auto a = lig_assignment();

    auto b = a;

    b.observed_sequence = "ACGTTAAG";

    CHECK(
        resolver.identity(a)
        == resolver.identity(b)
    );

    CHECK(
        resolver.represent(
            a,
            BarcodeRepresentation::ObservedSequence
        )
        != resolver.represent(
            b,
            BarcodeRepresentation::ObservedSequence
        )
    );

    CHECK(
        resolver.represent(a)
        == resolver.represent(b)
    );
}


TEST_CASE(
    "Representation lookup does not depend on matcher index ordering",
    "[barcode_representation][output]"
)
{
    BarcodeRepresentationResolver resolver(
        make_mode()
    );

    auto barcode = lig_assignment();

    barcode.barcode_index = 999;

    CHECK(
        resolver.represent(barcode)
        == "ACGTTAAGAC"
    );
}


TEST_CASE(
    "Invalid assigned barcode identities are rejected",
    "[barcode_representation][output]"
)
{
    BarcodeRepresentationResolver resolver(
        make_mode()
    );

    auto barcode = lig_assignment();

    barcode.matching_sequence =
        "CCCCCCCCCC";

    CHECK_THROWS(
        resolver.represent(barcode)
    );

    barcode = lig_assignment();

    barcode.metadata = true;

    CHECK_THROWS(
        resolver.represent(barcode)
    );

    barcode = lig_assignment();

    barcode.role = "unknown";

    CHECK_THROWS(
        resolver.represent(barcode)
    );
}


TEST_CASE(
    "Barcode representation names round trip",
    "[barcode_representation][output]"
)
{
    for (
        const std::string name : {

            "sequence",

            "canonical_sequence",

            "observed_sequence",

            "id",

            "qualified_id"
        }
    ) {

        CHECK(
            name ==
            barcode_representation_name(
                parse_barcode_representation(name)
            )
        );
    }

    CHECK_THROWS(
        parse_barcode_representation("unknown")
    );
}


#include "unidex/barcode_combination.hpp"


TEST_CASE(
    "Structured barcode identities avoid separator collisions",
    "[barcode_representation][output]"
)
{
    const BarcodeCombinationKey a = {
        "ACG", "TT"
    };

    const BarcodeCombinationKey b = {
        "ACGT", "T"
    };

    CHECK(a != b);

    CHECK(
        join_output_values(a, "")
        == join_output_values(b, "")
    );

    CHECK(
        join_output_values(a, "-")
        != join_output_values(b, "-")
    );

    std::map<
        BarcodeCombinationKey,
        std::uint64_t
    > counters;

    ++counters[a];
    ++counters[b];

    CHECK(counters.size() == 2);

    CHECK(counters.at(a) == 1);

    CHECK(counters.at(b) == 1);
}


TEST_CASE(
    "Formatted barcode combinations preserve configured role order",
    "[barcode_representation][output]"
)
{
    BarcodeRepresentationResolver resolver(
        make_mode()
    );

    AssayResult result;

    result.status = AssayStatus::Assigned;

    result.barcodes.emplace(
        "PCR",
        pcr_assignment()
    );

    result.barcodes.emplace(
        "LIG",
        lig_assignment()
    );

    const std::vector<std::string> roles = {
        "PCR", "LIG"
    };

    CHECK(
        format_barcode_combination(
            result,
            resolver,
            roles,
            "-"
        )
        == "Z0018-ACGTTAAGAC"
    );

    const auto key =
        barcode_combination_key(
            result,
            resolver,
            roles
        );

    REQUIRE(key.size() == 2);

    CHECK(key[0] == "Z0018");

    CHECK(key[1] == "GTCTTAACGT");

    result.status =
        AssayStatus::InvalidArchitecture;

    CHECK_THROWS(
        barcode_combination_key(
            result,
            resolver,
            roles
        )
    );
}
