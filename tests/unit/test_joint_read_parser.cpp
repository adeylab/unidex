#include <catch2/catch_test_macros.hpp>

#include "unidex/joint_read_parser.hpp"

#include <algorithm>
#include <functional>
#include <memory>
#include <random>
#include <string>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

using namespace unidex;


ReadComponent barcode(
    const std::string& id,
    const std::vector<std::string>& references,
    std::vector<std::size_t> observed_lengths,
    std::size_t radius = 1
)
{
    AdaptiveMatcherOptions options;

    options.matching = {
        BarcodeDistanceMetric::Edit,
        radius
    };

    ReadComponent result;

    result.id = id;

    result.type = ReadComponentType::Barcode;

    result.observed_lengths =
        std::move(observed_lengths);

    result.barcode_matcher =
        std::make_shared<AdaptiveBarcodeMatcher>(
            references,
            options
        );

    return result;
}


ReadComponent adapter(
    const std::string& id,
    const std::vector<std::string>& references,
    std::size_t radius = 1
)
{
    AdapterMatcherOptions options;

    options.metric =
        BarcodeDistanceMetric::Edit;

    options.maximum_distance = radius;

    options.minimum_overlap =
        references.front().size();

    ReadComponent result;

    result.id = id;

    result.type = ReadComponentType::Adapter;

    result.adapter_matcher =
        std::make_shared<AdapterMatcher>(
            references,
            options
        );

    return result;
}


ReadComponent fixed(
    const std::string& id,
    ReadComponentType type,
    std::size_t length
)
{
    ReadComponent result;

    result.id = id;

    result.type = type;

    result.fixed_length = length;

    return result;
}


ReadComponent insert(
    std::size_t minimum_length = 1
)
{
    ReadComponent result;

    result.id = "insert";

    result.type = ReadComponentType::Insert;

    result.minimum_length = minimum_length;

    return result;
}


std::string observed_sequence(
    const ParsedComponent& component,
    const std::string& read
)
{
    return read.substr(
        component.begin,
        component.length()
    );
}


// Representative sciMET Ultima structure.
//
// These are synthetic test reads using the known
// adapter sequences and example matching-orientation
// barcodes, not a production assay configuration.

const std::string prefix =
    "AAGCAGAAGACGGCATACGAGAT";

const std::string ligation =
    "ACGTTAAGAC";

const std::string internal_adapter =
    "GTGACTGGAGTTCAGAGTGTGCTCTTCCGATCT";

const std::string tn5 =
    "GAACCGCG";

const std::string mosaic =
    "AGATGTGTATAAGAGATAG";

const std::string genomic =
    "TCGATGACCTAGTCCGATGCTAACGTACGATCGT";


std::vector<ReadComponent> ultima_components()
{
    return {

        adapter("prefix", {prefix}, 2),

        barcode(
            "LIG",
            {ligation, "GGTTACCGAA"},
            {9, 10, 11},
            1
        ),

        adapter(
            "internal",
            {internal_adapter},
            2
        ),

        barcode(
            "TN5",
            {tn5, "AGGTTATA"},
            {7, 8, 9},
            1
        ),

        adapter(
            "mosaic",
            {mosaic},
            2
        ),

        insert(25)
    };
}


std::string exact_ultima_read()
{
    return prefix
        + ligation
        + internal_adapter
        + tn5
        + mosaic
        + genomic;
}

} // anonymous namespace


TEST_CASE(
    "Complete prescribed Ultima architecture is recognized",
    "[parser][architecture]"
)
{
    JointReadParser parser(
        ultima_components()
    );

    const auto read =
        exact_ultima_read();

    const auto result =
        parser.parse(read);

    REQUIRE(result.assigned());

    REQUIRE(result.total_distance == 0);

    REQUIRE(result.components.size() == 6);

    REQUIRE(
        result.components[1].barcode->barcode_index
        == 0
    );

    REQUIRE(
        result.components[3].barcode->barcode_index
        == 0
    );

    REQUIRE(
        observed_sequence(
            result.components.back(),
            read
        ) == genomic
    );

    REQUIRE(
        result.components.front().begin == 0
    );

    REQUIRE(
        result.components.back().end == read.size()
    );

    for (
        std::size_t i = 1;
        i < result.components.size();
        ++i
    ) {

        REQUIRE(
            result.components[i - 1].end
            == result.components[i].begin
        );
    }
}


TEST_CASE(
    "Joint inference recovers barcode deletions and insertions",
    "[parser][architecture]"
)
{
    auto observed_lig = ligation;

    auto observed_tn5 = tn5;

    SECTION("Ligation deletion") {

        observed_lig.erase(4, 1);
    }

    SECTION("Tn5 insertion") {

        observed_tn5.insert(4, 1, 'T');
    }

    SECTION("One error in each barcode") {

        observed_lig.erase(4, 1);

        observed_tn5.insert(4, 1, 'T');
    }

    const auto read =
        prefix
        + observed_lig
        + internal_adapter
        + observed_tn5
        + mosaic
        + genomic;

    JointReadParser parser(
        ultima_components()
    );

    const auto result =
        parser.parse(read);

    REQUIRE(result.assigned());

    REQUIRE(
        result.components[1].barcode->barcode_index
        == 0
    );

    REQUIRE(
        result.components[3].barcode->barcode_index
        == 0
    );

    REQUIRE(
        observed_sequence(
            result.components.back(),
            read
        ) == genomic
    );

    const std::size_t expected_distance =
        (observed_lig != ligation)
        + (observed_tn5 != tn5);

    REQUIRE(
        result.total_distance == expected_distance
    );
}


TEST_CASE(
    "Required components cannot be skipped or reordered",
    "[parser][architecture]"
)
{
    JointReadParser parser(
        ultima_components()
    );

    std::string read;

    SECTION("Missing internal adapter") {

        read =
            prefix
            + ligation
            + tn5
            + mosaic
            + genomic;
    }

    SECTION("Missing mosaic end") {

        read =
            prefix
            + ligation
            + internal_adapter
            + tn5
            + genomic;
    }

    SECTION("Missing prefix adapter") {

        read =
            ligation
            + internal_adapter
            + tn5
            + mosaic
            + genomic;
    }

    SECTION("Incorrect barcode order") {

        read =
            prefix
            + tn5
            + internal_adapter
            + ligation
            + mosaic
            + genomic;
    }

    SECTION("Unexpected intervening sequence") {

        read =
            prefix
            + ligation
            + std::string(20, 'C')
            + internal_adapter
            + tn5
            + mosaic
            + genomic;
    }

    const auto result =
        parser.parse(read);

    REQUIRE(
        result.status
        == ReadParseStatus::NoValidArchitecture
    );

    REQUIRE(result.components.empty());

    REQUIRE(result.failed_component.has_value());
}


TEST_CASE(
    "Component correction limits are independent hard constraints",
    "[parser][architecture]"
)
{
    JointReadParser parser(
        ultima_components()
    );

    SECTION("Invalid ligation barcode") {

        const auto read =
            prefix
            + std::string(10, 'C')
            + internal_adapter
            + tn5
            + mosaic
            + genomic;

        const auto result =
            parser.parse(read);

        REQUIRE_FALSE(result.assigned());

        REQUIRE(result.components.empty());
    }

    SECTION("Invalid internal adapter") {

        const auto read =
            prefix
            + ligation
            + std::string(
                internal_adapter.size(), 'C'
            )
            + tn5
            + mosaic
            + genomic;

        const auto result =
            parser.parse(read);

        REQUIRE_FALSE(result.assigned());

        REQUIRE(result.components.empty());
    }
}


TEST_CASE(
    "Equivalent internal boundaries are not biological ambiguity",
    "[parser][architecture]"
)
{
    // Seven observed A bases represent an eight-base
    // barcode-plus-adapter structure with one deletion.
    //
    // The deletion can be attributed to either
    // component, without changing the corrected barcode
    // or the resulting genomic insert.

    JointReadParser parser({

        barcode("BC", {"AAAA"}, {3, 4}, 1),

        adapter("AD", {"AAAA"}, 1),

        insert(4)
    });

    const std::string read =
        "AAAAAAACCCC";

    const auto result =
        parser.parse(read);

    REQUIRE(result.assigned());

    REQUIRE(result.total_distance == 1);

    REQUIRE(
        result.components[0].barcode->barcode_index
        == 0
    );

    REQUIRE(
        observed_sequence(
            result.components.back(),
            read
        ) == "CCCC"
    );

    REQUIRE(result.equivalent_extensions > 0);
}


TEST_CASE(
    "Observed barcode output can make internal boundaries ambiguous",
    "[parser][architecture]"
)
{
    auto bc =
        barcode("BC", {"AAAA"}, {3, 4}, 1);

    bc.equivalence =
        ComponentEquivalence::ObservedSequence;

    JointReadParser parser({

        bc,

        adapter("AD", {"AAAA"}, 1),

        insert(4)
    });

    const auto result =
        parser.parse("AAAAAAACCCC");

    REQUIRE(
        result.status
        == ReadParseStatus::AmbiguousBoundary
    );

    REQUIRE(result.total_distance == 1);

    REQUIRE(result.components.empty());
}


TEST_CASE(
    "Locally ambiguous barcode cannot be silently rescued",
    "[parser][architecture]"
)
{
    // AAA is equally close to AAAA and AAAC.
    // The complete architecture also admits an exact
    // AAAA interpretation with one adapter deletion.
    //
    // The equally optimal ambiguous barcode
    // interpretation must not be discarded.

    JointReadParser parser({

        barcode(
            "BC",
            {"AAAA", "AAAC"},
            {3, 4},
            1
        ),

        adapter("AD", {"AAAA"}, 1),

        insert(4)
    });

    const auto result =
        parser.parse("AAAAAAACCCC");

    REQUIRE(
        result.status
        == ReadParseStatus::AmbiguousBarcode
    );

    REQUIRE(result.total_distance == 1);

    REQUIRE(result.components.empty());
}


TEST_CASE(
    "Distinct optimal barcode identities are rejected",
    "[parser][architecture]"
)
{
    JointReadParser parser({

        barcode(
            "BC",
            {"ACG", "ACGT"},
            {3, 4},
            0
        ),

        adapter("AD", {"TTTT"}, 1),

        insert(4)
    });

    // Four Ts after ACG:
    // ACG + TTTT + CCCC is exact.
    // ACGT requires an adapter correction.

    const auto exact =
        parser.parse("ACGTTTTCCCC");

    REQUIRE(exact.assigned());

    REQUIRE(exact.total_distance == 0);

    REQUIRE(
        exact.components[0].barcode->barcode_index
        == 0
    );

    // Five Ts after ACG:
    // ACG  + TTTT + TCCCC
    // ACGT + TTTT + CCCC
    //
    // Both are exact and have different identities
    // and insert boundaries.

    const auto ambiguous =
        parser.parse("ACGTTTTTCCCC");

    REQUIRE(
        ambiguous.status
        == ReadParseStatus::AmbiguousBarcode
    );

    REQUIRE(ambiguous.total_distance == 0);
}

TEST_CASE(
    "Distinct optimal insert boundaries are rejected",
    "[parser][architecture]"
)
{
    JointReadParser parser({

        barcode("BC", {"AAAA"}, {4}, 0),

        adapter("AD", {"ACGT"}, 1),

        insert(4)
    });

    // The adapter observation ACGA can be interpreted
    // as a substitution or as ACG with a deletion.
    // Both cost one edit, but the inserts differ.

    const auto result =
        parser.parse("AAAAACGACCCC");

    REQUIRE(
        result.status
        == ReadParseStatus::AmbiguousBoundary
    );

    REQUIRE(result.total_distance == 1);

    REQUIRE(result.components.empty());
}


TEST_CASE(
    "Equivalent adapter variants do not create barcode ambiguity",
    "[parser][architecture]"
)
{
    JointReadParser parser({

        barcode("BC", {"ACGT"}, {4}, 0),

        adapter(
            "AD",
            {"GATTACAA", "GATTACAC"},
            1
        )
    });

    const auto result =
        parser.parse("ACGTGATTACAG");

    REQUIRE(result.assigned());

    REQUIRE(result.total_distance == 1);

    REQUIRE(result.components.size() == 2);

    REQUIRE(
        result.components.back().end == 12
    );
}


TEST_CASE(
    "Fixed components must be fully present",
    "[parser][architecture]"
)
{
    JointReadParser parser({

        barcode("BC", {"ACGT"}, {4}, 0),

        fixed(
            "UMI",
            ReadComponentType::Umi,
            4
        ),

        fixed(
            "discard",
            ReadComponentType::Discard,
            3
        ),

        insert(4)
    });

    const std::string read =
        "ACGT" "GATC" "AAA" "TGCATGCA";

    const auto result =
        parser.parse(read);

    REQUIRE(result.assigned());

    REQUIRE(result.total_distance == 0);

    REQUIRE(
        observed_sequence(
            result.components[1],
            read
        ) == "GATC"
    );

    REQUIRE(
        observed_sequence(
            result.components.back(),
            read
        ) == "TGCATGCA"
    );

    REQUIRE_FALSE(
        parser.parse("ACGTGAT").assigned()
    );

    REQUIRE_FALSE(
        parser.parse("ACGTGATCAA").assigned()
    );
}


TEST_CASE(
    "Fixed-cycle index reads require complete consumption",
    "[parser][architecture]"
)
{
    JointReadParser parser({

        barcode(
            "PCR",
            {"ACGTACGTAC", "GATTACAGAT"},
            {10},
            1
        )
    });

    REQUIRE(
        parser.parse("ACGTACGTAC").assigned()
    );

    REQUIRE(
        parser.parse("ACGTACGTAA").assigned()
    );

    REQUIRE_FALSE(
        parser.parse("ACGTACGTA").assigned()
    );

    REQUIRE_FALSE(
        parser.parse("ACGTACGTACA").assigned()
    );
}


TEST_CASE(
    "Minimum raw insert length is enforced",
    "[parser][architecture]"
)
{
    JointReadParser parser({

        barcode("BC", {"ACGT"}, {4}, 0),

        insert(5)
    });

    REQUIRE(
        parser.parse("ACGTAAAAA").assigned()
    );

    REQUIRE_FALSE(
        parser.parse("ACGTAAAA").assigned()
    );

    REQUIRE_FALSE(
        parser.parse("ACGT").assigned()
    );
}


TEST_CASE(
    "Parser does not search unconfigured starting positions",
    "[parser][architecture]"
)
{
    JointReadParser parser({

        barcode("BC", {"ACGT"}, {4}, 0),

        adapter("AD", {"GATTACAA"}, 0),

        insert(4)
    });

    const std::string read =
        "GGG" "ACGT" "GATTACAA" "CCCC";

    REQUIRE_FALSE(
        parser.parse(read).assigned()
    );

    const auto explicit_start =
        parser.parse(read, 3);

    REQUIRE(explicit_start.assigned());

    REQUIRE(
        explicit_start.components.front().begin == 3
    );
}


TEST_CASE(
    "Complexity limits fail explicitly",
    "[parser][architecture]"
)
{
    JointParserOptions options;

    options.maximum_candidate_extensions = 1;

    JointReadParser parser({

        barcode("BC", {"AAAA"}, {3, 4}, 1),

        adapter("AD", {"AAAA"}, 1),

        insert(4)

    }, options);

    const auto result =
        parser.parse("AAAAAAAACCCC");

    REQUIRE(
        result.status
        == ReadParseStatus::ComplexityLimit
    );

    REQUIRE(result.components.empty());

    REQUIRE(result.candidate_extensions == 1);
}


TEST_CASE(
    "Invalid structural configurations are rejected",
    "[parser][architecture]"
)
{
    SECTION("Empty architecture") {

        REQUIRE_THROWS(
            JointReadParser(
                std::vector<ReadComponent>{}
            )
        );
    }

    SECTION("Duplicate component ID") {

        REQUIRE_THROWS(
            JointReadParser({

                barcode("BC", {"ACGT"}, {4}, 0),

                barcode("BC", {"TGCA"}, {4}, 0)
            })
        );
    }

    SECTION("Missing barcode matcher") {

        ReadComponent component;

        component.id = "BC";

        component.type =
            ReadComponentType::Barcode;

        component.observed_lengths = {4};

        REQUIRE_THROWS(
            JointReadParser({component})
        );
    }

    SECTION("Nonterminal remaining-read insert") {

        REQUIRE_THROWS(
            JointReadParser({

                insert(),

                adapter("AD", {"GATTACAA"}, 0)
            })
        );
    }

    SECTION("Partial required adapter") {

        AdapterMatcherOptions options;

        options.maximum_distance = 1;

        options.minimum_overlap = 8;

        options.allow_terminal_partial = true;

        ReadComponent component;

        component.id = "AD";

        component.type =
            ReadComponentType::Adapter;

        component.adapter_matcher =
            std::make_shared<AdapterMatcher>(
                std::vector<std::string>{mosaic},
                options
            );

        REQUIRE_THROWS(
            JointReadParser({component})
        );
    }
}


namespace {

struct OraclePath {

    std::size_t score = 0;

    std::vector<std::size_t> identities;

    std::vector<std::pair<
        std::size_t,
        std::size_t
    >> inserts;
};


struct OracleResult {

    ReadParseStatus status =
        ReadParseStatus::NoValidArchitecture;

    std::optional<std::size_t> distance;
};


// Exhaustive reference for barcode, adapter and
// terminal insert components.
//
// Deliberately enumerate every reference barcode
// independently, including non-nearest candidates.
//
// No dynamic programming or path merging.

OracleResult exhaustive_reference(
    const std::vector<ReadComponent>& components,
    std::string_view read
)
{
    std::vector<OraclePath> complete;

    std::function<void(
        std::size_t,
        std::size_t,
        OraclePath
    )> visit;

    visit = [&](
        std::size_t layer,
        std::size_t position,
        OraclePath path
    ) {

        if (layer == components.size()) {

            if (position == read.size()) {

                complete.push_back(
                    std::move(path)
                );
            }

            return;
        }

        const auto& component =
            components.at(layer);

        if (
            component.type
            == ReadComponentType::Barcode
        ) {

            for (
                const auto length
                : component.observed_lengths
            ) {

                if (
                    length > read.size() - position
                ) {
                    continue;
                }

                const auto query =
                    read.substr(position, length);

                // All barcode components used by
                // this oracle test have radius 1.

                for (
                    std::size_t i = 0;
                    i < component.barcode_matcher->size();
                    ++i
                ) {

                    const auto& reference =
                        component.barcode_matcher->sequence(
                            static_cast<std::uint32_t>(i)
                        );

                    const auto distance =
                        edit_distance(
                            query, reference, 1
                        );

                    if (!distance) {
                        continue;
                    }

                    auto next = path;

                    next.score += *distance;

                    next.identities.push_back(i);

                    visit(
                        layer + 1,
                        position + length,
                        std::move(next)
                    );
                }
            }

        } else if (
            component.type
            == ReadComponentType::Adapter
        ) {

            for (
                const auto& match
                : component.adapter_matcher->match_at(
                    read, position
                )
            ) {

                auto next = path;

                next.score += match.distance;

                visit(
                    layer + 1,
                    match.end,
                    std::move(next)
                );
            }

        } else if (
            component.type
            == ReadComponentType::Insert
        ) {

            if (
                read.size() - position
                >= component.minimum_length
            ) {

                path.inserts.emplace_back(
                    position,
                    read.size()
                );

                visit(
                    layer + 1,
                    read.size(),
                    std::move(path)
                );
            }

        } else {

            throw std::logic_error(
                "Unsupported oracle component"
            );
        }
    };

    visit(0, 0, OraclePath{});

    OracleResult result;

    if (complete.empty()) {
        return result;
    }

    const auto best =
        std::min_element(
            complete.begin(),
            complete.end(),
            [](const OraclePath& a,
               const OraclePath& b) {
                return a.score < b.score;
            }
        );

    result.distance = best->score;

    bool barcode_ambiguous = false;

    bool boundary_ambiguous = false;

    for (const auto& path : complete) {

        if (path.score != best->score) {
            continue;
        }

        barcode_ambiguous |=
            path.identities != best->identities;

        boundary_ambiguous |=
            path.inserts != best->inserts;
    }

    if (barcode_ambiguous) {

        result.status =
            ReadParseStatus::AmbiguousBarcode;

    } else if (boundary_ambiguous) {

        result.status =
            ReadParseStatus::AmbiguousBoundary;

    } else {

        result.status =
            ReadParseStatus::Assigned;
    }

    return result;
}

} // anonymous namespace


TEST_CASE(
    "Dynamic programming agrees with exhaustive complete-path inference",
    "[parser][architecture][oracle]"
)
{
    JointReadParser parser({

        barcode(
            "BC1",
            {"ACGT", "ACGA", "ACG"},
            {2, 3, 4, 5},
            1
        ),

        adapter(
            "AD1",
            {"TTAA", "TTAC"},
            1
        ),

        barcode(
            "BC2",
            {"GCTA", "GCTT"},
            {3, 4, 5},
            1
        ),

        adapter(
            "AD2",
            {"CCGG"},
            1
        ),

        insert(3)
    });

    const std::string reference =
        "ACGT" "TTAA" "GCTA" "CCGG" "ATGCC";

    std::mt19937_64 rng(261208);

    for (std::size_t trial = 0;
         trial < 5000;
         ++trial) {

        auto read = reference;

        const auto operations = trial % 5;

        for (
            std::size_t i = 0;
            i < operations;
            ++i
        ) {

            const auto pos =
                rng() % read.size();

            switch (rng() % 3) {

                case 0:

                    read[pos] =
                        "ACGT"[rng() % 4];

                    break;

                case 1:

                    read.erase(pos, 1);

                    break;

                case 2:

                    read.insert(
                        pos,
                        1,
                        "ACGT"[rng() % 4]
                    );

                    break;
            }
        }

        const auto expected =
            exhaustive_reference(
                parser.components(),
                read
            );

        const auto observed =
            parser.parse(read);

        INFO("Read=" << read);
        INFO("Trial=" << trial);

        REQUIRE(
            observed.status == expected.status
        );

        REQUIRE(
            observed.total_distance
            == expected.distance
        );
    }
}


#include "unidex/read_trimmer.hpp"
#include "unidex/output_record.hpp"


TEST_CASE(
    "Complete Ultima read is parsed and trimmed into output record",
    "[parser][trimming][ultima]"
)
{
    JointReadParser parser(
        ultima_components()
    );

    const std::string reverse_adapter =
        "AGATCGGAAGAGCGTCGTGT";

    // Introduce one error into each inline barcode.

    auto observed_lig = ligation;

    observed_lig.erase(4, 1);

    auto observed_tn5 = tn5;

    observed_tn5.insert(4, 1, 'T');

    const std::string additional_genomic =
        "TCGACTCGATGCTGACCTGA";

    const std::string complete_insert =
        genomic + additional_genomic;

    SequencingRecord record;

    record.name = "original_read";

    record.read_group = "Z0018";

    record.alignment_flags = 4;

    record.sequence =
        prefix
        + observed_lig
        + internal_adapter
        + observed_tn5
        + mosaic
        + complete_insert
        + reverse_adapter;

    record.qualities.emplace();

    for (
        std::size_t i = 0;
        i < record.sequence.size();
        ++i
    ) {

        record.qualities->push_back(
            static_cast<std::uint8_t>(i % 41)
        );
    }

    const auto parsed =
        parser.parse(record.sequence);

    REQUIRE(parsed.assigned());

    REQUIRE(parsed.total_distance == 2);

    const auto& insert_component =
        parsed.components.back();

    AdapterMatcherOptions adapter_options;

    adapter_options.maximum_distance = 2;

    adapter_options.minimum_overlap = 8;

    ReadTrimOptions trim_options;

    trim_options.distal_adapter =
        std::make_shared<AdapterMatcher>(
            std::vector<std::string>{reverse_adapter},
            adapter_options
        );

    trim_options.trim_3prime = 10;

    trim_options.minimum_length = 25;

    ReadTrimmer trimmer(trim_options);

    const auto trimmed =
        trimmer.trim(
            record,
            {
                insert_component.begin,
                insert_component.end
            }
        );

    REQUIRE(trimmed.passed());

    const auto extracted =
        extract_trimmed_record(record, trimmed);

    REQUIRE(
        extracted.sequence
        == complete_insert.substr(
            0,
            complete_insert.size() - 10
        )
    );

    const auto& lig_match =
        *parsed.components[1].barcode;

    const auto& tn5_match =
        *parsed.components[3].barcode;

    REQUIRE(lig_match.assigned());

    REQUIRE(tn5_match.assigned());

    const auto& corrected_lig =
        parser.components()[1].barcode_matcher->sequence(
            *lig_match.barcode_index
        );

    const auto& corrected_tn5 =
        parser.components()[3].barcode_matcher->sequence(
            *tn5_match.barcode_index
        );

    REQUIRE(corrected_lig == ligation);

    REQUIRE(corrected_tn5 == tn5);

    OutputRecord output;

    output.name =
        *record.read_group
        + "-" + corrected_lig
        + "-" + corrected_tn5
        + ":1";

    output.sequence = extracted.sequence;

    output.qualities = extracted.qualities;

    output.read_group = extracted.read_group;

    output.string_tags = {

        {"ba", corrected_lig},

        {"bb", corrected_tn5}
    };

    REQUIRE_NOTHROW(
        validate_output_record(output)
    );

    REQUIRE(
        output.name
        == "Z0018-ACGTTAAGAC-GAACCGCG:1"
    );

    REQUIRE(
        output.qualities->size()
        == output.sequence.size()
    );

    REQUIRE(
        output.qualities->front()
        == record.qualities->at(trimmed.retained.begin)
    );

    REQUIRE(
        output.qualities->back()
        == record.qualities->at(trimmed.retained.end - 1)
    );
}
