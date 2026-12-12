#include <catch2/catch_test_macros.hpp>

#include "unidex/joint_read_parser.hpp"

#include <algorithm>
#include <memory>
#include <random>
#include <string>
#include <vector>

namespace {

using namespace unidex;


ReadComponent barcode_component(
    const std::string& id,
    const std::vector<std::string>& references,
    const std::vector<std::size_t>& lengths
)
{
    AdaptiveMatcherOptions options;

    options.matching.metric =
        BarcodeDistanceMetric::Edit;

    options.matching.maximum_distance = 1;

    ReadComponent component;

    component.id = id;

    component.type =
        ReadComponentType::Barcode;

    component.barcode_matcher =
        std::make_shared<AdaptiveBarcodeMatcher>(
            references, options
        );

    component.observed_lengths = lengths;

    return component;
}


ReadComponent adapter_component(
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
        std::max<std::size_t>(4, radius + 1);

    ReadComponent component;

    component.id = id;

    component.type =
        ReadComponentType::Adapter;

    component.adapter_matcher =
        std::make_shared<AdapterMatcher>(
            references, options
        );

    return component;
}


ReadComponent insert_component()
{
    ReadComponent component;

    component.id = "insert";

    component.type =
        ReadComponentType::Insert;

    component.minimum_length = 1;

    return component;
}


ReadComponent fixed_component(
    const std::string& id,
    ReadComponentType type,
    std::size_t length
)
{
    ReadComponent component;

    component.id = id;

    component.type = type;

    component.fixed_length = length;

    return component;
}


void compare_results(
    const ReadParseResult& a,
    const ReadParseResult& b
)
{
    REQUIRE(a.status == b.status);

    REQUIRE(a.total_distance == b.total_distance);

    REQUIRE(a.failed_component == b.failed_component);

    REQUIRE(a.components.size() == b.components.size());

    for (
        std::size_t i = 0;
        i < a.components.size();
        ++i
    ) {

        const auto& x = a.components[i];

        const auto& y = b.components[i];

        INFO("Component: " << x.id);

        CHECK(x.id == y.id);

        CHECK(x.type == y.type);

        CHECK(x.begin == y.begin);

        CHECK(x.end == y.end);

        CHECK(x.distance == y.distance);

        CHECK(x.barcode == y.barcode);

        CHECK(x.adapter == y.adapter);
    }
}


const std::string prefix =
    "AAGCAGAAGACGGCATACGAGAT";

const std::string lig =
    "ACGTTAAGAC";

const std::string internal =
    "GTGACTGGAGTTCAGAGTGTGCTCTTCCGATCT";

const std::string tn5 =
    "GAACCGCG";

const std::string mosaic =
    "AGATGTGTATAAGAGATAG";

const std::string genomic =
    "TCGATGACCTAGTCCGATGCTAACGTACGATCGT";


JointReadParser ultima_parser()
{
    return JointReadParser({

        adapter_component(
            "prefix", {prefix}, 4
        ),

        barcode_component(
            "LIG", {lig}, {9, 10, 11}
        ),

        adapter_component(
            "internal", {internal}, 7
        ),

        barcode_component(
            "TN5", {tn5}, {7, 8, 9}
        ),

        adapter_component(
            "mosaic", {mosaic}, 5
        ),

        insert_component()
    });
}

} // anonymous namespace


TEST_CASE(
    "Unique exact Ultima architecture bypasses full parser",
    "[exact_architecture][parser]"
)
{
    const auto parser = ultima_parser();

    const auto read =
        prefix + lig + internal + tn5
        + mosaic + genomic;

    const auto fast = parser.parse(read);

    const auto full = parser.parse_full(read);

    REQUIRE(fast.assigned());

    REQUIRE(fast.used_exact_fast_path);

    REQUIRE(fast.total_distance == 0);

    compare_results(fast, full);
}


TEST_CASE(
    "Corrected architectures fall back to the full parser",
    "[exact_architecture][parser]"
)
{
    const auto parser = ultima_parser();

    auto observed_lig = lig;

    observed_lig.erase(4, 1);

    const auto read =
        prefix + observed_lig + internal
        + tn5 + mosaic + genomic;

    const auto fast = parser.parse(read);

    const auto full = parser.parse_full(read);

    REQUIRE_FALSE(fast.used_exact_fast_path);

    compare_results(fast, full);
}


TEST_CASE(
    "Multiple exact barcode lengths require full inference",
    "[exact_architecture][parser]"
)
{
    JointReadParser parser({

        barcode_component(
            "barcode",
            {"ACGT", "ACGTA"},
            {3, 4, 5, 6}
        ),

        insert_component()
    });

    const auto read =
        "ACGTACCCCCC";

    const auto fast = parser.parse(read);

    const auto full = parser.parse_full(read);

    REQUIRE_FALSE(fast.used_exact_fast_path);

    REQUIRE(
        fast.status == ReadParseStatus::AmbiguousBarcode
    );

    compare_results(fast, full);
}


TEST_CASE(
    "Multiple exact adapter lengths require full inference",
    "[exact_architecture][parser]"
)
{
    JointReadParser parser({

        adapter_component(
            "adapter",
            {"ACGT", "ACGTA"}
        ),

        insert_component()
    });

    const auto read =
        "ACGTACCCCCC";

    const auto fast = parser.parse(read);

    const auto full = parser.parse_full(read);

    REQUIRE_FALSE(fast.used_exact_fast_path);

    REQUIRE(
        fast.status == ReadParseStatus::AmbiguousBoundary
    );

    compare_results(fast, full);
}


TEST_CASE(
    "Exact architecture supports fixed components and offsets",
    "[exact_architecture][parser]"
)
{
    JointReadParser parser({

        barcode_component(
            "barcode",
            {"ACGTACGT"},
            {8}
        ),

        fixed_component(
            "umi",
            ReadComponentType::Umi,
            4
        ),

        fixed_component(
            "discard",
            ReadComponentType::Discard,
            3
        ),

        insert_component()
    });

    const std::string read =
        "CCC"
        "ACGTACGT"
        "GGGG"
        "TTT"
        "AACCTTGG";

    const auto fast = parser.parse(read, 3);

    const auto full = parser.parse_full(read, 3);

    REQUIRE(fast.used_exact_fast_path);

    compare_results(fast, full);
}


TEST_CASE(
    "Exact architecture respects restrictive complexity budgets",
    "[exact_architecture][parser]"
)
{
    JointParserOptions options;

    options.maximum_candidate_extensions = 1;

    JointReadParser parser({

        barcode_component(
            "barcode",
            {"ACGTACGT"},
            {8}
        ),

        insert_component()

    }, options);

    const std::string read =
        "ACGTACGTCCCC";

    const auto fast = parser.parse(read);

    const auto full = parser.parse_full(read);

    REQUIRE_FALSE(fast.used_exact_fast_path);

    compare_results(fast, full);
}


TEST_CASE(
    "Exact architecture optimization preserves randomized outcomes",
    "[exact_architecture][parser][oracle]"
)
{
    const auto parser = ultima_parser();

    const std::string reference =
        prefix + lig + internal + tn5
        + mosaic + genomic;

    std::mt19937 rng(261215);

    std::size_t exact_count = 0;

    for (
        std::size_t replicate = 0;
        replicate < 10000;
        ++replicate
    ) {

        auto read = reference;

        const auto edits = rng() % 8;

        for (
            std::size_t i = 0;
            i < edits;
            ++i
        ) {

            if (read.empty()) {

                read.push_back('A');

                continue;
            }

            const auto position =
                rng() % read.size();

            switch (rng() % 3) {

                case 0:

                    read.erase(position, 1);

                    break;

                case 1:

                    read.insert(
                        position,
                        1,
                        "ACGTN"[rng() % 5]
                    );

                    break;

                case 2:

                    read[position] =
                        "ACGTN"[rng() % 5];

                    break;
            }
        }

        const auto fast = parser.parse(read);

        const auto full = parser.parse_full(read);

        INFO("Replicate: " << replicate);
        INFO("Read: " << read);

        compare_results(fast, full);

        if (fast.used_exact_fast_path) {

            ++exact_count;

            REQUIRE(fast.assigned());

            REQUIRE(fast.total_distance == 0);
        }
    }

    REQUIRE(exact_count > 0);
}


TEST_CASE(
    "Exact parser supports provably safe small budgets",
    "[exact_architecture][parser][complexity]"
)
{
    JointParserOptions options;

    options.maximum_candidate_extensions = 2;

    JointReadParser parser({

        fixed_component(
            "discard",
            ReadComponentType::Discard,
            4
        ),

        insert_component()

    }, options);

    const std::string read = "ACGTCCCC";

    const auto fast = parser.parse(read);
    const auto full = parser.parse_full(read);

    REQUIRE(fast.assigned());
    REQUIRE(fast.used_exact_fast_path);

    CHECK(full.candidate_extensions == 2);

    compare_results(fast, full);
}


TEST_CASE(
    "Exact path cannot bypass alternative extension costs",
    "[exact_architecture][parser][complexity]"
)
{
    JointParserOptions options;

    options.maximum_candidate_extensions = 2;

    JointReadParser parser({

        adapter_component(
            "adapter",
            {"ACGT"},
            1
        ),

        insert_component()

    }, options);

    const std::string read = "ACGTCCCC";

    const auto fast = parser.parse(read);
    const auto full = parser.parse_full(read);

    REQUIRE_FALSE(fast.used_exact_fast_path);

    REQUIRE(
        full.status
        == ReadParseStatus::ComplexityLimit
    );

    compare_results(fast, full);
}


TEST_CASE(
    "Exact parser preserves outcomes across complexity budgets",
    "[exact_architecture][parser][complexity]"
)
{
    const std::string read = "ACGTCCCC";

    for (
        std::size_t budget = 1;
        budget <= 20;
        ++budget
    ) {

        INFO("Complexity budget: " << budget);

        JointParserOptions options;

        options.maximum_candidate_extensions =
            budget;

        JointReadParser parser({

            adapter_component(
                "adapter",
                {"ACGT"},
                1
            ),

            insert_component()

        }, options);

        const auto fast = parser.parse(read);
        const auto full = parser.parse_full(read);

        compare_results(fast, full);

        if (fast.used_exact_fast_path) {

            REQUIRE(full.assigned());

            CHECK(full.candidate_extensions <= budget);
        }
    }
}


TEST_CASE(
    "Structural parser rejects partial required adapters",
    "[exact_architecture][parser]"
)
{
    AdapterMatcherOptions options;

    options.metric = BarcodeDistanceMetric::Edit;

    options.maximum_distance = 1;

    options.minimum_overlap = 4;

    options.allow_terminal_partial = true;

    ReadComponent component;

    component.id = "required_adapter";

    component.type = ReadComponentType::Adapter;

    component.adapter_matcher =
        std::make_shared<AdapterMatcher>(
            std::vector<std::string>{"ACGTACGT"},
            options
        );

    CHECK_THROWS(
        JointReadParser(
            {component, insert_component()}
        )
    );
}


TEST_CASE(
    "Exact and full parsers reject invalid start positions",
    "[exact_architecture][parser]"
)
{
    const auto parser = ultima_parser();

    const std::string read = "ACGT";

    CHECK_THROWS(parser.parse(read, 5));
    CHECK_THROWS(parser.parse_full(read, 5));
}
