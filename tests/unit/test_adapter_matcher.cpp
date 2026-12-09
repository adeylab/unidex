#include <catch2/catch_test_macros.hpp>

#include "unidex/adapter_matcher.hpp"

#include <algorithm>
#include <string>
#include <vector>

namespace {

using namespace unidex;

const std::string mosaic =
    "AGATGTGTATAAGAGATAG";


bool contains_match(
    const std::vector<AdapterMatch>& matches,
    std::size_t begin,
    std::size_t end,
    std::size_t distance,
    bool partial = false,
    std::size_t adapter_index = 0
)
{
    return std::any_of(
        matches.begin(),
        matches.end(),
        [&](const AdapterMatch& match) {

            return match.begin == begin
                && match.end == end
                && match.distance == distance
                && match.partial == partial
                && match.adapter_index == adapter_index;
        }
    );
}

} // anonymous namespace


TEST_CASE(
    "Exact anchored adapter recognition",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    options.metric =
        BarcodeDistanceMetric::Exact;

    options.maximum_distance = 0;

    AdapterMatcher matcher(
        {mosaic},
        options
    );

    const std::string read =
        "GAACCGCG" + mosaic + "TTACGACG";

    const auto matches =
        matcher.match_at(read, 8);

    REQUIRE(matches.size() == 1);

    REQUIRE(
        contains_match(matches, 8, 27, 0)
    );

    REQUIRE(matches.front().reference_overlap == 19);

    REQUIRE(matches.front().observed_length() == 19);
}


TEST_CASE(
    "Adapter matching accommodates substitutions",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    options.maximum_distance = 1;

    AdapterMatcher matcher(
        {mosaic},
        options
    );

    auto observed = mosaic;

    observed[5] =
        observed[5] == 'A' ? 'C' : 'A';

    const std::string read =
        "GAACCGCG" + observed + "TTACGACG";

    REQUIRE(
        contains_match(
            matcher.match_at(read, 8),
            8, 27, 1
        )
    );
}


TEST_CASE(
    "Adapter matching accommodates insertions and deletions",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    options.maximum_distance = 1;

    AdapterMatcher matcher(
        {mosaic},
        options
    );

    auto observed = mosaic;

    SECTION("Insertion") {

        observed.insert(8, 1, 'C');

        const std::string read =
            "GAACCGCG" + observed + "TTACGACG";

        REQUIRE(
            contains_match(
                matcher.match_at(read, 8),
                8, 28, 1
            )
        );
    }

    SECTION("Deletion") {

        observed.erase(8, 1);

        const std::string read =
            "GAACCGCG" + observed + "TTACGACG";

        REQUIRE(
            contains_match(
                matcher.match_at(read, 8),
                8, 26, 1
            )
        );
    }
}


TEST_CASE(
    "Adapter matching preserves alternative endpoints",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    options.maximum_distance = 1;

    AdapterMatcher matcher(
        {mosaic},
        options
    );

    const std::string read =
        mosaic + "CCCCCCCC";

    const auto matches =
        matcher.match_at(read, 0);

    REQUIRE(
        contains_match(matches, 0, 19, 0)
    );

    REQUIRE(
        contains_match(matches, 0, 18, 1)
    );

    REQUIRE(
        contains_match(matches, 0, 20, 1)
    );
}


TEST_CASE(
    "Windowed adapter search preserves alternative start positions",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    options.maximum_distance = 1;

    AdapterMatcher matcher(
        {mosaic},
        options
    );

    const std::string read =
        "GAACCGCG" + mosaic + "TTACGACG";

    const auto matches =
        matcher.search(read, 7, 10);

    REQUIRE(
        contains_match(matches, 8, 27, 0)
    );

    REQUIRE(
        contains_match(matches, 7, 27, 1)
    );

    REQUIRE(
        contains_match(matches, 9, 27, 1)
    );
}


TEST_CASE(
    "Adapter search interval is half open",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    options.metric =
        BarcodeDistanceMetric::Exact;

    options.maximum_distance = 0;

    AdapterMatcher matcher(
        {mosaic},
        options
    );

    const std::string read =
        "GAACCGCG" + mosaic;

    REQUIRE(
        matcher.search(read, 0, 8).empty()
    );

    REQUIRE(
        matcher.search(read, 8, 9).size() == 1
    );

    REQUIRE(
        matcher.search(read, 8, 8).empty()
    );
}


TEST_CASE(
    "Multiple adapter variants are retained",
    "[adapter][architecture]"
)
{
    auto variant = mosaic;

    variant[16] =
        variant[16] == 'A' ? 'C' : 'A';

    AdapterMatcherOptions options;

    options.maximum_distance = 1;

    AdapterMatcher matcher(
        {mosaic, variant},
        options
    );

    const auto matches =
        matcher.match_at(mosaic, 0);

    REQUIRE(
        contains_match(matches, 0, 19, 0, false, 0)
    );

    REQUIRE(
        contains_match(matches, 0, 19, 1, false, 1)
    );
}


TEST_CASE(
    "Terminal partial adapters require explicit permission",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    options.maximum_distance = 1;

    options.minimum_overlap = 8;

    const std::string read =
        "CCCC" + mosaic.substr(0, 10);

    SECTION("Partial disabled") {

        AdapterMatcher matcher(
            {mosaic},
            options
        );

        REQUIRE(
            matcher.match_at(read, 4).empty()
        );
    }

    SECTION("Partial enabled") {

        options.allow_terminal_partial = true;

        AdapterMatcher matcher(
            {mosaic},
            options
        );

        const auto matches =
            matcher.match_at(read, 4);

        REQUIRE(
            contains_match(matches, 4, 14, 0, true)
        );

        REQUIRE(
            std::any_of(
                matches.begin(),
                matches.end(),
                [](const AdapterMatch& match) {

                    return match.partial
                        && match.distance == 0
                        && match.reference_overlap == 10;
                }
            )
        );
    }
}


TEST_CASE(
    "Terminal partial adapter respects minimum reference overlap",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    options.maximum_distance = 0;

    options.minimum_overlap = 8;

    options.allow_terminal_partial = true;

    AdapterMatcher matcher(
        {mosaic},
        options
    );

    REQUIRE(
        matcher.match_at(
            mosaic.substr(0, 7),
            0
        ).empty()
    );

    const auto matches =
        matcher.match_at(
            mosaic.substr(0, 8),
            0
        );

    REQUIRE(matches.size() == 1);

    REQUIRE(matches.front().partial);

    REQUIRE(matches.front().reference_overlap == 8);
}


TEST_CASE(
    "Terminal partial matching supports indels",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    options.maximum_distance = 1;

    options.minimum_overlap = 10;

    options.allow_terminal_partial = true;

    AdapterMatcher matcher(
        {mosaic},
        options
    );

    auto observed = mosaic.substr(0, 10);

    observed.erase(3, 1);

    const auto matches =
        matcher.match_at(observed, 0);

    REQUIRE(
        contains_match(matches, 0, 9, 1, true)
    );

    REQUIRE(
        matches.front().reference_overlap == 10
    );
}


TEST_CASE(
    "Hamming adapter matching uses fixed observed length",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    options.metric =
        BarcodeDistanceMetric::Hamming;

    options.maximum_distance = 2;

    AdapterMatcher matcher(
        {mosaic},
        options
    );

    auto read = mosaic + "AAAA";

    read[5] =
        read[5] == 'A' ? 'C' : 'A';

    const auto matches =
        matcher.match_at(read, 0);

    REQUIRE(matches.size() == 1);

    REQUIRE(matches.front().distance == 1);

    REQUIRE(matches.front().observed_length() == 19);
}


TEST_CASE(
    "Adapter matcher handles insufficient sequence and no matches",
    "[adapter][architecture]"
)
{
    AdapterMatcher matcher({mosaic});

    REQUIRE(
        matcher.match_at("ACGT", 0).empty()
    );

    REQUIRE(
        matcher.match_at(
            std::string(40, 'C'),
            0
        ).empty()
    );

    REQUIRE(
        matcher.match_at("", 0).empty()
    );

    REQUIRE_THROWS(
        matcher.match_at("ACGT", 5)
    );

    REQUIRE_THROWS(
        matcher.search("ACGT", 3, 2)
    );
}


TEST_CASE(
    "Adapter matcher rejects invalid configuration",
    "[adapter][architecture]"
)
{
    AdapterMatcherOptions options;

    SECTION("Empty adapter list") {

        REQUIRE_THROWS(
            AdapterMatcher({}, options)
        );
    }

    SECTION("Invalid nucleotide") {

        REQUIRE_THROWS(
            AdapterMatcher(
                {"AGATGTNTATAAGAGATAG"},
                options
            )
        );
    }

    SECTION("Duplicate adapter") {

        REQUIRE_THROWS(
            AdapterMatcher(
                {mosaic, mosaic},
                options
            )
        );
    }

    SECTION("Minimum overlap exceeds reference length") {

        options.minimum_overlap = 20;

        REQUIRE_THROWS(
            AdapterMatcher({mosaic}, options)
        );
    }

    SECTION("Excessive correction radius") {

        options.maximum_distance = 8;

        REQUIRE_THROWS(
            AdapterMatcher({mosaic}, options)
        );
    }
}
