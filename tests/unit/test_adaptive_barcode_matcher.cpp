#include <catch2/catch_test_macros.hpp>

#include "unidex/adaptive_barcode_matcher.hpp"

#include <string>
#include <vector>

namespace {

using namespace unidex;

const std::vector<std::string> references = {

    "ACGTACGTAC",
    "GATTACAGAT",
    "TGCATGCATG"
};

}


TEST_CASE(
    "Automatic matcher selects dense for short radius-one barcodes",
    "[barcode][adaptive]"
)
{
    AdaptiveBarcodeMatcher matcher(references);

    REQUIRE(
        matcher.selection().strategy
        == MatcherStrategy::Dense
    );

    REQUIRE(
        matcher.selection().estimated_dense_bytes
        == 42ULL * 1024 * 1024
    );

    REQUIRE(matcher.statistics() != nullptr);

    REQUIRE(
        matcher.statistics()->allocated_dense_bytes
        == *matcher.selection().estimated_dense_bytes
    );
}


TEST_CASE(
    "Automatic matcher selects sparse when dense exceeds budget",
    "[barcode][adaptive]"
)
{
    AdaptiveMatcherOptions options;

    options.matching.maximum_distance = 2;

    AdaptiveBarcodeMatcher matcher(
        references,
        options
    );

    REQUIRE(
        matcher.selection().strategy
        == MatcherStrategy::Sparse
    );

    REQUIRE(matcher.statistics() != nullptr);
}


TEST_CASE(
    "Automatic matcher selects direct when both budgets are exceeded",
    "[barcode][adaptive]"
)
{
    AdaptiveMatcherOptions options;

    options.maximum_dense_bytes = 1;

    options.maximum_sparse_candidates = 1;

    AdaptiveBarcodeMatcher matcher(
        references,
        options
    );

    REQUIRE(
        matcher.selection().strategy
        == MatcherStrategy::Direct
    );

    REQUIRE(matcher.statistics() == nullptr);
}


TEST_CASE(
    "Automatic exact-only matching uses packed hash",
    "[barcode][adaptive]"
)
{
    AdaptiveMatcherOptions options;

    options.matching = {
        BarcodeDistanceMetric::Exact, 0
    };

    AdaptiveBarcodeMatcher matcher(
        references,
        options
    );

    REQUIRE(
        matcher.selection().strategy
        == MatcherStrategy::Direct
    );

    REQUIRE(
        matcher.match(references.front()).status
        == BarcodeMatchStatus::Exact
    );
}


TEST_CASE(
    "Automatic matcher supports reference fallback configurations",
    "[barcode][adaptive]"
)
{
    AdaptiveMatcherOptions options;

    auto sequences = references;

    SECTION("Long barcode") {

        sequences = {std::string(40, 'A')};
    }

    SECTION("Reference N") {

        sequences = {"ACNT"};
    }

    SECTION("Radius greater than two") {

        options.matching.maximum_distance = 3;
    }

    AdaptiveBarcodeMatcher matcher(
        sequences,
        options
    );

    REQUIRE(
        matcher.selection().strategy
        == MatcherStrategy::Direct
    );

    REQUIRE(
        matcher.match(sequences.front()).assigned()
    );
}


TEST_CASE(
    "Explicit backend selection respects resource budgets",
    "[barcode][adaptive]"
)
{
    AdaptiveMatcherOptions options;

    SECTION("Dense memory exceeded") {

        options.strategy = MatcherStrategy::Dense;

        options.maximum_dense_bytes = 1;
    }

    SECTION("Sparse candidate budget exceeded") {

        options.strategy = MatcherStrategy::Sparse;

        options.maximum_sparse_candidates = 1;
    }

    REQUIRE_THROWS(
        AdaptiveBarcodeMatcher(
            references,
            options
        )
    );
}


TEST_CASE(
    "Adaptive backends preserve reference matching semantics",
    "[barcode][adaptive]"
)
{
    BarcodeMatcher direct(
        references,
        {BarcodeDistanceMetric::Edit, 1}
    );

    for (
        const auto strategy
        : {
            MatcherStrategy::Automatic,
            MatcherStrategy::Direct,
            MatcherStrategy::Sparse,
            MatcherStrategy::Dense
        }
    ) {

        AdaptiveMatcherOptions options;

        options.strategy = strategy;

        AdaptiveBarcodeMatcher matcher(
            references,
            options
        );

        REQUIRE(matcher.size() == direct.size());

        for (
            const auto& query
            : {
                "ACGTACGTAC",
                "ACGTACGTAA",
                "ACGTACGAC",
                "AACGTACGTAC",
                "ACGTNCGTAC",
                "AAAAAAAAAA",
                "ACXT",
                ""
            }
        ) {

            REQUIRE(
                matcher.match(query)
                == direct.match(query)
            );
        }
    }
}


TEST_CASE("Multi-length adaptive matching preserves every query result",
          "[barcode][adaptive][p09r01][differential]")
{
    const std::vector<std::string> refs = {
        "ACGTAC", "ACGTTC", "CGTGCTA", "TTCGAA"
    };
    for (auto strategy : {MatcherStrategy::Direct, MatcherStrategy::Sparse,
                          MatcherStrategy::Dense}) {
        for (auto metric : {BarcodeDistanceMetric::Exact,
                            BarcodeDistanceMetric::Hamming,
                            BarcodeDistanceMetric::Edit}) {
            AdaptiveMatcherOptions options;
            options.strategy = strategy;
            options.matching.metric = metric;
            options.matching.maximum_distance = metric == BarcodeDistanceMetric::Exact ? 0 : 1;
            AdaptiveBarcodeMatcher matcher(refs, options);
            const std::vector<std::size_t> lengths = {7, 0, 5, 6, 8, 6, 32, 33, 1};
            std::vector<std::string> observations = {
                "", "A", "ACGTAC", "ACGTCCGT", "ACGTNCAA", "acgtacaa",
                "ACGTACN", "ACGTAC?", std::string(32,'A'), std::string(33,'C')
            };
            std::uint32_t rng = 120915;
            for (int i=0; i<1000; ++i) {
                std::string sequence;
                for (int n=0; n<9; ++n) {
                    rng = 1664525u*rng + 1013904223u;
                    sequence += "ACGTN"[(rng >> 16)%5];
                }
                observations.push_back(std::move(sequence));
            }
            for (const auto& sequence : observations) {
                std::vector<std::pair<std::size_t,BarcodeMatch>> expected, actual;
                for (const auto n : lengths)
                    if (n <= sequence.size())
                        expected.emplace_back(n,matcher.match(std::string_view(sequence).substr(0,n)));
                matcher.match_lengths(sequence,lengths,[&](std::size_t n,const BarcodeMatch& m){
                    actual.emplace_back(n,m);
                });
                REQUIRE(actual == expected);
            }
        }
    }
}
