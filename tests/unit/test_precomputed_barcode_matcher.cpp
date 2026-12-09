#include <catch2/catch_test_macros.hpp>

#include "unidex/barcode_matcher.hpp"
#include "unidex/barcode_neighborhood.hpp"
#include "unidex/precomputed_barcode_matcher.hpp"

#include <algorithm>
#include <set>
#include <string>
#include <vector>

namespace {

using namespace unidex;


std::vector<std::string> enumerate(
    std::size_t length,
    const std::string& alphabet = "ACGT"
)
{
    std::vector<std::string> result = {""};

    for (std::size_t i = 0; i < length; ++i) {

        std::vector<std::string> next;

        next.reserve(
            result.size() * alphabet.size()
        );

        for (const auto& prefix : result) {

            for (const char base : alphabet) {

                next.push_back(prefix + base);
            }
        }

        result.swap(next);
    }

    return result;
}


PrecomputedMatcherOptions options_for(
    BarcodeLookupBackend backend,
    BarcodeDistanceMetric metric,
    std::size_t radius
)
{
    PrecomputedMatcherOptions options;

    options.backend = backend;

    options.matching.metric = metric;

    options.matching.maximum_distance = radius;

    return options;
}

}  // anonymous namespace


TEST_CASE(
    "Packed neighborhoods contain every expected observation",
    "[barcode][neighborhood]"
)
{
    for (const auto& reference : enumerate(3)) {

        for (
            const auto metric
            : {
                BarcodeDistanceMetric::Hamming,
                BarcodeDistanceMetric::Edit
            }
        ) {

            for (std::size_t radius = 0; radius <= 2; ++radius) {

                const auto neighbors =
                    barcode_neighborhood(
                        *pack_sequence(reference),
                        metric,
                        radius
                    );

                std::set<std::string> observed;

                for (const auto& neighbor : neighbors) {

                    const auto sequence =
                        unpack_sequence(neighbor.sequence);

                    REQUIRE(
                        observed.insert(sequence).second
                    );

                    const auto distance =
                        barcode_distance(
                            reference,
                            sequence,
                            metric,
                            radius
                        );

                    REQUIRE(distance.has_value());

                    REQUIRE(*distance == neighbor.distance);
                }

                std::set<std::string> expected;

                for (std::size_t length = 1; length <= 5; ++length) {

                    for (const auto& query : enumerate(length)) {

                        if (
                            barcode_distance(
                                reference,
                                query,
                                metric,
                                radius
                            ).has_value()
                        ) {

                            expected.insert(query);
                        }
                    }
                }

                INFO("Reference=" << reference);
                INFO("Radius=" << radius);

                REQUIRE(observed == expected);
            }
        }
    }
}


TEST_CASE(
    "Sparse and dense matchers agree exhaustively with direct matching",
    "[barcode][precomputed]"
)
{
    std::vector<std::string> references = {

        "AAAA",
        "AAAC",
        "AACC",
        "ACG",
        "ACGT",
        "ACGTT",
        "CCCC",
        "GGGG"
    };

    SECTION("Original reference ordering") {
    }

    SECTION("Reversed reference ordering") {

        std::reverse(
            references.begin(),
            references.end()
        );
    }

    for (
        const auto metric
        : {
            BarcodeDistanceMetric::Exact,
            BarcodeDistanceMetric::Hamming,
            BarcodeDistanceMetric::Edit
        }
    ) {

        const auto max_radius =
            metric == BarcodeDistanceMetric::Exact
            ? 0U : 2U;

        for (
            std::size_t radius = 0;
            radius <= max_radius;
            ++radius
        ) {

            BarcodeMatcher direct(
                references,
                {metric, radius}
            );

            PrecomputedBarcodeMatcher sparse(
                references,
                options_for(
                    BarcodeLookupBackend::Sparse,
                    metric,
                    radius
                )
            );

            PrecomputedBarcodeMatcher dense(
                references,
                options_for(
                    BarcodeLookupBackend::Dense,
                    metric,
                    radius
                )
            );

            for (
                std::size_t length = 0;
                length <= 7;
                ++length
            ) {

                for (const auto& query : enumerate(length)) {

                    const auto expected =
                        direct.match(query);

                    INFO("Query=" << query);
                    INFO("Radius=" << radius);

                    REQUIRE(
                        sparse.match(query) == expected
                    );

                    REQUIRE(
                        dense.match(query) == expected
                    );
                }
            }

            const auto& a = sparse.statistics();

            const auto& b = dense.statistics();

            REQUIRE(a.entries == b.entries);

            REQUIRE(a.exact == references.size());

            REQUIRE(a.exact == b.exact);

            REQUIRE(a.corrected == b.corrected);

            REQUIRE(a.ambiguous == b.ambiguous);

            REQUIRE(
                a.entries
                == a.exact + a.corrected + a.ambiguous
            );
        }
    }
}


TEST_CASE(
    "Precomputed matchers preserve ambiguous candidate counts",
    "[barcode][precomputed]"
)
{
    const std::vector<std::string> references = {

        "AAAA",
        "AAAC",
        "AAAG",
        "AAAT"
    };

    for (
        const auto backend
        : {
            BarcodeLookupBackend::Sparse,
            BarcodeLookupBackend::Dense
        }
    ) {

        PrecomputedBarcodeMatcher matcher(
            references,
            options_for(
                backend,
                BarcodeDistanceMetric::Edit,
                1
            )
        );

        const auto tied =
            matcher.match("AAA");

        REQUIRE(
            tied.status == BarcodeMatchStatus::Ambiguous
        );

        REQUIRE(tied.distance == 1);

        REQUIRE(tied.candidate_count == 4);

        REQUIRE_FALSE(tied.barcode_index.has_value());

        const auto exact =
            matcher.match("AAAA");

        REQUIRE(exact.status == BarcodeMatchStatus::Exact);

        REQUIRE(exact.distance == 0);

        REQUIRE(exact.candidate_count == 1);
    }
}


TEST_CASE(
    "Precomputed matchers preserve N-containing fallback behavior",
    "[barcode][precomputed]"
)
{
    const std::vector<std::string> references = {

        "AAAA",
        "AAAC",
        "ACGT"
    };

    BarcodeMatcher direct(
        references,
        {BarcodeDistanceMetric::Edit, 2}
    );

    for (
        const auto backend
        : {
            BarcodeLookupBackend::Sparse,
            BarcodeLookupBackend::Dense
        }
    ) {

        PrecomputedBarcodeMatcher matcher(
            references,
            options_for(
                backend,
                BarcodeDistanceMetric::Edit,
                2
            )
        );

        for (const auto& query : enumerate(4, "ACGTN")) {

            REQUIRE(
                matcher.match(query)
                == direct.match(query)
            );
        }

        REQUIRE(
            matcher.match("")
            == direct.match("")
        );

        REQUIRE(
            matcher.match("ACXT")
            == direct.match("ACXT")
        );

        REQUIRE(
            matcher.match(std::string(40, 'A'))
            == direct.match(std::string(40, 'A'))
        );
    }
}


TEST_CASE(
    "Dense lookup enforces its allocation limit",
    "[barcode][precomputed]"
)
{
    auto options = options_for(
        BarcodeLookupBackend::Dense,
        BarcodeDistanceMetric::Edit,
        2
    );

    options.maximum_dense_bytes = 1024;

    REQUIRE_THROWS(
        PrecomputedBarcodeMatcher(
            std::vector<std::string>{"ACGTACGTAC"},
            options
        )
    );
}


TEST_CASE(
    "Unsupported precomputation configurations are rejected",
    "[barcode][precomputed]"
)
{
    auto options = options_for(
        BarcodeLookupBackend::Sparse,
        BarcodeDistanceMetric::Edit,
        1
    );

    SECTION("N-containing reference") {

        REQUIRE_THROWS(
            PrecomputedBarcodeMatcher(
                std::vector<std::string>{"ACNT"},
                options
            )
        );
    }

    SECTION("Unsupported radius") {

        options.matching.maximum_distance = 3;

        REQUIRE_THROWS(
            PrecomputedBarcodeMatcher(
                std::vector<std::string>{"ACGT"},
                options
            )
        );
    }

    SECTION("Unsupported packed neighborhood length") {

        REQUIRE_THROWS(
            PrecomputedBarcodeMatcher(
                std::vector<std::string>{
                    std::string(32, 'A')
                },
                options
            )
        );
    }
}


TEST_CASE(
    "Empty observations remain invalid",
    "[barcode][precomputed]"
)
{
    for (
        const auto backend
        : {
            BarcodeLookupBackend::Sparse,
            BarcodeLookupBackend::Dense
        }
    ) {

        BarcodeMatcher direct(
            std::vector<std::string>{"A", "AC"},
            {BarcodeDistanceMetric::Edit, 2}
        );

        PrecomputedBarcodeMatcher matcher(
            std::vector<std::string>{"A", "AC"},
            options_for(
                backend,
                BarcodeDistanceMetric::Edit,
                2
            )
        );

        REQUIRE(matcher.match("") == direct.match(""));

        REQUIRE(
            matcher.match("").status
            == BarcodeMatchStatus::InvalidObservation
        );
    }
}


TEST_CASE(
    "Packed neighborhood generation handles maximum length boundaries",
    "[barcode][neighborhood]"
)
{
    const std::string reference(31, 'T');

    const auto neighbors =
        barcode_neighborhood(
            *pack_sequence(reference),
            BarcodeDistanceMetric::Edit,
            1
        );

    std::set<std::string> observed;

    for (const auto& neighbor : neighbors) {

        const auto sequence =
            unpack_sequence(neighbor.sequence);

        REQUIRE(observed.insert(sequence).second);

        REQUIRE(
            edit_distance(reference, sequence, 1)
            == neighbor.distance
        );
    }

    REQUIRE(observed.contains(std::string(32, 'T')));

    REQUIRE(observed.contains(std::string(30, 'T')));

    REQUIRE(
        observed.contains("A" + reference)
    );

    REQUIRE(
        observed.contains(reference + "A")
    );
}
