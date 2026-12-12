#include <catch2/catch_test_macros.hpp>

#include "unidex/nucleotide_encoding.hpp"
#include "unidex/barcode_distance.hpp"
#include "unidex/barcode_matcher.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace {

using namespace unidex;


// Independent, unbounded edit-distance reference.
//
// Deliberately does not use banding or early
// termination from the production implementation.

std::size_t reference_edit(
    const std::string& a,
    const std::string& b
)
{
    std::vector<std::vector<std::size_t>> dp(
        a.size() + 1,
        std::vector<std::size_t>(
            b.size() + 1
        )
    );

    for (
        std::size_t i = 0;
        i <= a.size();
        ++i
    ) {
        dp[i][0] = i;
    }

    for (
        std::size_t j = 0;
        j <= b.size();
        ++j
    ) {
        dp[0][j] = j;
    }

    for (
        std::size_t i = 1;
        i <= a.size();
        ++i
    ) {

        for (
            std::size_t j = 1;
            j <= b.size();
            ++j
        ) {

            dp[i][j] = std::min({

                dp[i - 1][j] + 1,

                dp[i][j - 1] + 1,

                dp[i - 1][j - 1]
                    + (a[i - 1] != b[j - 1])
            });
        }
    }

    return dp.back().back();
}


std::vector<std::string> enumerate_sequences(
    std::size_t length
)
{
    std::vector<std::string> result = {""};

    for (
        std::size_t i = 0;
        i < length;
        ++i
    ) {

        std::vector<std::string> next;

        next.reserve(result.size() * 4);

        for (const auto& prefix : result) {

            for (
                const char base
                : std::string("ACGT")
            ) {

                next.push_back(prefix + base);
            }
        }

        result.swap(next);
    }

    return result;
}


std::string random_sequence(
    std::mt19937_64& rng,
    std::size_t length,
    bool include_n = false
)
{
    const std::string bases =
        include_n ? "ACGTN" : "ACGT";

    std::uniform_int_distribution<std::size_t>
        choose(0, bases.size() - 1);

    std::string sequence;

    sequence.reserve(length);

    for (
        std::size_t i = 0;
        i < length;
        ++i
    ) {

        sequence += bases[choose(rng)];
    }

    return sequence;
}

}  // anonymous namespace


TEST_CASE(
    "Packed nucleotide sequences round trip",
    "[barcode][encoding]"
)
{
    for (std::size_t length = 0;
         length <= 7;
         ++length) {

        for (
            const auto& sequence
            : enumerate_sequences(length)
        ) {

            const auto packed =
                pack_sequence(sequence);

            REQUIRE(packed.has_value());

            REQUIRE(packed->length == length);

            REQUIRE(
                unpack_sequence(*packed) == sequence
            );
        }
    }
}


TEST_CASE(
    "Packed encoding preserves sequence length",
    "[barcode][encoding]"
)
{
    const auto a = pack_sequence("C");

    const auto b = pack_sequence("AAC");

    REQUIRE(a.has_value());

    REQUIRE(b.has_value());

    REQUIRE(a->bits == b->bits);

    REQUIRE_FALSE(*a == *b);

    REQUIRE(unpack_sequence(*a) == "C");

    REQUIRE(unpack_sequence(*b) == "AAC");

    REQUIRE_FALSE(
        packed_hamming_distance(*a, *b)
            .has_value()
    );

    std::unordered_map<
        PackedSequence,
        int,
        PackedSequenceHash
    > lookup;

    lookup[*a] = 1;

    lookup[*b] = 2;

    REQUIRE(lookup.size() == 2);

    REQUIRE(lookup.at(*a) == 1);

    REQUIRE(lookup.at(*b) == 2);
}


TEST_CASE(
    "Packed encoding handles 32 nucleotide limit",
    "[barcode][encoding]"
)
{
    const std::string sequence(32, 'T');

    const auto packed =
        pack_sequence(sequence);

    REQUIRE(packed.has_value());

    REQUIRE(
        packed->bits
        == std::numeric_limits<std::uint64_t>::max()
    );

    REQUIRE(
        unpack_sequence(*packed) == sequence
    );

    REQUIRE_FALSE(
        pack_sequence(
            std::string(33, 'A')
        ).has_value()
    );

    REQUIRE_FALSE(
        pack_sequence("ACNT").has_value()
    );

    REQUIRE_FALSE(
        pack_sequence("ACXT").has_value()
    );
}


TEST_CASE(
    "Packed reverse complements match sequence reference",
    "[barcode][encoding]"
)
{
    std::mt19937_64 rng(20261208);

    for (
        std::size_t length = 1;
        length <= 32;
        ++length
    ) {

        for (int trial = 0; trial < 100; ++trial) {

            const auto sequence =
                random_sequence(rng, length);

            const auto packed =
                pack_sequence(sequence);

            REQUIRE(packed.has_value());

            const auto rc =
                packed_reverse_complement(*packed);

            REQUIRE(
                unpack_sequence(rc)
                == unidex::reverse_complement(sequence)
            );

            REQUIRE(
                packed_reverse_complement(rc)
                == *packed
            );
        }
    }
}


TEST_CASE(
    "Packed Hamming distance matches string reference",
    "[barcode][distance]"
)
{
    std::mt19937_64 rng(20261208);

    for (
        std::size_t length = 1;
        length <= 32;
        ++length
    ) {

        for (int trial = 0; trial < 1000; ++trial) {

            const auto a =
                random_sequence(rng, length);

            const auto b =
                random_sequence(rng, length);

            const auto expected =
                hamming_distance(a, b, length);

            const auto observed =
                packed_hamming_distance(
                    *pack_sequence(a),
                    *pack_sequence(b)
                );

            REQUIRE(expected.has_value());

            REQUIRE(observed.has_value());

            REQUIRE(*observed == *expected);
        }
    }
}


TEST_CASE(
    "Bounded edit distance matches exhaustive reference",
    "[barcode][distance]"
)
{
    std::vector<std::string> sequences;

    for (
        std::size_t length = 0;
        length <= 4;
        ++length
    ) {

        auto group =
            enumerate_sequences(length);

        sequences.insert(
            sequences.end(),
            group.begin(),
            group.end()
        );
    }

    for (const auto& a : sequences) {

        for (const auto& b : sequences) {

            const auto expected =
                reference_edit(a, b);

            for (
                std::size_t radius = 0;
                radius <= 4;
                ++radius
            ) {

                const auto observed =
                    edit_distance(a, b, radius);

                INFO("a=" << a << " b=" << b);
                INFO("radius=" << radius);

                if (expected <= radius) {

                    REQUIRE(
                        observed.has_value()
                    );

                    REQUIRE(
                        *observed == expected
                    );

                } else {

                    REQUIRE_FALSE(
                        observed.has_value()
                    );
                }
            }
        }
    }
}


TEST_CASE(
    "Bounded edit distance handles longer and N-containing sequences",
    "[barcode][distance]"
)
{
    std::mt19937_64 rng(20261208);

    std::uniform_int_distribution<std::size_t>
        length(1, 48);

    for (
        int trial = 0;
        trial < 10000;
        ++trial
    ) {

        const auto a =
            random_sequence(
                rng, length(rng), true
            );

        const auto b =
            random_sequence(
                rng, length(rng), true
            );

        const auto expected =
            reference_edit(a, b);

        for (
            const auto radius
            : {0U, 1U, 2U, 3U, 10U, 48U}
        ) {

            const auto observed =
                edit_distance(a, b, radius);

            if (expected <= radius) {

                REQUIRE(observed.has_value());

                REQUIRE(*observed == expected);

            } else {

                REQUIRE_FALSE(
                    observed.has_value()
                );
            }
        }
    }
}


TEST_CASE(
    "Barcode matcher prioritizes exact matches",
    "[barcode][matcher]"
)
{
    BarcodeMatcher matcher(
        std::vector<std::string>{
            "AAAA", "AAAC", "CCCC"
        },
        {BarcodeDistanceMetric::Edit, 2}
    );

    const auto result =
        matcher.match("AAAA");

    REQUIRE(
        result.status == BarcodeMatchStatus::Exact
    );

    REQUIRE(result.assigned());

    REQUIRE(result.barcode_index == 0);

    REQUIRE(result.distance == 0);

    REQUIRE(result.candidate_count == 1);

    REQUIRE(result.matched_length == 4);
}


TEST_CASE(
    "Barcode matcher selects the unique nearest barcode",
    "[barcode][matcher]"
)
{
    BarcodeMatcher matcher(
        std::vector<std::string>{
            "AAAC", "AACC"
        },
        {BarcodeDistanceMetric::Hamming, 2}
    );

    const auto result =
        matcher.match("AAAA");

    REQUIRE(
        result.status
        == BarcodeMatchStatus::Corrected
    );

    REQUIRE(result.barcode_index == 0);

    REQUIRE(result.distance == 1);

    REQUIRE(result.candidate_count == 1);
}


TEST_CASE(
    "Barcode matcher rejects tied nearest candidates",
    "[barcode][matcher]"
)
{
    BarcodeMatcher matcher(
        std::vector<std::string>{
            "AAAA", "AACC"
        },
        {BarcodeDistanceMetric::Hamming, 1}
    );

    const auto result =
        matcher.match("AAAC");

    REQUIRE(
        result.status
        == BarcodeMatchStatus::Ambiguous
    );

    REQUIRE_FALSE(result.assigned());

    REQUIRE_FALSE(
        result.barcode_index.has_value()
    );

    REQUIRE(result.distance == 1);

    REQUIRE(result.candidate_count == 2);

    REQUIRE_FALSE(
        result.matched_length.has_value()
    );
}


TEST_CASE(
    "Barcode matcher supports insertions and deletions",
    "[barcode][matcher]"
)
{
    BarcodeMatcher matcher(
        std::vector<std::string>{
            "ACGT", "TTTT"
        },
        {BarcodeDistanceMetric::Edit, 1}
    );

    SECTION("Deletion") {

        const auto result =
            matcher.match("AGT");

        REQUIRE(result.assigned());

        REQUIRE(result.distance == 1);

        REQUIRE(result.observed_length == 3);

        REQUIRE(result.matched_length == 4);

        REQUIRE(result.barcode_index == 0);
    }

    SECTION("Insertion") {

        const auto result =
            matcher.match("ACGGT");

        REQUIRE(result.assigned());

        REQUIRE(result.distance == 1);

        REQUIRE(result.observed_length == 5);

        REQUIRE(result.matched_length == 4);

        REQUIRE(result.barcode_index == 0);
    }
}


TEST_CASE(
    "Barcode matcher supports mixed barcode lengths",
    "[barcode][matcher]"
)
{
    BarcodeMatcher matcher(
        std::vector<std::string>{
            "ACG", "ACGT"
        },
        {BarcodeDistanceMetric::Edit, 1}
    );

    const auto exact =
        matcher.match("ACGT");

    REQUIRE(
        exact.status == BarcodeMatchStatus::Exact
    );

    REQUIRE(exact.barcode_index == 1);

    const auto ambiguous =
        matcher.match("ACGA");

    REQUIRE(
        ambiguous.status
        == BarcodeMatchStatus::Ambiguous
    );

    REQUIRE(ambiguous.candidate_count == 2);
}


TEST_CASE(
    "Barcode matcher rejects unmatched and invalid observations",
    "[barcode][matcher]"
)
{
    BarcodeMatcher matcher(
        std::vector<std::string>{"AAAA"},
        {BarcodeDistanceMetric::Edit, 1}
    );

    const auto unmatched =
        matcher.match("CCCC");

    REQUIRE(
        unmatched.status
        == BarcodeMatchStatus::Unmatched
    );

    REQUIRE_FALSE(
        unmatched.distance.has_value()
    );

    REQUIRE(unmatched.candidate_count == 0);

    for (
        const auto* sequence
        : {"", "ACXT", "acgt"}
    ) {

        REQUIRE(
            matcher.match(sequence).status
            == BarcodeMatchStatus::InvalidObservation
        );
    }
}


TEST_CASE(
    "N observations use literal edit-distance semantics",
    "[barcode][matcher]"
)
{
    BarcodeMatcher matcher(
        std::vector<std::string>{
            "AAAA", "AAAC"
        },
        {BarcodeDistanceMetric::Edit, 1}
    );

    const auto unique =
        matcher.match("ANAA");

    REQUIRE(unique.assigned());

    REQUIRE(unique.distance == 1);

    REQUIRE(unique.barcode_index == 0);

    const auto ambiguous =
        matcher.match("AAAN");

    REQUIRE(
        ambiguous.status
        == BarcodeMatchStatus::Ambiguous
    );

    REQUIRE(ambiguous.candidate_count == 2);
}


TEST_CASE(
    "Matcher rejects duplicate or invalid reference sequences",
    "[barcode][matcher]"
)
{
    REQUIRE_THROWS(
        BarcodeMatcher(
            std::vector<std::string>{
                "ACGT", "ACGT"
            }
        )
    );

    REQUIRE_THROWS(
        BarcodeMatcher(
            std::vector<std::string>{
                "ACXT"
            }
        )
    );

    REQUIRE_THROWS(
        BarcodeMatcher(
            std::vector<std::string>{}
        )
    );
}


TEST_CASE(
    "Matcher consumes resolved matching sequence orientation",
    "[barcode][matcher]"
)
{
    BarcodeSet barcodes;

    BarcodeEntry entry;

    entry.canonical_sequence =
        "GAACCGCG";

    entry.matching_sequence =
        "CGCGGTTC";

    barcodes.entries.push_back(entry);

    BarcodeMatcher matcher(
        barcodes,
        {BarcodeDistanceMetric::Exact, 0}
    );

    REQUIRE(
        matcher.match("CGCGGTTC").assigned()
    );

    REQUIRE_FALSE(
        matcher.match("GAACCGCG").assigned()
    );
}


TEST_CASE(
    "Long reference barcodes use string fallback",
    "[barcode][matcher]"
)
{
    const std::string reference(40, 'A');

    BarcodeMatcher matcher(
        std::vector<std::string>{reference},
        {BarcodeDistanceMetric::Edit, 1}
    );

    REQUIRE(
        matcher.match(reference).status
        == BarcodeMatchStatus::Exact
    );

    auto observed = reference;

    observed[5] = 'T';

    const auto corrected =
        matcher.match(observed);

    REQUIRE(corrected.assigned());

    REQUIRE(corrected.distance == 1);
}


TEST_CASE(
    "Nearest barcode assignment is independent of whitelist ordering",
    "[barcode][matcher]"
)
{
    const std::vector<std::string> forward = {
        "AAAA", "AAAC", "AACC", "CCCC"
    };

    auto reversed = forward;

    std::reverse(
        reversed.begin(),
        reversed.end()
    );

    BarcodeMatcher a(
        forward,
        {BarcodeDistanceMetric::Edit, 2}
    );

    BarcodeMatcher b(
        reversed,
        {BarcodeDistanceMetric::Edit, 2}
    );

    for (
        std::size_t length = 2;
        length <= 5;
        ++length
    ) {

        for (
            const auto& observation
            : enumerate_sequences(length)
        ) {

            const auto x =
                a.match(observation);

            const auto y =
                b.match(observation);

            REQUIRE(x.status == y.status);

            REQUIRE(x.distance == y.distance);

            REQUIRE(
                x.candidate_count
                == y.candidate_count
            );

            if (x.assigned()) {

                REQUIRE(
                    a.sequence(*x.barcode_index)
                    == b.sequence(*y.barcode_index)
                );
            }
        }
    }
}
