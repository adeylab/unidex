#include <catch2/catch_test_macros.hpp>

#include "unidex/bit_edit_distance.hpp"
#include "unidex/barcode_distance.hpp"

#include <algorithm>
#include <random>
#include <string>
#include <string_view>
#include <vector>

namespace {

using namespace unidex;


void compare_all_prefixes(
    std::string_view reference,
    std::string_view observed
)
{
    const BitEditPattern pattern(reference);

    BitEditState state(pattern);

    REQUIRE(state.distance() == reference.size());

    for (
        std::size_t i = 0;
        i < observed.size();
        ++i
    ) {

        const auto fast =
            state.advance(observed[i]);

        const auto prefix =
            observed.substr(0, i + 1);

        const auto maximum =
            std::max(
                reference.size(),
                prefix.size()
            );

        const auto scalar =
            edit_distance(
                reference,
                prefix,
                maximum
            );

        INFO("Reference: " << reference);
        INFO("Observed prefix: " << prefix);

        REQUIRE(scalar.has_value());

        REQUIRE(fast == *scalar);

        REQUIRE(state.distance() == fast);
    }
}


std::string random_sequence(
    std::mt19937& random,
    std::size_t length,
    std::string_view alphabet
)
{
    std::string result;

    result.reserve(length);

    for (std::size_t i = 0; i < length; ++i) {

        result.push_back(
            alphabet[random() % alphabet.size()]
        );
    }

    return result;
}

} // anonymous namespace


TEST_CASE(
    "Bit edit distance handles basic global alignments",
    "[bit_edit]"
)
{
    compare_all_prefixes("A", "");
    compare_all_prefixes("A", "A");
    compare_all_prefixes("A", "C");
    compare_all_prefixes("A", "N");

    compare_all_prefixes("ACGT", "ACGT");
    compare_all_prefixes("ACGT", "AACGT");
    compare_all_prefixes("ACGT", "ACGGT");
    compare_all_prefixes("ACGT", "AGT");
    compare_all_prefixes("ACGT", "ACNT");
    compare_all_prefixes("ACGT", "GGGGACGT");

    compare_all_prefixes("AAAAAA", "AAAAAAAA");
    compare_all_prefixes("AAAAAA", "AAA");
    compare_all_prefixes("ACACACAC", "CACACACA");
}


TEST_CASE(
    "Bit edit distance agrees with actual assay adapters",
    "[bit_edit][adapter]"
)
{
    const std::vector<std::string> adapters = {

        "AAGCAGAAGACGGCATACGAGAT",

        "GTGACTGGAGTTCAGAGTGTGCTCTTCCGATCT",

        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",

        "AGATGTGTATAAGAGATAG",

        "AGATGTGTATAAGAGACAG",

        "AGATCGGAAGAGCGTCGTGT"
    };

    for (const auto& adapter : adapters) {

        compare_all_prefixes(
            adapter,
            adapter
        );

        compare_all_prefixes(
            adapter,
            "ACG" + adapter + "TGC"
        );

        for (
            std::size_t i = 0;
            i < adapter.size();
            ++i
        ) {

            auto deletion = adapter;
            deletion.erase(i, 1);

            compare_all_prefixes(
                adapter, deletion
            );

            auto insertion = adapter;
            insertion.insert(i, 1, 'G');

            compare_all_prefixes(
                adapter, insertion
            );

            auto substitution = adapter;

            substitution[i] =
                substitution[i] == 'A'
                ? 'C'
                : 'A';

            compare_all_prefixes(
                adapter, substitution
            );
        }
    }
}


TEST_CASE(
    "Bit edit distance supports every reference length through 64",
    "[bit_edit][oracle]"
)
{
    std::mt19937 random(261208);

    for (
        std::size_t length = 1;
        length <= 64;
        ++length
    ) {

        for (
            std::size_t replicate = 0;
            replicate < 64;
            ++replicate
        ) {

            const auto reference =
                random_sequence(
                    random,
                    length,
                    "ACGT"
                );

            // Unrelated observation.

            const auto observation =
                random_sequence(
                    random,
                    random() % 90,
                    "ACGTN"
                );

            compare_all_prefixes(
                reference, observation
            );

            // Mutated observation derived from
            // the reference.

            auto mutated = reference;

            const auto edits =
                random() % 10;

            for (
                std::size_t i = 0;
                i < edits;
                ++i
            ) {

                if (mutated.empty()) {

                    mutated.push_back('A');

                    continue;
                }

                const auto position =
                    random() % mutated.size();

                switch (random() % 3) {

                    case 0:

                        mutated.erase(
                            position, 1
                        );

                        break;

                    case 1:

                        mutated.insert(
                            position,
                            1,
                            "ACGTN"[random() % 5]
                        );

                        break;

                    case 2:

                        mutated[position] =
                            "ACGTN"[random() % 5];

                        break;
                }
            }

            compare_all_prefixes(
                reference, mutated
            );
        }
    }
}


TEST_CASE(
    "Bit edit distance handles 64-base boundary cases",
    "[bit_edit]"
)
{
    compare_all_prefixes(
        std::string(64, 'A'),
        std::string(90, 'A')
    );

    compare_all_prefixes(
        std::string(64, 'A'),
        std::string(90, 'T')
    );

    compare_all_prefixes(
        std::string(64, 'G'),
        std::string(40, 'N')
    );

    compare_all_prefixes(
        std::string(63, 'T') + "A",
        std::string(63, 'T') + "C"
    );
}


TEST_CASE(
    "Bit edit patterns reject unsupported references",
    "[bit_edit]"
)
{
    REQUIRE_THROWS(BitEditPattern{""});

    REQUIRE_THROWS(BitEditPattern{"ACGN"});

    REQUIRE_THROWS(
        BitEditPattern{std::string(65, 'A')}
    );
}
