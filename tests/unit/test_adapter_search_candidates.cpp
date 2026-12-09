#include <catch2/catch_test_macros.hpp>

#include "unidex/adapter_search_candidates.hpp"

#include <random>
#include <string>
#include <vector>

namespace {

using namespace unidex;

std::string random_sequence(
    std::mt19937& rng,
    std::size_t length
)
{
    std::string result;

    result.reserve(length);

    for (std::size_t i = 0; i < length; ++i) {

        result.push_back("ACGTN"[rng() % 5]);
    }

    return result;
}


std::string mutate(
    std::mt19937& rng,
    std::string sequence,
    std::size_t edits
)
{
    for (std::size_t i = 0; i < edits; ++i) {

        if (sequence.empty()) {

            sequence.push_back('A');

            continue;
        }

        const auto position =
            rng() % sequence.size();

        switch (rng() % 3) {

            case 0:

                sequence.erase(position, 1);

                break;

            case 1:

                sequence.insert(
                    position,
                    1,
                    "ACGTN"[rng() % 5]
                );

                break;

            case 2:

                sequence[position] =
                    "ACGTN"[rng() % 5];

                break;
        }
    }

    return sequence;
}


void verify_filter(
    const AdapterMatcher& matcher,
    const std::string& observed
)
{
    const auto candidates =
        adapter_search_candidates(
            observed,
            matcher
        );

    REQUIRE(candidates.size() == observed.size());

    for (
        std::size_t position = 0;
        position < observed.size();
        ++position
    ) {

        const auto matches =
            matcher.match_at_scalar(
                observed,
                position
            );

        if (!matches.empty()) {

            INFO("Observation: " << observed);
            INFO("Position: " << position);
            INFO(
                "Radius: "
                << matcher.options().maximum_distance
            );

            REQUIRE(candidates[position] == 1);
        }
    }
}

} // anonymous namespace


TEST_CASE(
    "Seed filter preserves all valid adapter starts",
    "[adapter][seed_filter][oracle]"
)
{
    const std::vector<std::string> references = {

        "AGATCGGAAGAGCGTCGTGT",

        "AGATGTGTATAAGAGATAG",

        "GTGACTGGAGTTCAGAGTGTGCTCTTCCGATCT"
    };

    std::mt19937 rng(261213);

    for (std::size_t radius : {0, 1, 2, 3, 5, 7}) {

        for (bool partial : {false, true}) {

            AdapterMatcherOptions options;

            options.metric =
                BarcodeDistanceMetric::Edit;

            options.maximum_distance = radius;

            options.minimum_overlap = 8;

            options.allow_terminal_partial =
                partial;

            AdapterMatcher matcher(
                references,
                options
            );

            for (
                std::size_t replicate = 0;
                replicate < 500;
                ++replicate
            ) {

                const auto& reference =
                    references[
                        rng() % references.size()
                    ];

                auto inserted =
                    mutate(
                        rng,
                        reference,
                        rng() % (radius + 3)
                    );

                if (
                    replicate % 3 == 0
                    && !inserted.empty()
                ) {

                    inserted.resize(
                        rng() % inserted.size()
                    );
                }

                const auto observed =
                    random_sequence(
                        rng,
                        rng() % 70
                    )

                    + inserted

                    + random_sequence(
                        rng,
                        rng() % 30
                    );

                verify_filter(
                    matcher,
                    observed
                );
            }
        }
    }
}


TEST_CASE(
    "Seed filter preserves exact and Hamming matching",
    "[adapter][seed_filter]"
)
{
    const std::vector<std::string> references = {

        "AGATCGGAAGAGCGTCGTGT",

        "AGATGTGTATAAGAGATAG"
    };

    std::mt19937 rng(261214);

    for (
        auto metric : {

            BarcodeDistanceMetric::Exact,

            BarcodeDistanceMetric::Hamming
        }
    ) {

        AdapterMatcherOptions options;

        options.metric = metric;

        options.maximum_distance =
            metric == BarcodeDistanceMetric::Exact
            ? 0 : 2;

        options.minimum_overlap = 8;

        AdapterMatcher matcher(
            references,
            options
        );

        for (
            std::size_t replicate = 0;
            replicate < 500;
            ++replicate
        ) {

            const auto observed =

                random_sequence(rng, 30)

                + mutate(
                    rng,
                    references[
                        rng() % references.size()
                    ],
                    rng() % 4
                )

                + random_sequence(rng, 30);

            verify_filter(
                matcher,
                observed
            );
        }
    }
}


TEST_CASE(
    "Seed filter preserves overlapping and repetitive hits",
    "[adapter][seed_filter]"
)
{
    AdapterMatcherOptions options;

    options.maximum_distance = 2;

    options.minimum_overlap = 4;

    options.allow_terminal_partial = true;

    AdapterMatcher matcher(
        {"AAAAAAAA", "ACACACAC"},
        options
    );

    for (
        const std::string observed : {

            "",

            "A",

            "AAAAAAAAAAAAAAAAAAAA",

            "ACACACACACACACACACAC",

            "NAAAAANAAAAA",

            "TTTTTTTTTTTTTTTTTTTT",

            "AAAAAACACACACAAAAAAA"
        }
    ) {

        verify_filter(
            matcher,
            observed
        );
    }
}


TEST_CASE(
    "Seed filter preserves every single insertion and deletion",
    "[adapter][seed_filter]"
)
{
    const std::string reference =
        "AGATCGGAAGAGCGTCGTGT";

    AdapterMatcherOptions options;

    options.maximum_distance = 2;

    options.minimum_overlap = 8;

    AdapterMatcher matcher(
        {reference},
        options
    );

    for (
        std::size_t position = 0;
        position <= reference.size();
        ++position
    ) {

        for (char base : std::string("ACGTN")) {

            auto inserted = reference;

            inserted.insert(
                position, 1, base
            );

            verify_filter(
                matcher,

                "CCCCCC"

                + inserted

                + "TTTTTT"
            );
        }

        if (position < reference.size()) {

            auto deleted = reference;

            deleted.erase(position, 1);

            verify_filter(
                matcher,

                "CCCCCC"

                + deleted

                + "TTTTTT"
            );
        }
    }
}
