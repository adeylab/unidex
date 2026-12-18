#include <catch2/catch_test_macros.hpp>

#include "unidex/adapter_matcher.hpp"

#include <random>
#include <string>
#include <string_view>
#include <vector>

namespace {

using namespace unidex;


std::string random_sequence(
    std::mt19937& rng,
    std::size_t length,
    std::string_view alphabet = "ACGT"
)
{
    std::string result;

    result.reserve(length);

    for (
        std::size_t i = 0;
        i < length;
        ++i
    ) {

        result.push_back(
            alphabet[rng() % alphabet.size()]
        );
    }

    return result;
}


std::string mutate_sequence(
    std::mt19937& rng,
    std::string sequence,
    std::size_t edits
)
{
    for (
        std::size_t i = 0;
        i < edits;
        ++i
    ) {

        if (sequence.empty()) {

            sequence.push_back('A');

            continue;
        }

        const auto position =
            rng() % sequence.size();

        switch (rng() % 3) {

            case 0:

                sequence.erase(
                    position, 1
                );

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


void compare_candidates(
    const AdapterMatcher& matcher,
    const std::string& read,
    std::size_t begin
)
{
    const auto expected =
        matcher.match_at_scalar(
            read, begin
        );

    const auto actual =
        matcher.match_at(
            read, begin
        );

    INFO("Read: " << read);
    INFO("Start: " << begin);
    INFO(
        "Maximum distance: "
        << matcher.options().maximum_distance
    );
    INFO(
        "Partial alignment: "
        << matcher.options().allow_terminal_partial
    );

    REQUIRE(actual.size() == expected.size());

    for (
        std::size_t i = 0;
        i < expected.size();
        ++i
    ) {

        INFO("Candidate: " << i);

        CHECK(actual[i].adapter_index
            == expected[i].adapter_index);

        CHECK(actual[i].begin
            == expected[i].begin);

        CHECK(actual[i].end
            == expected[i].end);

        CHECK(actual[i].distance
            == expected[i].distance);

        CHECK(actual[i].reference_overlap
            == expected[i].reference_overlap);

        CHECK(actual[i].partial
            == expected[i].partial);
    }
}

} // anonymous namespace


TEST_CASE(
    "Optimized adapter candidates equal scalar candidates",
    "[adapter][optimized_adapter][oracle]"
)
{
    const std::vector<std::string> references = {

        "GTGACTGGAGTTCAGAGTGTGCTCTTCCGATCT",

        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
    };

    std::mt19937 rng(261209);

    for (std::size_t radius : {1, 3, 5, 7}) {

        AdapterMatcherOptions options;

        options.metric =
            BarcodeDistanceMetric::Edit;

        options.maximum_distance = radius;

        options.minimum_overlap = 8;

        AdapterMatcher matcher(
            references, options
        );

        for (
            std::size_t replicate = 0;
            replicate < 1000;
            ++replicate
        ) {

            const auto& reference =
                references[
                    rng() % references.size()
                ];

            const auto mutated =
                mutate_sequence(
                    rng,
                    reference,
                    rng() % 10
                );

            const auto read =
                random_sequence(rng, 5)

                + mutated

                + random_sequence(
                    rng,
                    rng() % 30,
                    "ACGTN"
                );

            for (
                std::size_t begin = 0;
                begin < 10 && begin <= read.size();
                ++begin
            ) {

                compare_candidates(
                    matcher, read, begin
                );
            }
        }
    }
}


TEST_CASE(
    "Optimized adapter matcher preserves distal behavior",
    "[adapter][optimized_adapter][oracle]"
)
{
    const std::string adapter =
        "AGATCGGAAGAGCGTCGTGT";

    std::mt19937 rng(261210);

    for (bool partial : {false, true}) {

        AdapterMatcherOptions options;

        options.maximum_distance = 2;

        options.minimum_overlap = 8;

        options.allow_terminal_partial = partial;

        AdapterMatcher matcher(
            {adapter}, options
        );

        for (
            std::size_t replicate = 0;
            replicate < 500;
            ++replicate
        ) {

            auto observed =
                mutate_sequence(
                    rng,
                    adapter,
                    rng() % 4
                );

            if (
                replicate % 2 == 0
                && !observed.empty()
            ) {

                observed.resize(
                    rng() % observed.size()
                );
            }

            const auto read =
                random_sequence(
                    rng,
                    rng() % 80,
                    "ACGTN"
                )

                + observed

                + random_sequence(
                    rng,
                    rng() % 20
                );

            for (
                std::size_t begin = 0;
                begin <= read.size();
                ++begin
            ) {

                compare_candidates(
                    matcher, read, begin
                );
            }
        }
    }
}


TEST_CASE(
    "Optimized adapter matcher preserves fallback behavior",
    "[adapter][optimized_adapter]"
)
{
    std::mt19937 rng(261211);

    const auto long_reference =
        random_sequence(rng, 70);

    for (
        auto metric : {

            BarcodeDistanceMetric::Exact,

            BarcodeDistanceMetric::Hamming,

            BarcodeDistanceMetric::Edit
        }
    ) {

        AdapterMatcherOptions options;

        options.metric = metric;

        options.maximum_distance =
            metric == BarcodeDistanceMetric::Exact
            ? 0 : 2;

        options.minimum_overlap = 8;

        AdapterMatcher matcher(
            {long_reference},
            options
        );

        const auto read =
            "ACGT" + long_reference + "CCCC";

        for (
            std::size_t begin = 0;
            begin <= read.size();
            ++begin
        ) {

            compare_candidates(
                matcher, read, begin
            );
        }
    }
}


#include <random>

TEST_CASE(
    "Terminal bit matching preserves all scalar alignments",
    "[adapter][optimized][terminal][differential]"
)
{
    using namespace unidex;

    std::mt19937_64 rng(261212);

    const std::string bases = "ACGT";

    auto random_sequence = [&](std::size_t length) {

        std::string result;

        result.reserve(length);

        for (std::size_t i = 0; i < length; ++i) {
            result.push_back(bases[rng() % 4]);
        }

        return result;
    };

    auto mutate = [&](std::string& sequence) {

        if (sequence.empty()) {
            sequence.push_back(bases[rng() % 4]);
            return;
        }

        const auto position =
            rng() % sequence.size();

        switch (rng() % 4) {

            case 0:
                sequence[position] =
                    bases[rng() % 4];
                break;

            case 1:
                sequence.insert(
                    position,
                    1,
                    bases[rng() % 4]
                );
                break;

            case 2:
                sequence.erase(position, 1);
                break;

            default:
                sequence[position] = 'N';
                break;
        }
    };

    for (
        std::size_t trial = 0;
        trial < 2000;
        ++trial
    ) {

        const std::size_t length =
            4 + rng() % 61;

        const std::size_t overlap =
            1 + rng() % length;

        const std::size_t radius =
            rng() % std::min(
                overlap,
                std::size_t{8}
            );

        auto reference =
            random_sequence(length);

        auto variant = reference;

        const auto changed =
            rng() % variant.size();

        variant[changed] =
            variant[changed] == 'A' ? 'C' : 'A';

        AdapterMatcherOptions options;

        options.metric =
            BarcodeDistanceMetric::Edit;

        options.maximum_distance = radius;

        options.minimum_overlap = overlap;

        options.allow_terminal_partial =
            trial % 2 == 0;

        AdapterMatcher matcher(
            {reference, variant},
            options
        );

        std::string observed;

        switch (trial % 4) {

            case 0:
                observed = reference.substr(
                    0,
                    rng() % (length + 1)
                );
                break;

            case 1:
                observed = reference;
                break;

            case 2:
                observed = variant.substr(
                    0,
                    rng() % (length + 1)
                );
                break;

            default:
                observed =
                    random_sequence(rng() % 100);
                break;
        }

        const auto edits =
            rng() % (radius + 3);

        for (
            std::size_t i = 0;
            i < edits;
            ++i
        ) {
            mutate(observed);
        }

        observed =
            random_sequence(rng() % 12)
            + observed;

        if (trial % 5 == 0) {

            observed +=
                random_sequence(rng() % 20);
        }

        for (
            std::size_t begin = 0;
            begin <= observed.size();
            ++begin
        ) {

            CAPTURE(
                trial,
                reference,
                observed,
                begin,
                radius,
                overlap,
                options.allow_terminal_partial
            );

            REQUIRE(
                matcher.match_at(
                    observed, begin
                )
                ==
                matcher.match_at_scalar(
                    observed, begin
                )
            );
        }
    }
}
