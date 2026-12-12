#include <catch2/catch_test_macros.hpp>

#include "unidex/read_trimmer.hpp"

#include <memory>
#include <random>
#include <string>
#include <vector>

namespace {

using namespace unidex;

std::string make_random_sequence(
    std::mt19937& rng,
    std::size_t length
)
{
    std::string sequence;

    sequence.reserve(length);

    for (std::size_t i = 0; i < length; ++i) {

        sequence.push_back(
            "ACGTN"[rng() % 5]
        );
    }

    return sequence;
}

std::shared_ptr<const AdapterMatcher>
make_internal_matcher(
    const std::vector<std::string>& references,
    BarcodeDistanceMetric metric
)
{
    AdapterMatcherOptions options;

    options.metric = metric;

    options.maximum_distance = 0;

    options.minimum_overlap = 8;

    options.allow_terminal_partial = false;

    return std::make_shared<AdapterMatcher>(
        references,
        options
    );
}

} // anonymous namespace


TEST_CASE(
    "Exact internal adapter substring search preserves generic trimming",
    "[trimming][exact_internal][oracle]"
)
{
    const std::vector<std::string> adapters = {

        "AAGCAGAAGACGGCATACGAGAT",

        "GTGACTGGAGTTCAGAGTGTGCTCTTCCGATCT",

        "AGATGTGTATAAGAGATAG",

        "AGATGTGTATAAGAGACAG",

        "AGATCGGAAGAGCGTCGTGT"
    };

    ReadTrimOptions exact_options;

    ReadTrimOptions generic_options;

    exact_options.minimum_length = 1;

    generic_options.minimum_length = 1;

    exact_options.internal_adapters = {

        make_internal_matcher(
            adapters,
            BarcodeDistanceMetric::Exact
        )
    };

    generic_options.internal_adapters = {

        make_internal_matcher(
            adapters,
            BarcodeDistanceMetric::Edit
        )
    };

    ReadTrimmer exact(exact_options);

    ReadTrimmer generic(generic_options);

    std::mt19937 rng(261212);

    for (
        std::size_t replicate = 0;
        replicate < 5000;
        ++replicate
    ) {

        SequencingRecord record;

        record.name = "test";

        record.sequence =
            make_random_sequence(
                rng,
                rng() % 300
            );

        // Insert zero, one or several adapters.

        const auto adapter_count = rng() % 4;

        for (
            std::size_t i = 0;
            i < adapter_count;
            ++i
        ) {

            const auto position =
                rng() % (record.sequence.size() + 1);

            record.sequence.insert(

                position,

                adapters[rng() % adapters.size()]
            );
        }

        record.qualities.emplace(
            record.sequence.size(),
            30
        );

        // Include nonzero initial offsets and
        // restricted input intervals.

        const auto begin =
            rng() % (record.sequence.size() + 1);

        const auto end =
            begin
            + rng() % (
                record.sequence.size() - begin + 1
            );

        const auto a = exact.trim(
            record, {begin, end}
        );

        const auto b = generic.trim(
            record, {begin, end}
        );

        INFO("Replicate: " << replicate);
        INFO("Read: " << record.sequence);
        INFO("Interval: " << begin << "-" << end);

        REQUIRE(a.status == b.status);

        REQUIRE(a.retained == b.retained);

        REQUIRE(a.events.size() == b.events.size());

        for (
            std::size_t i = 0;
            i < a.events.size();
            ++i
        ) {

            CHECK(
                a.events[i].operation
                == b.events[i].operation
            );

            CHECK(
                a.events[i].before
                == b.events[i].before
            );

            CHECK(
                a.events[i].after
                == b.events[i].after
            );

            CHECK(
                a.events[i].matching_distance
                == b.events[i].matching_distance
            );
        }

        if (a.passed()) {

            const auto output_a =
                extract_trimmed_record(record, a);

            const auto output_b =
                extract_trimmed_record(record, b);

            CHECK(
                output_a.sequence
                == output_b.sequence
            );

            CHECK(
                output_a.qualities
                == output_b.qualities
            );
        }
    }
}
