#include "unidex/output_counter.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <limits>
#include <map>
#include <vector>

using namespace unidex;


TEST_CASE(
    "Counter reservations reproduce sequential assignment",
    "[output][counter][reservation]"
)
{
    const OutputCounterManager::Key a{"mode", "A"};

    const OutputCounterManager::Key b{"mode", "B"};

    const OutputCounterManager::Key c{
        "barcode_combination",
        "modeC",
        "barcode1",
        "barcode2"
    };

    OutputCounterManager reference;
    OutputCounterManager candidate;

    const std::vector<OutputCounterManager::Key>
        keys{a, b, a, c, a, b, c, a};

    for (unsigned batch = 0; batch < 100; ++batch) {

        std::map<
            OutputCounterManager::Key,
            std::uint64_t
        > counts;

        std::map<
            OutputCounterManager::Key,
            std::uint64_t
        > offsets;

        for (const auto& key : keys)
            ++counts[key];

        for (const auto& [key, count] : counts) {

            offsets[key] =
                candidate.reserve(key, count);
        }

        for (const auto& key : keys) {

            const auto expected =
                reference.next(key);

            const auto observed =
                offsets[key]++;

            REQUIRE(expected == observed);
        }

        REQUIRE(
            reference.counts()
            == candidate.counts()
        );
    }
}


TEST_CASE(
    "Counter reservations support existing counter scopes",
    "[output][counter][reservation]"
)
{
    const BarcodeCombinationKey identity{
        "AAA", "CCC"
    };

    OutputCounterManager counters;

    const auto run_a =
        OutputCounterManager::make_key(
            CounterScope::Run,
            "A",
            identity
        );

    const auto run_b =
        OutputCounterManager::make_key(
            CounterScope::Run,
            "B",
            identity
        );

    REQUIRE(run_a == run_b);

    REQUIRE(counters.reserve(run_a, 10) == 1);

    REQUIRE(counters.reserve(run_b, 5) == 11);

    const auto mode_a =
        OutputCounterManager::make_key(
            CounterScope::Mode,
            "A",
            identity
        );

    const auto mode_b =
        OutputCounterManager::make_key(
            CounterScope::Mode,
            "B",
            identity
        );

    REQUIRE(mode_a != mode_b);

    REQUIRE(counters.reserve(mode_a, 7) == 1);

    REQUIRE(counters.reserve(mode_b, 8) == 1);

    const auto cell_a =
        OutputCounterManager::make_key(
            CounterScope::BarcodeCombination,
            "A",
            identity
        );

    const auto cell_b =
        OutputCounterManager::make_key(
            CounterScope::BarcodeCombination,
            "A",
            BarcodeCombinationKey{
                "AAA", "GGG"
            }
        );

    REQUIRE(cell_a != cell_b);

    REQUIRE(counters.reserve(cell_a, 3) == 1);

    REQUIRE(counters.reserve(cell_b, 4) == 1);

    REQUIRE(counters.next(cell_a) == 4);

    REQUIRE(counters.next(cell_b) == 5);
}


TEST_CASE(
    "Counter reservation failures preserve existing state",
    "[output][counter][reservation]"
)
{
    OutputCounterManager counters;

    const OutputCounterManager::Key key{
        "run"
    };

    REQUIRE_THROWS(counters.reserve(key, 0));

    REQUIRE(counters.key_count() == 0);

    const auto maximum =
        std::numeric_limits<
            std::uint64_t
        >::max();

    REQUIRE(
        counters.reserve(key, maximum - 2)
        == 1
    );

    REQUIRE_THROWS(
        counters.reserve(key, 3)
    );

    REQUIRE(
        counters.peek_next(key)
        == maximum - 1
    );

    REQUIRE(
        counters.reserve(key, 2)
        == maximum - 1
    );

    REQUIRE_THROWS(counters.next(key));

    REQUIRE_THROWS(counters.reserve(key, 1));

    REQUIRE(
        counters.counts().at(key)
        == maximum
    );
}
