#include "unidex/parallel_batch.hpp"

#include <catch2/catch_test_macros.hpp>

#include <atomic>
#include <cstdint>
#include <stdexcept>
#include <vector>

using namespace unidex;

TEST_CASE(
    "Parallel batches evaluate every index exactly once",
    "[parallel_batch]"
)
{
    constexpr std::size_t count = 10003;

    for (
        std::size_t threads :
        {1, 2, 4, 8, 16, 32}
    ) {

        std::vector<std::uint64_t> results(
            count, 0
        );

        parallel_for_ordered_batch(

            count,

            threads,

            [&](std::size_t i) {

                results[i] =
                    std::uint64_t(i) * i + 1;
            }
        );

        for (
            std::size_t i = 0;
            i < count;
            ++i
        ) {

            REQUIRE(
                results[i]
                == std::uint64_t(i) * i + 1
            );
        }
    }
}


TEST_CASE(
    "Parallel batch worker failures propagate",
    "[parallel_batch]"
)
{
    CHECK_THROWS_AS(

        parallel_for_ordered_batch(

            1000,

            8,

            [](std::size_t i) {

                if (i == 123) {

                    throw std::runtime_error(
                        "Injected worker failure"
                    );
                }
            }
        ),

        std::runtime_error
    );
}


TEST_CASE(
    "Parallel batch honors its thread budget",
    "[parallel_batch]"
)
{
    for (std::size_t threads : {1, 2, 4, 8}) {

        std::atomic<unsigned> active{0};

        std::atomic<unsigned> peak{0};

        parallel_for_ordered_batch(

            10000,

            threads,

            [&](std::size_t) {

                const auto n =
                    active.fetch_add(1) + 1;

                auto observed = peak.load();

                while (
                    n > observed
                    && !peak.compare_exchange_weak(
                        observed, n
                    )
                ) {
                }

                std::this_thread::yield();

                active.fetch_sub(1);
            }
        );

        CHECK(active.load() == 0);

        CHECK(peak.load() <= threads);
    }

    CHECK_THROWS(

        parallel_for_ordered_batch(
            1,
            0,
            [](std::size_t) {}
        )
    );
}
