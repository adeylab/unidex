#include "unidex/ordered_pipeline.hpp"

#include <catch2/catch_test_macros.hpp>

#include <atomic>
#include <optional>
#include <stdexcept>
#include <thread>
#include <vector>

using namespace unidex;

TEST_CASE(
    "Asynchronous pipeline preserves batch order",
    "[ordered_pipeline]"
)
{
    for (std::size_t workers : {0, 1, 4, 8}) {

        std::size_t produced = 0;

        OrderedPipeline<std::size_t> pipeline(

            workers,

            5,

            [&]() -> std::optional<std::size_t> {

                if (produced == 1000) {

                    return std::nullopt;
                }

                return produced++;
            },

            [](std::size_t& value) {

                if (value % 3 == 0) {

                    std::this_thread::yield();
                }

                value = value * 2 + 1;
            }
        );

        std::size_t observed = 0;

        std::size_t value = 0;

        while (pipeline.next(value)) {

            REQUIRE(value == observed * 2 + 1);

            ++observed;
        }

        pipeline.join();

        pipeline.check_error();

        CHECK(observed == 1000);

        CHECK(
            pipeline.peak_pending_batches() <= 5
        );
    }
}


TEST_CASE(
    "Asynchronous worker failure reaches consumer",
    "[ordered_pipeline]"
)
{
    std::size_t produced = 0;

    OrderedPipeline<std::size_t> pipeline(

        4,

        8,

        [&]() -> std::optional<std::size_t> {

            if (produced == 1000) {

                return std::nullopt;
            }

            return produced++;
        },

        [](std::size_t& value) {

            if (value == 50) {

                throw std::runtime_error(
                    "Injected worker failure"
                );
            }
        }
    );

    CHECK_THROWS_AS(

        [&]() {

            std::size_t value;

            while (pipeline.next(value)) {
            }

        }(),

        std::runtime_error
    );

    pipeline.join();
}


TEST_CASE(
    "Asynchronous reader failure reaches consumer",
    "[ordered_pipeline]"
)
{
    std::size_t produced = 0;

    OrderedPipeline<std::size_t> pipeline(

        4,

        8,

        [&]() -> std::optional<std::size_t> {

            if (produced == 50) {

                throw std::runtime_error(
                    "Injected reader failure"
                );
            }

            return produced++;
        },

        [](std::size_t&) {}
    );

    CHECK_THROWS_AS(

        [&]() {

            std::size_t value;

            while (pipeline.next(value)) {
            }

        }(),

        std::runtime_error
    );

    pipeline.join();
}


TEST_CASE(
    "Asynchronous pipeline can cancel outstanding work",
    "[ordered_pipeline]"
)
{
    std::size_t produced = 0;

    {

        OrderedPipeline<std::size_t> pipeline(

            4,

            2,

            [&]() -> std::optional<std::size_t> {

                return produced++;
            },

            [](std::size_t&) {}
        );

        std::size_t value = 0;

        REQUIRE(pipeline.next(value));

        CHECK(value == 0);

        // Destructor must cancel and join all threads
        // even when the producer has additional work.
    }

    SUCCEED();
}
