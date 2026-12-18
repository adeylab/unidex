#include "unidex/execution_task_pool.hpp"
#include "unidex/sequencing_batch_pool.hpp"

#include <catch2/catch_test_macros.hpp>

#include <atomic>
#include <chrono>
#include <future>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <vector>

using namespace unidex;
using namespace std::chrono_literals;


TEST_CASE(
    "Execution pool supports synchronous prioritized execution",
    "[scheduler][task_pool]"
)
{
    ExecutionTaskPool pool(0, 3);

    std::vector<int> order;

    auto input = pool.try_submit(
        ExecutionPriority::Input,
        [&]() {
            order.push_back(3);
        }
    );

    auto molecular = pool.try_submit(
        ExecutionPriority::Molecular,
        [&]() {
            order.push_back(2);
        }
    );

    auto output = pool.try_submit(
        ExecutionPriority::Downstream,
        [&]() {
            order.push_back(1);
        }
    );

    REQUIRE(input.has_value());

    REQUIRE(molecular.has_value());

    REQUIRE(output.has_value());

    REQUIRE_FALSE(
        pool.try_submit(
            ExecutionPriority::Input,
            []() {}
        ).has_value()
    );

    REQUIRE(pool.run_one());

    REQUIRE(pool.run_one());

    REQUIRE(pool.run_one());

    REQUIRE_FALSE(pool.run_one());

    input->get();

    molecular->get();

    output->get();

    REQUIRE(
        order == std::vector<int>{1, 2, 3}
    );

    const auto stats = pool.statistics();

    REQUIRE(stats.submitted == 3);

    REQUIRE(stats.completed == 3);

    REQUIRE(stats.queued == 0);

    REQUIRE(stats.active == 0);

    REQUIRE(stats.peak_queued == 3);

    REQUIRE(stats.rejected == 1);
}


TEST_CASE(
    "Execution pool transfers move-only task ownership",
    "[scheduler][task_pool]"
)
{
    ExecutionTaskPool pool(0, 1);

    auto blocker = pool.try_submit(
        ExecutionPriority::Input,
        []() {}
    );

    auto value = std::make_unique<int>(42);

    auto task =
        [owned = std::move(value)]() mutable {

            return *owned;
        };

    auto rejected = pool.try_submit(
        ExecutionPriority::Molecular,
        std::move(task)
    );

    REQUIRE_FALSE(rejected.has_value());

    REQUIRE(pool.run_one());

    blocker->get();

    auto accepted = pool.try_submit(
        ExecutionPriority::Molecular,
        std::move(task)
    );

    REQUIRE(accepted.has_value());

    REQUIRE(pool.run_one());

    REQUIRE(accepted->get() == 42);
}


TEST_CASE(
    "Execution pool propagates task exceptions",
    "[scheduler][task_pool]"
)
{
    ExecutionTaskPool pool(2, 4);

    auto failed = pool.try_submit(
        ExecutionPriority::Molecular,
        []() -> int {

            throw std::runtime_error(
                "synthetic task failure"
            );
        }
    );

    auto successful = pool.try_submit(
        ExecutionPriority::Downstream,
        []() {
            return 17;
        }
    );

    REQUIRE(failed.has_value());

    REQUIRE(successful.has_value());

    pool.join();

    REQUIRE_THROWS(failed->get());

    REQUIRE(successful->get() == 17);

    REQUIRE(pool.statistics().completed == 2);
}


TEST_CASE(
    "Execution pool cancels queued work and releases captures",
    "[scheduler][task_pool]"
)
{
    ExecutionTaskPool pool(0, 4);

    auto owner = std::make_shared<int>(7);

    std::weak_ptr<int> observer = owner;

    auto task = pool.try_submit(
        ExecutionPriority::Input,
        [owned = std::move(owner)]() {

            return *owned;
        }
    );

    REQUIRE(task.has_value());

    REQUIRE_FALSE(observer.expired());

    pool.cancel();

    REQUIRE_THROWS(task->get());

    task.reset();

    REQUIRE(observer.expired());

    REQUIRE_FALSE(pool.run_one());

    const auto stats = pool.statistics();

    REQUIRE(stats.closed);

    REQUIRE(stats.cancelled == 1);

    REQUIRE(stats.completed == 0);

    REQUIRE(stats.queued == 0);

    REQUIRE_FALSE(
        pool.try_submit(
            ExecutionPriority::Input,
            []() {}
        ).has_value()
    );
}


TEST_CASE(
    "Execution pool completes tasks without submission-order dependence",
    "[scheduler][task_pool]"
)
{
    ExecutionTaskPool pool(2, 4);

    std::promise<void> release_first;

    auto gate = release_first.get_future();

    auto first = pool.try_submit(
        ExecutionPriority::Molecular,
        [gate = std::move(gate)]() mutable {

            gate.wait();

            return 1;
        }
    );

    auto second = pool.try_submit(
        ExecutionPriority::Molecular,
        []() {
            return 2;
        }
    );

    // Release the blocked task before asserting so a
    // failed assertion cannot strand a worker.

    const bool second_ready =
        second->wait_for(5s)
        == std::future_status::ready;

    const bool first_waiting =
        first->wait_for(0ms)
        != std::future_status::ready;

    release_first.set_value();

    REQUIRE(second_ready);

    REQUIRE(first_waiting);

    REQUIRE(second->get() == 2);

    REQUIRE(first->get() == 1);

    pool.join();
}


TEST_CASE(
    "Execution pool preserves bounded parallel task accounting",
    "[scheduler][task_pool]"
)
{
    ExecutionTaskPool pool(8, 16);

    constexpr std::size_t count = 10000;

    std::vector<std::future<std::size_t>> futures;

    futures.reserve(count);

    std::atomic<std::size_t> executions{0};

    for (std::size_t i = 0; i < count; ++i) {

        auto task = [i, &executions]() {

            executions.fetch_add(
                1,
                std::memory_order_relaxed
            );

            return i;
        };

        while (true) {

            const auto token =
                pool.progress_token();

            auto submitted = pool.try_submit(
                ExecutionPriority::Molecular,
                std::move(task)
            );

            if (submitted) {

                futures.push_back(
                    std::move(*submitted)
                );

                break;
            }

            pool.wait_for_progress(
                token,
                10ms
            );
        }
    }

    pool.join();

    std::size_t total = 0;

    for (auto& future : futures)
        total += future.get();

    REQUIRE(executions == count);

    REQUIRE(
        total == count * (count - 1) / 2
    );

    const auto stats = pool.statistics();

    REQUIRE(stats.submitted == count);

    REQUIRE(stats.completed == count);

    REQUIRE(stats.cancelled == 0);

    REQUIRE(stats.active == 0);

    REQUIRE(stats.queued == 0);

    REQUIRE(stats.peak_active <= 8);

    REQUIRE(stats.peak_queued <= 16);
}


TEST_CASE(
    "Execution pool cancellation releases sequencing batch leases",
    "[scheduler][task_pool][batch_pool]"
)
{
    auto layout =
        std::make_shared<BatchStreamLayout>(
            std::vector<std::string>{
                "custom_read"
            }
        );

    SequencingBatchPool batches(
        layout,
        32,
        1
    );

    ExecutionTaskPool tasks(0, 2);

    auto lease = batches.try_acquire();

    REQUIRE(lease.has_value());

    auto future = tasks.try_submit(
        ExecutionPriority::Molecular,
        [owned = std::move(*lease)]() mutable {

            return owned->capacity();
        }
    );

    REQUIRE(future.has_value());

    REQUIRE(
        batches.statistics().outstanding == 1
    );

    tasks.cancel();

    REQUIRE_THROWS(future->get());

    future.reset();

    REQUIRE(
        batches.statistics().outstanding == 0
    );

    REQUIRE(
        batches.statistics().available == 1
    );
}
