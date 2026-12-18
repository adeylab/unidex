#include "unidex/sequencing_batch_pool.hpp"

#include <catch2/catch_test_macros.hpp>

#include <atomic>
#include <chrono>
#include <future>
#include <memory>
#include <mutex>
#include <set>
#include <stdexcept>
#include <thread>
#include <vector>

using namespace unidex;

namespace {

auto test_layout()
{
    return std::make_shared<const BatchStreamLayout>(
        std::vector<std::string>{
            "genomic",
            "barcode"
        }
    );
}

} // namespace


TEST_CASE(
    "Batch pool provides bounded exclusive ownership",
    "[batch][pool]"
)
{
    SequencingBatchPool pool(
        test_layout(), 16, 2
    );

    auto a = pool.try_acquire();
    auto b = pool.try_acquire();

    REQUIRE(a.has_value());
    REQUIRE(b.has_value());

    REQUIRE_FALSE(pool.try_acquire().has_value());

    REQUIRE(
        &(**a) != &(**b)
    );

    REQUIRE(pool.statistics().outstanding == 2);

    auto* address = &(**a);

    auto* record_address = &(*a)->slot(0, 0);

    (*a)->identity_slot(0) = "test";

    (*a)->seal(1);

    a.reset();

    auto c = pool.try_acquire();

    REQUIRE(c.has_value());

    REQUIRE(&(**c) == address);

    REQUIRE_FALSE((*c)->sealed());

    REQUIRE((*c)->size() == 0);

    REQUIRE(
        &(*c)->slot(0, 0) == record_address
    );

    b.reset();
    c.reset();

    const auto stats = pool.statistics();

    REQUIRE(stats.available == 2);
    REQUIRE(stats.outstanding == 0);
    REQUIRE(stats.peak_outstanding == 2);
    REQUIRE(stats.acquisitions == 3);
    REQUIRE(stats.returns == 3);
}


TEST_CASE(
    "Batch leases transfer ownership without double return",
    "[batch][pool]"
)
{
    SequencingBatchPool pool(
        test_layout(), 8, 2
    );

    auto a = pool.acquire();

    REQUIRE(a.has_value());

    SequencingBatchLease first =
        std::move(*a);

    REQUIRE_FALSE(static_cast<bool>(*a));

    REQUIRE(static_cast<bool>(first));

    auto b = pool.acquire();

    REQUIRE(b.has_value());

    SequencingBatchLease second =
        std::move(*b);

    REQUIRE(pool.statistics().outstanding == 2);

    second = std::move(first);

    REQUIRE_FALSE(static_cast<bool>(first));

    REQUIRE(pool.statistics().outstanding == 1);

    second.release();
    second.release();

    REQUIRE(pool.statistics().outstanding == 0);
    REQUIRE(pool.statistics().returns == 2);
}


TEST_CASE(
    "Batch lease returns storage during exception unwinding",
    "[batch][pool]"
)
{
    SequencingBatchPool pool(
        test_layout(), 8, 1
    );

    try {

        auto lease = pool.acquire();

        if (!lease)
            throw std::logic_error("Missing lease");

        throw std::runtime_error(
            "Synthetic processing failure"
        );

    } catch (const std::runtime_error&) {
    }

    REQUIRE(pool.statistics().outstanding == 0);
    REQUIRE(pool.statistics().available == 1);
    REQUIRE(pool.statistics().returns == 1);
}


TEST_CASE(
    "Closing the pool wakes blocked acquisition",
    "[batch][pool]"
)
{
    SequencingBatchPool pool(
        test_layout(), 8, 1
    );

    auto held = pool.acquire();

    REQUIRE(held.has_value());

    auto waiting = std::async(
        std::launch::async,
        [&]() {

            return pool.acquire().has_value();
        }
    );

    const auto deadline =
        std::chrono::steady_clock::now()
        + std::chrono::seconds(5);

    while (
        pool.statistics().acquisition_waits == 0
        && std::chrono::steady_clock::now() < deadline
    ) {
        std::this_thread::yield();
    }

    const bool observed_wait =
        pool.statistics().acquisition_waits == 1;

    pool.close();

    REQUIRE_FALSE(waiting.get());

    REQUIRE(observed_wait);

    REQUIRE_FALSE(pool.try_acquire().has_value());

    // Existing ownership remains valid.

    REQUIRE((*held)->capacity() == 8);

    held.reset();

    REQUIRE(pool.statistics().outstanding == 0);
    REQUIRE(pool.statistics().closed);
}


TEST_CASE(
    "Outstanding leases retain pool storage",
    "[batch][pool]"
)
{
    SequencingBatchLease lease;

    {
        SequencingBatchPool pool(
            test_layout(), 8, 1
        );

        auto acquired = pool.acquire();

        REQUIRE(acquired.has_value());

        lease = std::move(*acquired);

        lease->identity_slot(0) = "retained";

        lease->seal(1);
    }

    REQUIRE(lease->identity(0) == "retained");

    lease.release();

    REQUIRE_FALSE(static_cast<bool>(lease));
}


TEST_CASE(
    "Concurrent batch reuse maintains exclusive ownership",
    "[batch][pool][concurrent]"
)
{
    constexpr std::size_t workers = 12;
    constexpr std::size_t repetitions = 1000;

    SequencingBatchPool pool(
        test_layout(), 32, 4
    );

    std::mutex active_mutex;

    std::set<const SequencingBatch*> active;

    std::atomic<bool> failed{false};

    std::atomic<std::size_t> completed{0};

    std::vector<std::jthread> threads;

    for (
        std::size_t worker = 0;
        worker < workers;
        ++worker
    ) {

        threads.emplace_back(
            [&, worker]() {

                try {

                    for (
                        std::size_t i = 0;
                        i < repetitions;
                        ++i
                    ) {

                        auto lease = pool.acquire();

                        if (!lease) {
                            failed = true;
                            return;
                        }

                        auto* batch = &(**lease);

                        {
                            std::lock_guard lock(
                                active_mutex
                            );

                            if (
                                !active.insert(batch).second
                            ) {
                                failed = true;
                                return;
                            }
                        }

                        const auto token =
                            std::to_string(worker)
                            + ":"
                            + std::to_string(i);

                        batch->identity_slot(0) = token;

                        batch->slot(0, 0).sequence =
                            "ACGT";

                        batch->seal(1);

                        if (
                            batch->view(0).identity()
                            != token
                        ) {
                            failed = true;
                        }

                        {
                            std::lock_guard lock(
                                active_mutex
                            );

                            active.erase(batch);
                        }

                        ++completed;
                    }

                } catch (...) {

                    failed = true;
                }
            }
        );
    }

    threads.clear();

    REQUIRE_FALSE(failed.load());

    REQUIRE(
        completed.load()
        == workers * repetitions
    );

    REQUIRE(active.empty());

    const auto stats = pool.statistics();

    REQUIRE(stats.outstanding == 0);

    REQUIRE(stats.available == 4);

    REQUIRE(
        stats.acquisitions
        == workers * repetitions
    );

    REQUIRE(
        stats.acquisitions == stats.returns
    );

    REQUIRE(stats.peak_outstanding <= 4);
}
