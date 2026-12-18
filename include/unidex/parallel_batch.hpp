#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <thread>
#include <vector>

namespace unidex {

// Execute independent indexed operations.
//
// Results must be stored in independent, preallocated
// slots by the caller. No shared mutable output state
// should be accessed by the supplied operation.
//
// The calling thread participates in processing.
// Total concurrent processing threads never exceed
// the supplied thread budget.

template <typename Function>
void parallel_for_ordered_batch(
    std::size_t count,
    std::size_t threads,
    Function&& operation
)
{
    if (!threads) {

        throw std::invalid_argument(
            "Parallel thread budget must be positive"
        );
    }

    if (!count) {
        return;
    }

    threads = std::min(threads, count);

    if (threads == 1) {

        for (std::size_t i = 0; i < count; ++i) {

            operation(i);
        }

        return;
    }

    constexpr std::size_t chunk_size = 32;

    std::atomic<std::size_t> next{0};

    std::atomic<bool> cancelled{false};

    std::vector<std::exception_ptr> errors(
        threads
    );

    auto worker = [&](std::size_t worker_id) {

        try {

            while (
                !cancelled.load(
                    std::memory_order_relaxed
                )
            ) {

                const auto begin =
                    next.fetch_add(
                        chunk_size,
                        std::memory_order_relaxed
                    );

                if (begin >= count) {
                    return;
                }

                const auto end =
                    begin + std::min(
                        chunk_size,
                        count - begin
                    );

                for (
                    std::size_t i = begin;
                    i < end;
                    ++i
                ) {

                    if (
                        cancelled.load(
                            std::memory_order_relaxed
                        )
                    ) {
                        return;
                    }

                    operation(i);
                }
            }

        } catch (...) {

            errors[worker_id] =
                std::current_exception();

            cancelled.store(
                true,
                std::memory_order_relaxed
            );
        }
    };

    std::vector<std::jthread> workers;

    workers.reserve(threads - 1);

    for (
        std::size_t i = 1;
        i < threads;
        ++i
    ) {

        workers.emplace_back(worker, i);
    }

    worker(0);

    for (auto& thread : workers) {

        thread.join();
    }

    for (const auto& error : errors) {

        if (error) {

            std::rethrow_exception(error);
        }
    }
}

} // namespace unidex
