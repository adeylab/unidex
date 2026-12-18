#pragma once

#include <array>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <future>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

namespace unidex {

enum class ExecutionPriority : std::size_t {

    Downstream = 0,

    Molecular = 1,

    Input = 2
};


struct ExecutionTaskPoolStatistics {

    std::size_t workers = 0;

    std::size_t capacity = 0;

    std::size_t queued = 0;

    std::size_t active = 0;

    std::size_t peak_queued = 0;

    std::size_t peak_active = 0;

    std::uint64_t submitted = 0;

    std::uint64_t completed = 0;

    std::uint64_t cancelled = 0;

    std::uint64_t rejected = 0;

    bool closed = false;
};


// General-purpose bounded execution pool.
//
// Tasks never create additional application workers.
//
// Submission is nonblocking. When the pending queue is
// full, the coordinator must wait for progress or defer
// the submission.
//
// Workers must not wait for other tasks in this pool.
//
// Task exceptions are retained by their futures.
//
// The coordinator is responsible for checking every
// accepted future before successful publication.

class ExecutionTaskPool {

public:

    explicit ExecutionTaskPool(
        std::size_t workers,
        std::size_t capacity
    )
        : capacity_(capacity)
    {
        if (!capacity_) {

            throw std::invalid_argument(
                "Task queue capacity must be positive"
            );
        }

        try {

            workers_.reserve(workers);

            for (
                std::size_t i = 0;
                i < workers;
                ++i
            ) {

                workers_.emplace_back(
                    [this]() {
                        worker_loop();
                    }
                );
            }

        } catch (...) {

            cancel();

            join();

            throw;
        }
    }


    ExecutionTaskPool(
        const ExecutionTaskPool&
    ) = delete;

    ExecutionTaskPool& operator=(
        const ExecutionTaskPool&
    ) = delete;


    ~ExecutionTaskPool()
    {
        cancel();

        join();
    }


    // A rejected submission does not consume the
    // supplied callable or its move-only captures.

    template <typename Function>
    auto try_submit(
        ExecutionPriority priority,
        Function&& function
    )
        -> std::optional<
            std::future<
                std::invoke_result_t<
                    std::decay_t<Function>&
                >
            >
        >
    {
        using Result =
            std::invoke_result_t<
                std::decay_t<Function>&
            >;

        const auto index =
            static_cast<std::size_t>(priority);

        if (index >= queues_.size()) {

            throw std::invalid_argument(
                "Invalid execution task priority"
            );
        }

        std::unique_lock lock(mutex_);

        if (closed_ || queued_ >= capacity_) {

            ++rejected_;

            return std::nullopt;
        }

        // Move-only packaged task, wrapped for storage
        // in a common void-returning task queue.

        std::packaged_task<Result()> typed_task(
            std::forward<Function>(function)
        );

        auto future = typed_task.get_future();

        std::packaged_task<void()> task(
            [typed = std::move(typed_task)]()
                mutable {

                typed();
            }
        );

        queues_[index].push_back(
            std::move(task)
        );

        ++queued_;

        ++submitted_;

        if (queued_ > peak_queued_)
            peak_queued_ = queued_;

        ++generation_;

        lock.unlock();

        changed_.notify_all();

        return std::optional<
            std::future<Result>
        >(
            std::move(future)
        );
    }


    // Execute one queued task on the calling thread.
    //
    // Intended for zero-worker execution and optional
    // coordinator participation when budgeted.

    bool run_one()
    {
        std::optional<Task> task;

        {
            std::lock_guard lock(mutex_);

            task = take_locked();
        }

        if (!task)
            return false;

        execute(*task);

        return true;
    }


    // A progress token allows the coordinator to wait
    // without losing notifications between inspecting
    // futures and entering a wait.

    std::uint64_t progress_token() const
    {
        std::lock_guard lock(mutex_);

        return generation_;
    }


    bool wait_for_progress(
        std::uint64_t previous,
        std::chrono::milliseconds timeout
    )
    {
        std::unique_lock lock(mutex_);

        return changed_.wait_for(
            lock,
            timeout,
            [&]() {

                return generation_ != previous
                    || cancelled_;
            }
        );
    }


    // Stop accepting new work, but allow all accepted
    // tasks to complete.

    void close()
    {
        {
            std::lock_guard lock(mutex_);

            closed_ = true;

            ++generation_;
        }

        changed_.notify_all();
    }


    // Discard queued tasks. Running tasks must finish.
    //
    // Futures for discarded tasks become ready with
    // broken-promise exceptions.
    //
    // Destroy cancelled task captures outside the
    // scheduler lock.

    void cancel()
    {
        std::array<std::deque<Task>, 3> abandoned;

        {
            std::lock_guard lock(mutex_);

            closed_ = true;

            cancelled_ = true;

            abandoned.swap(queues_);

            cancelled_count_ += queued_;

            queued_ = 0;

            ++generation_;
        }

        changed_.notify_all();
    }


    // Drain and join after all required task submissions.
    //
    // Must only be called from the owning coordinator.

    void join()
    {
        close();

        if (workers_.empty()) {

            while (run_one()) {
            }
        }

        for (auto& worker : workers_) {

            if (worker.joinable())
                worker.join();
        }
    }


    ExecutionTaskPoolStatistics statistics() const
    {
        std::lock_guard lock(mutex_);

        ExecutionTaskPoolStatistics result;

        result.workers = workers_.size();

        result.capacity = capacity_;

        result.queued = queued_;

        result.active = active_;

        result.peak_queued = peak_queued_;

        result.peak_active = peak_active_;

        result.submitted = submitted_;

        result.completed = completed_;

        result.cancelled = cancelled_count_;

        result.rejected = rejected_;

        result.closed = closed_;

        return result;
    }


private:

    using Task = std::packaged_task<void()>;


    std::optional<Task> take_locked()
    {
        if (cancelled_ || !queued_)
            return std::nullopt;

        for (auto& queue : queues_) {

            if (queue.empty())
                continue;

            std::optional<Task> task(
                std::move(queue.front())
            );

            queue.pop_front();

            --queued_;

            ++active_;

            if (active_ > peak_active_)
                peak_active_ = active_;

            ++generation_;

            return task;
        }

        throw std::logic_error(
            "Execution task queue accounting mismatch"
        );
    }


    void execute(Task& task)
    {
        // User-callable exceptions are captured by
        // the packaged task's future.

        task();

        {
            std::lock_guard lock(mutex_);

            --active_;

            ++completed_;

            ++generation_;
        }

        changed_.notify_all();
    }


    void worker_loop()
    {
        while (true) {

            std::optional<Task> task;

            {
                std::unique_lock lock(mutex_);

                changed_.wait(
                    lock,
                    [&]() {

                        return cancelled_
                            || closed_
                            || queued_ != 0;
                    }
                );

                if (cancelled_)
                    return;

                if (!queued_ && closed_)
                    return;

                task = take_locked();
            }

            if (task)
                execute(*task);
        }
    }


    const std::size_t capacity_;

    mutable std::mutex mutex_;

    std::condition_variable changed_;

    std::array<std::deque<Task>, 3> queues_;

    std::vector<std::thread> workers_;

    std::size_t queued_ = 0;

    std::size_t active_ = 0;

    std::size_t peak_queued_ = 0;

    std::size_t peak_active_ = 0;

    std::uint64_t submitted_ = 0;

    std::uint64_t completed_ = 0;

    std::uint64_t cancelled_count_ = 0;

    std::uint64_t rejected_ = 0;

    std::uint64_t generation_ = 0;

    bool closed_ = false;

    bool cancelled_ = false;
};

} // namespace unidex
