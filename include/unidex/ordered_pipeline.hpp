#pragma once

#include <condition_variable>
#include <cstddef>
#include <deque>
#include <exception>
#include <functional>
#include <map>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

namespace unidex {

template <typename Batch>
class OrderedPipeline {

public:

    using Producer =
        std::function<std::optional<Batch>()>;

    using Processor =
        std::function<void(Batch&)>;

    OrderedPipeline(
        std::size_t workers,
        std::size_t capacity,
        Producer producer,
        Processor processor
    )
        : capacity_(capacity),
          producer_(std::move(producer)),
          processor_(std::move(processor)),
          inline_processing_(workers == 0)
    {
        if (!capacity_) {

            throw std::invalid_argument(
                "Pipeline capacity must be positive"
            );
        }

        try {

            workers_.reserve(workers);

            for (std::size_t i = 0; i < workers; ++i) {

                workers_.emplace_back(
                    [this]() { worker_loop(); }
                );
            }

            reader_ = std::jthread(
                [this]() { producer_loop(); }
            );

        } catch (...) {

            cancel();

            join();

            throw;
        }
    }

    OrderedPipeline(const OrderedPipeline&) = delete;

    OrderedPipeline& operator=(
        const OrderedPipeline&
    ) = delete;

    ~OrderedPipeline()
    {
        cancel();

        join();
    }

    // Deliver results in producer order.
    // The consumer owns the returned batch.

    bool next(Batch& output)
    {
        std::unique_lock lock(mutex_);

        changed_.wait(lock, [&]() {

            return error_
                || cancelled_
                || ready_.contains(next_output_)
                || (
                    producer_done_
                    && next_output_ == submitted_
                );
        });

        if (error_) {

            std::rethrow_exception(error_);
        }

        if (cancelled_) {

            throw std::runtime_error(
                "Ordered pipeline cancelled"
            );
        }

        auto it = ready_.find(next_output_);

        if (it == ready_.end()) {

            return false;
        }

        output = std::move(it->second);

        ready_.erase(it);

        ++next_output_;

        lock.unlock();

        changed_.notify_all();

        return true;
    }

    void join()
    {
        if (reader_.joinable()) {

            reader_.join();
        }

        for (auto& worker : workers_) {

            if (worker.joinable()) {

                worker.join();
            }
        }
    }

    void check_error()
    {
        std::lock_guard lock(mutex_);

        if (error_) {

            std::rethrow_exception(error_);
        }
    }

    std::size_t peak_pending_batches()
    {
        std::lock_guard lock(mutex_);

        return peak_pending_;
    }

private:

    struct Job {

        std::size_t ordinal;

        Batch batch;
    };

    void cancel()
    {
        {
            std::lock_guard lock(mutex_);

            cancelled_ = true;
        }

        changed_.notify_all();
    }

    void fail()
    {
        {
            std::lock_guard lock(mutex_);

            if (!error_) {

                error_ = std::current_exception();
            }

            cancelled_ = true;
        }

        changed_.notify_all();
    }

    void producer_loop()
    {
        try {

            while (true) {

                {
                    std::unique_lock lock(mutex_);

                    changed_.wait(lock, [&]() {

                        return cancelled_
                            || submitted_ - next_output_
                                < capacity_;
                    });

                    if (cancelled_) {

                        return;
                    }
                }

                auto batch = producer_();

                if (!batch) {

                    {
                        std::lock_guard lock(mutex_);

                        producer_done_ = true;
                    }

                    changed_.notify_all();

                    return;
                }

                // Two-thread execution:
                // reader also performs assay processing.

                if (inline_processing_) {

                    processor_(*batch);
                }

                {
                    std::lock_guard lock(mutex_);

                    if (cancelled_) {

                        return;
                    }

                    const auto ordinal = submitted_++;

                    if (inline_processing_) {

                        ready_.emplace(
                            ordinal,
                            std::move(*batch)
                        );

                    } else {

                        pending_.push_back({
                            ordinal,
                            std::move(*batch)
                        });
                    }

                    const auto outstanding =
                        submitted_ - next_output_;

                    if (outstanding > peak_pending_) {

                        peak_pending_ = outstanding;
                    }
                }

                changed_.notify_all();
            }

        } catch (...) {

            fail();
        }
    }

    void worker_loop()
    {
        try {

            while (true) {

                std::optional<Job> job;

                {
                    std::unique_lock lock(mutex_);

                    changed_.wait(lock, [&]() {

                        return cancelled_
                            || producer_done_
                            || !pending_.empty();
                    });

                    if (cancelled_) {

                        return;
                    }

                    if (pending_.empty()) {

                        return;
                    }

                    job.emplace(
                        std::move(pending_.front())
                    );

                    pending_.pop_front();
                }

                processor_(job->batch);

                {
                    std::lock_guard lock(mutex_);

                    if (cancelled_) {

                        return;
                    }

                    ready_.emplace(
                        job->ordinal,
                        std::move(job->batch)
                    );
                }

                changed_.notify_all();
            }

        } catch (...) {

            fail();
        }
    }

    std::size_t capacity_;

    Producer producer_;

    Processor processor_;

    bool inline_processing_;

    std::mutex mutex_;

    std::condition_variable changed_;

    std::deque<Job> pending_;

    std::map<std::size_t, Batch> ready_;

    std::size_t submitted_ = 0;

    std::size_t next_output_ = 0;

    std::size_t peak_pending_ = 0;

    bool producer_done_ = false;

    bool cancelled_ = false;

    std::exception_ptr error_;

    std::vector<std::jthread> workers_;

    std::jthread reader_;
};

} // namespace unidex
