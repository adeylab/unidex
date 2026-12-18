#pragma once

#include "unidex/execution_task_pool.hpp"
#include "unidex/physical_group_batch_reader.hpp"
#include "unidex/sequencing_batch_pool.hpp"
#include "unidex/input_discovery.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <deque>
#include <functional>
#include <future>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace unidex {

struct RelaxedBatchPipelineOptions {

    // Excludes the coordinator and separately
    // allocated codec workers.

    std::size_t workers = 0;

    std::size_t active_groups = 1;

    std::size_t batch_capacity = 32768;

    std::size_t molecular_slice_size = 2048;

    std::uint64_t max_records = 0;

    std::uint64_t max_records_per_group = 0;

    BundleReaderOptions reader_options;
};


struct RelaxedBatchPipelineStatistics {

    std::uint64_t bundles_read = 0;

    std::uint64_t batches_processed = 0;

    std::size_t peak_active_groups = 0;

    std::size_t peak_outstanding_batches = 0;

    std::size_t peak_task_queue = 0;

    std::size_t peak_active_tasks = 0;

    double reading_seconds = 0;

    double processing_seconds = 0;
};


// Generic physical-group scheduler.
//
// The processor receives an immutable sequencing batch
// and returns an owning result. Results must not retain
// references or views into the input batch.
//
// All coordinator methods must be called by one thread.

template <typename Result>
class RelaxedBatchPipeline {

public:

    using Processor =
        std::function<
            Result(
                const SequencingBatch&,
                std::size_t,
                std::size_t
            )
        >;

    RelaxedBatchPipeline(
        const InputManifest& manifest,
        RelaxedBatchPipelineOptions options,
        Processor processor
    )
        : manifest_(manifest),
          options_(std::move(options)),
          processor_(std::move(processor)),
          completion_(
              manifest.groups.size(),
              "not_started"
          ),
          tasks_(
              options_.workers,
              queue_capacity(options_)
          )
    {
        if (
            !options_.active_groups
            || !options_.batch_capacity
            || !options_.molecular_slice_size
            || !processor_
        ) {
            throw std::invalid_argument(
                "Invalid relaxed pipeline options"
            );
        }
    }

    RelaxedBatchPipeline(
        const RelaxedBatchPipeline&
    ) = delete;

    RelaxedBatchPipeline& operator=(
        const RelaxedBatchPipeline&
    ) = delete;

    ~RelaxedBatchPipeline()
    {
        // Finish running tasks before destroying
        // readers or releasing their batch storage.

        tasks_.cancel();

        tasks_.join();
    }

    bool next(Result& output)
    {
        if (failed_) {
            throw std::logic_error(
                "Relaxed pipeline has failed"
            );
        }

        try {

            while (true) {

                if (collect_result(output)) {

                    return true;
                }

                activate_groups();

                bool progress = false;

                for (auto& group : groups_) {

                    progress |= advance_group(*group);
                }

                remove_completed_groups();

                if (
                    groups_.empty()
                    && pending_.empty()
                    && (
                        next_group_ == manifest_.groups.size()
                        || limit_reached()
                    )
                ) {

                    return false;
                }

                if (!options_.workers) {

                    progress |= tasks_.run_one();
                }

                if (!progress) {

                    const auto token =
                        tasks_.progress_token();

                    tasks_.wait_for_progress(
                        token,
                        std::chrono::milliseconds(1)
                    );
                }
            }

        } catch (...) {

            failed_ = true;

            tasks_.cancel();

            tasks_.join();

            for (auto& group : groups_) {

                group->reader->fail();
            }

            throw;
        }
    }


    // Submit additional application work to the same
    // bounded task pool used by physical input and
    // molecular processing.
    //
    // Coordinator only. Worker tasks must never wait
    // for other tasks in this pool.

    template <typename Function>
    auto submit_downstream(Function&& function)
    {
        if (failed_) {

            throw std::logic_error(
                "Cannot submit to failed pipeline"
            );
        }

        while (true) {

            auto accepted = tasks_.try_submit(
                ExecutionPriority::Downstream,
                std::forward<Function>(function)
            );

            if (accepted) {

                return std::move(*accepted);
            }

            if (tasks_.statistics().closed) {

                throw std::runtime_error(
                    "Downstream execution pool is closed"
                );
            }

            coordinator_progress();
        }
    }

    // A zero-worker pipeline executes queued tasks on
    // its coordinator. Other configurations wait for
    // progress without exceeding the worker budget.

    void coordinator_progress()
    {
        const auto token =
            tasks_.progress_token();

        if (!options_.workers && tasks_.run_one()) {

            return;
        }

        tasks_.wait_for_progress(
            token,
            std::chrono::milliseconds(1)
        );
    }

    const RelaxedBatchPipelineOptions&
    options() const noexcept
    {
        return options_;
    }

    ExecutionTaskPoolStatistics
    task_statistics() const
    {
        return tasks_.statistics();
    }

    std::size_t exhausted_groups() const
    {
        return std::count(
            completion_.begin(),
            completion_.end(),
            "eof"
        );
    }

    const std::vector<std::string>&
    group_completion() const noexcept
    {
        return completion_;
    }

    bool traversed_all_groups() const noexcept
    {
        return std::all_of(
            completion_.begin(),
            completion_.end(),
            [](const auto& status) {
                return status == "eof"
                    || status == "limit_reached";
            }
        );
    }

    std::size_t capped_groups() const
    {
        return std::count(
            completion_.begin(),
            completion_.end(),
            "limit_reached"
        );
    }

    RelaxedBatchPipelineStatistics
    statistics() const
    {
        auto result = statistics_;

        const auto task_stats =
            tasks_.statistics();

        result.peak_task_queue =
            task_stats.peak_queued;

        result.peak_active_tasks =
            task_stats.peak_active;

        return result;
    }

private:

    using Clock = std::chrono::steady_clock;

    using Seconds =
        std::chrono::duration<double>;

    struct FillTask {

        std::future<StreamFillResult> future;
    };

    struct Processed {

        Result result;

        double seconds;
    };

    struct Pending {

        std::future<Processed> future;
    };

    struct Group {

        std::size_t index = 0;

        std::unique_ptr<PhysicalGroupBatchReader>
            reader;

        std::unique_ptr<SequencingBatchPool>
            pool;

        std::optional<SequencingBatchLease>
            filling;

        std::vector<FillTask> fills;

        std::size_t next_stream = 0;

        std::size_t reserved = 0;

        Clock::time_point read_start;

        bool terminal = false;

        bool sealed = false;

        std::shared_ptr<SequencingBatchLease>
            processing_batch;

        std::size_t next_slice = 0;
    };

    static std::size_t queue_capacity(
        const RelaxedBatchPipelineOptions& options
    )
    {
        return std::max<std::size_t>(
            16,
            4 * options.workers
                + 4 * options.active_groups
        );
    }

    bool limit_reached() const noexcept
    {
        return options_.max_records
            && statistics_.bundles_read
                >= options_.max_records;
    }

    std::uint64_t remaining_budget() const
    {
        if (!options_.max_records) {

            return options_.batch_capacity;
        }

        const auto committed =
            statistics_.bundles_read
            + reserved_records_;

        if (committed >= options_.max_records)
            return 0;

        return options_.max_records - committed;
    }

    void activate_groups()
    {
        while (
            groups_.size() < options_.active_groups
            && next_group_ < manifest_.groups.size()
            && !limit_reached()
        ) {

            auto group =
                std::make_unique<Group>();

            group->index = next_group_;

            group->reader =
                std::make_unique<
                    PhysicalGroupBatchReader
                >(
                    manifest_.groups.at(
                        next_group_
                    ).stream_specs(),
                    next_group_,
                    options_.reader_options,
                    options_.max_records_per_group
                );

            group->pool =
                std::make_unique<
                    SequencingBatchPool
                >(
                    group->reader->layout(),
                    options_.batch_capacity,
                    2
                );

            completion_.at(next_group_) =
                "reading";

            groups_.push_back(
                std::move(group)
            );

            ++next_group_;
        }

        statistics_.peak_active_groups =
            std::max(
                statistics_.peak_active_groups,
                groups_.size()
            );
    }

    bool start_fill(Group& group)
    {
        if (group.terminal || group.filling)
            return false;

        const auto remaining =
            remaining_budget();

        if (!remaining) {

            if (limit_reached()) {

                completion_.at(group.index) =
                    "global_limit_reached";

                group.terminal = true;

                return true;
            }

            return false;
        }

        // Handle a final partial global-limit batch
        // using an exactly sized temporary pool.

        const auto capacity =
            static_cast<std::size_t>(
                std::min<std::uint64_t>(
                    remaining,
                    options_.batch_capacity
                )
            );

        if (capacity == options_.batch_capacity) {

            group.filling =
                group.pool->try_acquire();

        } else {

            SequencingBatchPool tail(
                group.reader->layout(),
                capacity,
                1
            );

            group.filling =
                tail.try_acquire();

            // The lease retains its shared pool
            // state after this local pool is closed.
        }

        if (!group.filling)
            return false;

        const auto requested =
            group.reader->begin_batch(
                **group.filling
            );

        if (!requested) {

            group.filling.reset();

            group.terminal = true;

            completion_.at(group.index) =
                group_read_completion_name(
                    group.reader->completion()
                );

            return true;
        }

        group.reserved = requested;

        reserved_records_ += requested;

        group.next_stream = 0;

        group.sealed = false;

        group.fills.clear();

        group.read_start = Clock::now();

        return true;
    }

    bool submit_fills(Group& group)
    {
        bool progress = false;

        auto* batch = &**group.filling;

        auto* reader = group.reader.get();

        const auto streams =
            reader->layout()->size();

        while (group.next_stream < streams) {

            const auto stream =
                group.next_stream;

            auto future = tasks_.try_submit(
                ExecutionPriority::Input,
                [reader, batch, stream]() {

                    return reader->fill_stream(
                        stream,
                        *batch
                    );
                }
            );

            if (!future)
                break;

            group.fills.push_back(
                {std::move(*future)}
            );

            ++group.next_stream;

            progress = true;
        }

        return progress;
    }

    bool finish_fill(Group& group)
    {
        if (
            group.next_stream
            != group.reader->layout()->size()
        ) {
            return false;
        }

        for (auto& fill : group.fills) {

            if (
                fill.future.wait_for(
                    std::chrono::milliseconds(0)
                )
                != std::future_status::ready
            ) {
                return false;
            }
        }

        for (auto& fill : group.fills)
            (void)fill.future.get();

        group.fills.clear();

        const auto result =
            group.reader->finish_batch(
                **group.filling
            );

        if (result.records > group.reserved) {

            throw std::logic_error(
                "Physical input exceeded reservation"
            );
        }

        reserved_records_ -= group.reserved;

        group.reserved = 0;

        statistics_.bundles_read +=
            result.records;

        statistics_.reading_seconds +=
            Seconds(
                Clock::now() - group.read_start
            ).count();

        completion_.at(group.index) =
            group_read_completion_name(
                result.completion
            );

        group.terminal =
            result.completion
                == GroupReadCompletion::Eof
            || result.completion
                == GroupReadCompletion::LimitReached;

        if (!result.records) {

            group.filling.reset();

            group.sealed = false;

            return true;
        }

        group.sealed = true;

        return true;
    }


    bool submit_processing(Group& group)
    {
        const auto maximum =
            2 * options_.active_groups
            + std::max<std::size_t>(
                1,
                2 * options_.workers
            );

        if (!group.processing_batch) {

            if (!group.filling || !group.sealed)
                return false;

            group.processing_batch =
                std::make_shared<
                    SequencingBatchLease
                >(
                    std::move(*group.filling)
                );

            group.filling.reset();

            group.sealed = false;

            group.next_slice = 0;
        }

        bool progress = false;

        auto owned = group.processing_batch;

        const auto count = (**owned).size();

        while (
            group.next_slice < count
            && pending_.size() < maximum
        ) {

            const auto begin =
                group.next_slice;

            const auto end =
                begin + std::min(
                    options_.molecular_slice_size,
                    count - begin
                );

            auto future = tasks_.try_submit(
                ExecutionPriority::Molecular,
                [this, owned, begin, end]() {

                    const auto start =
                        Clock::now();

                    auto result = processor_(
                        **owned,
                        begin,
                        end
                    );

                    const double seconds =
                        Seconds(
                            Clock::now() - start
                        ).count();

                    return Processed{
                        std::move(result),
                        seconds
                    };
                }
            );

            if (!future)
                break;

            pending_.push_back(
                {std::move(*future)}
            );

            group.next_slice = end;

            progress = true;

            statistics_.peak_outstanding_batches =
                std::max(
                    statistics_.peak_outstanding_batches,
                    pending_.size()
                );
        }

        if (group.next_slice == count) {

            // Accepted molecular tasks retain shared
            // ownership until their captures are released.

            group.processing_batch.reset();

            group.next_slice = 0;

            progress = true;
        }

        return progress;
    }


    bool advance_group(Group& group)
    {
        bool progress = false;

        if (group.processing_batch) {

            progress |= submit_processing(group);

            if (group.processing_batch)
                return progress;
        }

        if (!group.filling) {

            progress |= start_fill(group);
        }

        if (!group.filling)
            return progress;

        if (!group.sealed) {

            progress |= submit_fills(group);

            progress |= finish_fill(group);
        }

        if (group.filling && group.sealed) {

            progress |= submit_processing(group);
        }

        return progress;
    }

    bool collect_result(Result& output)
    {
        for (
            auto it = pending_.begin();
            it != pending_.end();
            ++it
        ) {

            if (
                it->future.wait_for(
                    std::chrono::milliseconds(0)
                )
                != std::future_status::ready
            ) {
                continue;
            }

            auto result =
                it->future.get();

            output =
                std::move(result.result);

            statistics_.processing_seconds +=
                result.seconds;

            ++statistics_.batches_processed;

            pending_.erase(it);

            return true;
        }

        return false;
    }

    void remove_completed_groups()
    {
        groups_.erase(
            std::remove_if(
                groups_.begin(),
                groups_.end(),
                [](const auto& group) {

                    return group->terminal
                        && !group->filling
                        && !group->processing_batch;
                }
            ),
            groups_.end()
        );
    }

    InputManifest manifest_;

    RelaxedBatchPipelineOptions options_;

    Processor processor_;

    std::vector<std::string> completion_;

    std::vector<std::unique_ptr<Group>> groups_;

    std::deque<Pending> pending_;

    std::size_t next_group_ = 0;

    std::uint64_t reserved_records_ = 0;

    bool failed_ = false;

    RelaxedBatchPipelineStatistics statistics_;

    // Destroy the task pool before any task-owned
    // reader or batch resources.

    ExecutionTaskPool tasks_;
};

} // namespace unidex
