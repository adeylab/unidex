#pragma once

#include "unidex/physical_group_batch_reader.hpp"
#include "unidex/sequencing_batch_pool.hpp"

#include <algorithm>
#include <atomic>
#include <barrier>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <exception>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>
#include <vector>
#include <time.h>

namespace unidex {

inline double p08_thread_cpu_seconds()
{
    timespec ts{};
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts) != 0)
        throw std::runtime_error("Cannot read thread CPU clock");
    return static_cast<double>(ts.tv_sec) + 1e-9 * ts.tv_nsec;
}

// A bounded, blocking, move-only channel. Close drains; cancel aborts.
// All participants are joined before queues or their contents are destroyed.
template<class T>
class P08Channel {
public:
    explicit P08Channel(std::size_t capacity) : capacity_(capacity) {
        if (!capacity_) throw std::invalid_argument("Zero channel capacity");
    }
    bool push(T value) {
        std::unique_lock lock(mutex_);
        changed_.wait(lock, [&] {
            return closed_ || cancelled_ || queue_.size() < capacity_;
        });
        if (closed_ || cancelled_) return false;
        queue_.push_back(std::move(value));
        peak_ = std::max(peak_, queue_.size());
        lock.unlock();
        changed_.notify_all();
        return true;
    }
    std::optional<T> pop() {
        std::unique_lock lock(mutex_);
        changed_.wait(lock, [&] {
            return cancelled_ || closed_ || !queue_.empty();
        });
        if (cancelled_ || queue_.empty()) return std::nullopt;
        std::optional<T> value(std::move(queue_.front()));
        queue_.pop_front();
        lock.unlock();
        changed_.notify_all();
        return value;
    }
    void close() {
        { std::lock_guard lock(mutex_); closed_ = true; }
        changed_.notify_all();
    }
    void cancel() {
        { std::lock_guard lock(mutex_); cancelled_ = true; }
        changed_.notify_all();
    }
    std::size_t peak() const {
        std::lock_guard lock(mutex_);
        return peak_;
    }
private:
    const std::size_t capacity_;
    mutable std::mutex mutex_;
    std::condition_variable changed_;
    std::deque<T> queue_;
    std::size_t peak_ = 0;
    bool closed_ = false, cancelled_ = false;
};

struct P08ChunkOptions {
    std::size_t reader_teams = 1;
    std::size_t processing_workers = 1;
    std::size_t chunk_size = 32768;
    std::size_t input_pool_batches = 4;
    std::size_t result_queue_batches = 4;
    std::uint64_t per_group_limit = 0;
    BundleReaderOptions readers;
    bool defer_fastq_decode = false;
    std::atomic<std::size_t>* progress_eof_groups = nullptr;
};

struct P08ChunkStats {
    std::vector<std::string> completion;
    std::vector<std::uint64_t> group_bundles;
    std::size_t reader_threads = 0, processing_workers = 0;
    std::size_t peak_active_groups = 0;
    std::size_t peak_input_queue = 0, peak_result_queue = 0;
    std::size_t peak_input_leases = 0;
    std::uint64_t chunks_read = 0, chunks_processed = 0, chunks_written = 0;
    double input_cpu_seconds = 0, worker_cpu_seconds = 0, consumer_cpu_seconds = 0;
    double fastq_decode_cpu_seconds = 0;
    double worker_input_wait_seconds = 0, worker_output_wait_seconds = 0;
    double reader_queue_wait_seconds = 0;
    std::vector<double> reader_fill_wall_seconds;
};

// One team per active physical group, one persistent reader per physical
// stream. Teams dynamically claim subsequent groups; every worker can consume
// any completed chunk. The caller thread is the only output manager owner.
// This engine is deliberately not used for strict order or a global prefix cap.
template<class Result, class Process, class Consume>
P08ChunkStats run_p08_chunks(
    const std::vector<std::vector<InputStreamSpec>>& groups,
    const P08ChunkOptions& options,
    Process&& process, Consume&& consume)
{
    if (groups.empty() || groups.front().empty() ||
        !options.reader_teams || options.reader_teams > groups.size() ||
        !options.processing_workers || !options.chunk_size ||
        !options.input_pool_batches || !options.result_queue_batches)
        throw std::invalid_argument("Invalid persistent chunk allocation");

    std::vector<std::string> names;
    for (const auto& stream : groups.front()) names.push_back(stream.name);
    for (const auto& group : groups) {
        if (group.size() != names.size())
            throw std::invalid_argument("Inconsistent physical stream count");
        for (std::size_t i=0; i<names.size(); ++i)
            if (group[i].name != names[i])
                throw std::invalid_argument("Inconsistent physical stream order");
    }

    const auto nstreams = names.size();
    auto layout = std::make_shared<const BatchStreamLayout>(names);
    SequencingBatchPool pool(layout, options.chunk_size, options.input_pool_batches);
    P08Channel<SequencingBatchLease> input(options.input_pool_batches);
    P08Channel<Result> output(options.result_queue_batches);

    struct Team {
        explicit Team(std::size_t n) : phase(static_cast<std::ptrdiff_t>(n)) {}
        std::barrier<> phase;
        PhysicalGroupBatchReader* reader = nullptr;
        SequencingBatch* batch = nullptr;
        bool stop = false;
    };
    std::vector<std::unique_ptr<Team>> teams;
    for (std::size_t i=0; i<options.reader_teams; ++i)
        teams.emplace_back(std::make_unique<Team>(nstreams));

    P08ChunkStats stats;
    stats.completion.assign(groups.size(), "not_started");
    stats.group_bundles.assign(groups.size(), 0);
    stats.reader_threads = options.reader_teams * nstreams;
    stats.processing_workers = options.processing_workers;
    std::vector<double> reader_cpu(stats.reader_threads, 0);
    std::vector<double> worker_cpu(options.processing_workers, 0);
    std::vector<double> decode_cpu(options.processing_workers, 0);
    std::vector<double> reader_fill_wall(stats.reader_threads, 0);
    std::vector<double> reader_queue_wait(teams.size(), 0);
    std::vector<double> worker_input_wait(options.processing_workers, 0);
    std::vector<double> worker_output_wait(options.processing_workers, 0);
    using WallClock=std::chrono::steady_clock;
    auto wall_elapsed=[](WallClock::time_point start){return std::chrono::duration<double>(WallClock::now()-start).count();};
    std::atomic<bool> cancelled{false};
    std::atomic<std::size_t> next_group{0}, active_groups{0}, peak_groups{0};
    std::atomic<std::size_t> readers_left{options.reader_teams};
    std::atomic<std::size_t> workers_left{options.processing_workers};
    std::atomic<std::uint64_t> chunks_read{0}, chunks_processed{0};
    std::mutex error_mutex;
    std::exception_ptr error;

    // A launch gate prevents partial thread creation from stranding a reader
    // team at a barrier. On failure no thread enters a barrier.
    std::mutex launch_mutex;
    std::condition_variable launch_changed;
    bool launched = false, launch_ok = false;
    auto await_launch = [&] {
        std::unique_lock lock(launch_mutex);
        launch_changed.wait(lock, [&] { return launched; });
        return launch_ok;
    };
    auto fail = [&](std::exception_ptr e) {
        { std::lock_guard lock(error_mutex); if (!error) error = e; }
        cancelled.store(true);
        input.cancel();
        output.cancel();
        pool.close();
    };
    auto peak_update = [](std::atomic<std::size_t>& peak, std::size_t n) {
        auto old = peak.load();
        while (n > old && !peak.compare_exchange_weak(old, n)) {}
    };
    auto fill = [&](Team& t, std::size_t stream) {
        try {
            if (!cancelled.load()) t.reader->fill_stream(stream, *t.batch);
        } catch (...) { fail(std::current_exception()); }
    };

    std::vector<std::thread> threads;
    threads.reserve(stats.reader_threads + options.processing_workers);
    try {
        for (std::size_t ti=0; ti<teams.size(); ++ti) {
            for (std::size_t si=1; si<nstreams; ++si) {
                threads.emplace_back([&, ti, si] {
                    if (!await_launch()) return;
                    auto& t = *teams[ti];
                    // CPU clock measurement must not bypass a barrier.
                    double cpu = 0;
                    try { cpu = p08_thread_cpu_seconds(); }
                    catch (...) { fail(std::current_exception()); }
                    while (true) {
                        t.phase.arrive_and_wait();
                        if (t.stop) break;
                        const auto fill_start=WallClock::now();
                        fill(t, si);
                        reader_fill_wall[ti*nstreams+si]+=wall_elapsed(fill_start);
                        t.phase.arrive_and_wait();
                    }
                    try { reader_cpu[ti*nstreams+si] = p08_thread_cpu_seconds()-cpu; }
                    catch (...) { fail(std::current_exception()); }
                });
            }
            threads.emplace_back([&, ti] {
                if (!await_launch()) return;
                auto& t = *teams[ti];
                double cpu = 0;
                try {
                    cpu = p08_thread_cpu_seconds();
                    while (!cancelled.load()) {
                        const auto gi = next_group.fetch_add(1);
                        if (gi >= groups.size()) break;
                        peak_update(peak_groups, active_groups.fetch_add(1)+1);
                        PhysicalGroupBatchReader reader(groups[gi], gi,
                            options.readers, options.per_group_limit, options.defer_fastq_decode);
                        stats.completion[gi] = "reading";
                        while (!cancelled.load()) {
                            auto lease = pool.acquire();
                            if (!lease) break;
                            if (!reader.begin_batch(**lease)) break;
                            t.reader = &reader;
                            t.batch = &**lease;
                            t.phase.arrive_and_wait();
                            const auto fill_start=WallClock::now();
                            fill(t, 0);
                            reader_fill_wall[ti*nstreams]+=wall_elapsed(fill_start);
                            t.phase.arrive_and_wait();
                            if (cancelled.load()) break;
                            const auto result = reader.finish_batch(**lease);
                            if (result.records) {
                                stats.group_bundles[gi] += result.records;
                                const auto push_start=WallClock::now();
                                const bool accepted=input.push(std::move(*lease));
                                reader_queue_wait[ti]+=wall_elapsed(push_start);
                                if (!accepted) break;
                                ++chunks_read;
                            }
                            if (result.completion != GroupReadCompletion::Reading) break;
                        }
                        stats.completion[gi] = group_read_completion_name(reader.completion());
                        if(options.progress_eof_groups && reader.completion()==GroupReadCompletion::Eof)
                            options.progress_eof_groups->fetch_add(1,std::memory_order_relaxed);
                        --active_groups;
                    }
                } catch (...) { fail(std::current_exception()); }
                // All helpers are waiting at the first barrier, even after
                // cancellation in a fill operation.
                t.stop = true;
                t.phase.arrive_and_wait();
                try { reader_cpu[ti*nstreams] = p08_thread_cpu_seconds()-cpu; }
                catch (...) { fail(std::current_exception()); }
                if (readers_left.fetch_sub(1)==1) input.close();
            });
        }
        for (std::size_t wi=0; wi<options.processing_workers; ++wi) {
            threads.emplace_back([&, wi] {
                if (!await_launch()) return;
                try {
                    const auto start = p08_thread_cpu_seconds();
                    while (true) {
                        const auto wait_start=WallClock::now();
                        auto lease=input.pop();
                        worker_input_wait[wi]+=wall_elapsed(wait_start);
                        if (!lease) break;
                        if ((*lease)->raw_fastq_pending()) {
                            const auto start_decode=p08_thread_cpu_seconds();
                            (*lease)->decode_raw_fastq(options.readers);
                            decode_cpu[wi]+=p08_thread_cpu_seconds()-start_decode;
                        }
                        auto result = process(wi, **lease);
                        // Return physical storage before waiting on the writer.
                        lease->release();
                        ++chunks_processed;
                        const auto push_start=WallClock::now();
                        const bool accepted=output.push(std::move(result));
                        worker_output_wait[wi]+=wall_elapsed(push_start);
                        if (!accepted) break;
                    }
                    worker_cpu[wi] = p08_thread_cpu_seconds()-start;
                } catch (...) { fail(std::current_exception()); }
                if (workers_left.fetch_sub(1)==1) output.close();
            });
        }
    } catch (...) { fail(std::current_exception()); }

    {
        std::lock_guard lock(launch_mutex);
        launch_ok = !cancelled.load();
        launched = true;
    }
    launch_changed.notify_all();

    try {
        const auto start = p08_thread_cpu_seconds();
        while (auto result = output.pop()) {
            consume(std::move(*result));
            ++stats.chunks_written;
        }
        stats.consumer_cpu_seconds = p08_thread_cpu_seconds()-start;
    } catch (...) { fail(std::current_exception()); }

    for (auto& thread : threads) thread.join();
    if (error) std::rethrow_exception(error);

    stats.chunks_read = chunks_read.load();
    stats.chunks_processed = chunks_processed.load();
    if (stats.chunks_read != stats.chunks_processed ||
        stats.chunks_read != stats.chunks_written)
        throw std::logic_error("Persistent chunk conservation failure");
    for (const auto& completion : stats.completion)
        if (completion != "eof" && completion != "limit_reached")
            throw std::logic_error("Incomplete persistent input traversal");
    stats.peak_active_groups = peak_groups.load();
    stats.peak_input_queue = input.peak();
    stats.peak_result_queue = output.peak();
    stats.peak_input_leases = pool.statistics().peak_outstanding;
    for (auto cpu : reader_cpu) stats.input_cpu_seconds += cpu;
    for (auto cpu : worker_cpu) stats.worker_cpu_seconds += cpu;
    for (auto cpu : decode_cpu) stats.fastq_decode_cpu_seconds += cpu;
    for(auto t:worker_input_wait)stats.worker_input_wait_seconds+=t;
    for(auto t:worker_output_wait)stats.worker_output_wait_seconds+=t;
    for(auto t:reader_queue_wait)stats.reader_queue_wait_seconds+=t;
    stats.reader_fill_wall_seconds=std::move(reader_fill_wall);
    return stats;
}

} // namespace unidex
