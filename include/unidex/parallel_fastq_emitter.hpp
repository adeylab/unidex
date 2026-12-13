#pragma once

#include "unidex/fastq_fragment.hpp"
#include "unidex/fastq_fragment_bundle.hpp"
#include "unidex/partition_manager.hpp"
#include "unidex/partition_router.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <future>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace unidex {


struct FastqBatchEstimate {

    std::size_t bundles = 0;

    std::size_t memory_bytes = 0;

    std::size_t text_bytes = 0;
};


struct ParallelFastqEmitterStatistics {

    std::uint64_t bundles_accepted = 0;

    std::uint64_t destination_batches_accepted = 0;

    std::size_t maximum_destination_batch_bundles = 0;

    std::uint64_t bundles_written = 0;

    std::uint64_t records_written = 0;

    std::uint64_t fragments_submitted = 0;

    std::uint64_t fragments_written = 0;

    std::uint64_t compressed_bytes = 0;

    std::uint64_t uncompressed_bytes = 0;

    std::uint64_t target_flushes = 0;

    std::uint64_t pressure_flushes = 0;

    std::uint64_t final_flushes = 0;

    std::size_t peak_buffered_destinations = 0;

    std::size_t peak_pending_fragments = 0;

    std::size_t peak_estimated_bytes = 0;

    double encoding_worker_seconds = 0;

    double physical_write_seconds = 0;
};


// Coordinator-owned destination accumulation.
//
// Pipeline must provide:
//
//   submit_downstream(callable)
//   coordinator_progress()
//
// All formatting and compression tasks own their
// inputs and do not access the emitter itself.

template <typename Pipeline>
class ParallelFastqEmitter {

public:

    ParallelFastqEmitter(
        Pipeline& pipeline,
        PartitionManager& partitions,
        std::size_t target_bytes,
        std::size_t memory_budget,
        std::size_t maximum_pending
    )
        : pipeline_(pipeline),
          partitions_(partitions),
          target_bytes_(target_bytes),
          memory_budget_(memory_budget),
          maximum_pending_(maximum_pending)
    {
        if (
            !target_bytes_
            || !memory_budget_
            || !maximum_pending_
        ) {

            throw std::invalid_argument(
                "Invalid parallel FASTQ emitter settings"
            );
        }

        target_bytes_ = std::min(
            target_bytes_,
            memory_budget_
        );
    }

    ParallelFastqEmitter(
        const ParallelFastqEmitter&
    ) = delete;

    ParallelFastqEmitter& operator=(
        const ParallelFastqEmitter&
    ) = delete;



    // Worker-safe: reads only the supplied task-owned
    // output records. No emitter state is accessed.

    static FastqBatchEstimate estimate_batch(
        const std::vector<OutputBundle>& bundles,
        OutputLayout layout
    )
    {
        FastqBatchEstimate estimate;

        estimate.bundles = bundles.size();

        const bool paired =
            layout == OutputLayout::PairedEnd;

        for (const auto& bundle : bundles) {

            if (
                bundle.second.has_value()
                != paired
            ) {

                throw std::invalid_argument(
                    "FASTQ output mate mismatch"
                );
            }

            const auto memory =
                estimated_bundle_memory(bundle);

            const auto text =
                estimated_fastq_bytes(bundle);

            if (
                memory >
                    std::numeric_limits<std::size_t>::max()
                    - estimate.memory_bytes
                || text >
                    std::numeric_limits<std::size_t>::max()
                    - estimate.text_bytes
            ) {

                throw std::overflow_error(
                    "FASTQ batch memory estimate overflow"
                );
            }

            estimate.memory_bytes += memory;

            estimate.text_bytes += text;
        }

        return estimate;
    }


    // Coordinator only.
    //
    // Admit an entire finalized destination batch.
    // The estimate was calculated by its worker.

    void append_batch(
        const PartitionDestination& destination,
        const UnifiedOutputOptions& options,
        std::vector<OutputBundle>&& bundles,
        const FastqBatchEstimate& estimate
    )
    {
        if (finished_) {

            throw std::logic_error(
                "FASTQ emitter already finalized"
            );
        }

        if (
            destination.format != OutputFormat::Fastq
            || options.format != OutputFormat::Fastq
            || destination.layout != options.layout
        ) {

            throw std::invalid_argument(
                "Invalid FASTQ emission destination"
            );
        }

        if (
            bundles.empty()
            || bundles.size() != estimate.bundles
            || !estimate.memory_bytes
            || !estimate.text_bytes
        ) {

            throw std::logic_error(
                "Invalid FASTQ destination batch estimate"
            );
        }

        // One capacity check per destination batch.

        make_room(estimate.memory_bytes);

        auto [it, inserted] =
            buffers_.try_emplace(
                destination.identity
            );

        auto& buffer = it->second;

        if (inserted) {

            buffer.destination = destination;

            buffer.options = options;

        } else {

            verify_destination(
                buffer.destination,
                destination
            );
        }

        // Transfer the entire vector when possible.
        // Otherwise move its records into existing storage.

        if (buffer.bundles.empty()) {

            buffer.bundles = std::move(bundles);

        } else {

            buffer.bundles.insert(
                buffer.bundles.end(),
                std::make_move_iterator(bundles.begin()),
                std::make_move_iterator(bundles.end())
            );

            bundles.clear();
        }

        buffer.estimated_bytes +=
            estimate.memory_bytes;

        buffer.text_bytes +=
            estimate.text_bytes;

        buffered_bytes_ +=
            estimate.memory_bytes;

        statistics_.bundles_accepted +=
            estimate.bundles;

        ++statistics_.destination_batches_accepted;

        statistics_.maximum_destination_batch_bundles =
            std::max(
                statistics_.maximum_destination_batch_bundles,
                estimate.bundles
            );

        statistics_.peak_buffered_destinations =
            std::max(
                statistics_.peak_buffered_destinations,
                buffers_.size()
            );

        update_peak_memory();

        // The target remains soft: a complete destination
        // batch is never split merely to hit an exact size.

        if (
            buffer.text_bytes >= target_bytes_
            || buffer.estimated_bytes >= memory_budget_
        ) {

            flush(it, FlushReason::Target);
        }
    }


    // Poll completed fragments once per finalized slice,
    // rather than once per molecular record.

    void drain_ready()
    {
        while (collect(false)) {
        }
    }


    void finish()
    {
        if (finished_)
            return;

        while (!buffers_.empty()) {

            flush(
                buffers_.begin(),
                FlushReason::Final
            );
        }

        while (!pending_.empty()) {

            collect(true);
        }

        if (
            statistics_.bundles_written
            != statistics_.bundles_accepted
            || statistics_.fragments_submitted
                != statistics_.fragments_written
            || buffered_bytes_
            || pending_bytes_
        ) {

            throw std::runtime_error(
                "FASTQ emitter final accounting mismatch"
            );
        }

        finished_ = true;
    }


    const ParallelFastqEmitterStatistics&
    statistics() const noexcept
    {
        return statistics_;
    }


private:

    using Clock =
        std::chrono::steady_clock;

    using Seconds =
        std::chrono::duration<double>;


    enum class FlushReason {

        Target,

        Pressure,

        Final
    };


    struct Buffer {

        PartitionDestination destination;

        UnifiedOutputOptions options;

        std::vector<OutputBundle> bundles;

        std::size_t estimated_bytes = 0;

        std::size_t text_bytes = 0;
    };


    struct EncodedResult {

        PartitionDestination destination;

        EncodedFastqBundle fragment;

        double seconds = 0;
    };


    struct Pending {

        std::future<EncodedResult> future;

        std::size_t estimated_bytes = 0;
    };


    using Buffers =
        std::map<PartitionIdentity, Buffer>;


    static std::size_t estimated_record_memory(
        const OutputRecord& record
    )
    {
        std::size_t bytes =
            record.name.capacity()
            + record.sequence.capacity();

        if (record.qualities) {

            bytes +=
                record.qualities->capacity()
                * sizeof(std::uint8_t);
        }

        if (record.read_group) {

            bytes +=
                record.read_group->capacity();
        }

        for (const auto& [key, value] :
            record.string_tags) {

            bytes +=
                key.capacity()
                + value.capacity()
                + 96;
        }

        return bytes;
    }


    static std::size_t estimated_bundle_memory(
        const OutputBundle& bundle
    )
    {
        // Approximate vector growth and object
        // storage in addition to dynamic payloads.

        std::size_t bytes =
            2 * sizeof(OutputBundle)
            + estimated_record_memory(
                bundle.first
            );

        if (bundle.second) {

            bytes += estimated_record_memory(
                *bundle.second
            );
        }

        return bytes;
    }


    static std::size_t estimated_record_text(
        const OutputRecord& record
    )
    {
        // FASTQ header, sequence, separator,
        // encoded qualities and newlines.

        return record.name.size()
            + 2 * record.sequence.size()
            + 8;
    }


    static std::size_t estimated_fastq_bytes(
        const OutputBundle& bundle
    )
    {
        auto bytes =
            estimated_record_text(
                bundle.first
            );

        if (bundle.second) {

            bytes += estimated_record_text(
                *bundle.second
            );
        }

        return bytes;
    }


    static void verify_destination(
        const PartitionDestination& a,
        const PartitionDestination& b
    )
    {
        if (
            a.identity != b.identity
            || a.mode != b.mode
            || a.format != b.format
            || a.layout != b.layout
            || a.files != b.files
        ) {

            throw std::runtime_error(
                "Inconsistent FASTQ destination"
            );
        }
    }


    void update_peak_memory()
    {
        statistics_.peak_estimated_bytes =
            std::max(
                statistics_.peak_estimated_bytes,
                buffered_bytes_ + pending_bytes_
            );
    }


    typename Buffers::iterator largest_buffer()
    {
        return std::max_element(
            buffers_.begin(),
            buffers_.end(),
            [](const auto& a, const auto& b) {

                return a.second.estimated_bytes
                    < b.second.estimated_bytes;
            }
        );
    }


    void make_room(std::size_t additional)
    {
        while (
            buffered_bytes_
                + pending_bytes_
                + additional
            > memory_budget_
        ) {

            if (!pending_.empty()) {

                collect(true);

            } else if (!buffers_.empty()) {

                flush(
                    largest_buffer(),
                    FlushReason::Pressure
                );

            } else {

                // One oversized bundle must still
                // be processed without deadlocking.

                break;
            }
        }
    }


    static EncodedResult encode_buffer(
        Buffer buffer
    )
    {
        const auto start = Clock::now();

        const bool paired =
            buffer.options.layout
                == OutputLayout::PairedEnd;

        FastqFragmentBuffer first(
            buffer.options.fastq
        );

        FastqFragmentBuffer second(
            buffer.options.fastq
        );

        for (const auto& bundle :
            buffer.bundles) {

            first.append(bundle.first);

            if (paired) {

                if (!bundle.second) {

                    throw std::logic_error(
                        "Missing FASTQ mate during encoding"
                    );
                }

                second.append(*bundle.second);
            }
        }

        FastqFragmentEncoder encoder(
            buffer.options.fastq
        );

        EncodedResult result;

        result.destination =
            std::move(buffer.destination);

        result.fragment.first =
            encoder.encode(
                first.data(),
                first.records()
            );

        if (paired) {

            result.fragment.second =
                encoder.encode(
                    second.data(),
                    second.records()
                );
        }

        validate_fastq_fragment_bundle(
            result.fragment,
            buffer.options
        );

        result.seconds =
            Seconds(
                Clock::now() - start
            ).count();

        return result;
    }


    void flush(
        typename Buffers::iterator it,
        FlushReason reason
    )
    {
        if (it == buffers_.end()) {

            throw std::logic_error(
                "Invalid FASTQ flush destination"
            );
        }

        while (
            pending_.size()
            >= maximum_pending_
        ) {

            collect(true);
        }

        // Estimate additional memory for formatting
        // and encoded outputs while the task retains
        // its original finalized molecular bundles.

        const auto reservation =
            it->second.estimated_bytes
            + 4 * it->second.text_bytes;

        // Apply backpressure before admitting the
        // additional encoding workspace.

        while (
            !pending_.empty()
            && (
                buffered_bytes_
                - it->second.estimated_bytes
                + pending_bytes_
                + reservation
                > memory_budget_
            )
        ) {

            collect(true);
        }

        Buffer buffer =
            std::move(it->second);

        buffered_bytes_ -=
            buffer.estimated_bytes;

        buffers_.erase(it);

        if (buffer.bundles.empty()) {

            throw std::logic_error(
                "Cannot encode empty FASTQ buffer"
            );
        }

        auto task =
            [buffer = std::move(buffer)]()
                mutable
        {
            return encode_buffer(
                std::move(buffer)
            );
        };

        auto future =
            pipeline_.submit_downstream(
                std::move(task)
            );

        pending_.push_back(
            Pending{
                std::move(future),
                reservation
            }
        );

        pending_bytes_ += reservation;

        ++statistics_.fragments_submitted;

        switch (reason) {

            case FlushReason::Target:

                ++statistics_.target_flushes;

                break;

            case FlushReason::Pressure:

                ++statistics_.pressure_flushes;

                break;

            case FlushReason::Final:

                ++statistics_.final_flushes;

                break;
        }

        statistics_.peak_pending_fragments =
            std::max(
                statistics_.peak_pending_fragments,
                pending_.size()
            );

        update_peak_memory();
    }


    bool collect(bool wait)
    {
        while (true) {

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

                const auto reservation =
                    it->estimated_bytes;

                const auto start =
                    Clock::now();

                partitions_.write_fastq_fragment(
                    result.destination,
                    result.fragment
                );

                statistics_.physical_write_seconds +=
                    Seconds(
                        Clock::now() - start
                    ).count();

                statistics_.encoding_worker_seconds +=
                    result.seconds;

                statistics_.bundles_written +=
                    result.fragment.bundles();

                statistics_.records_written +=
                    result.fragment.records();

                statistics_.compressed_bytes +=
                    result.fragment.bytes();

                statistics_.uncompressed_bytes +=
                    result.fragment.first
                        .uncompressed_bytes;

                if (result.fragment.second) {

                    statistics_.uncompressed_bytes +=
                        result.fragment.second
                            ->uncompressed_bytes;
                }

                ++statistics_.fragments_written;

                pending_bytes_ -= reservation;

                pending_.erase(it);

                return true;
            }

            if (!wait || pending_.empty()) {

                return false;
            }

            pipeline_.coordinator_progress();
        }
    }


    Pipeline& pipeline_;

    PartitionManager& partitions_;

    std::size_t target_bytes_;

    std::size_t memory_budget_;

    std::size_t maximum_pending_;

    Buffers buffers_;

    std::deque<Pending> pending_;

    std::size_t buffered_bytes_ = 0;

    std::size_t pending_bytes_ = 0;

    bool finished_ = false;

    ParallelFastqEmitterStatistics statistics_;
};

} // namespace unidex
