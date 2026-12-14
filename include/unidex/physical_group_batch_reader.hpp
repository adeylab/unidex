#pragma once

#include "unidex/sequencing_batch.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace unidex {

enum class GroupReadCompletion {

    NotStarted,

    Reading,

    Eof,

    LimitReached,

    Failed
};


struct StreamFillResult {

    std::size_t records = 0;

    bool eof = false;
};


struct GroupBatchResult {

    std::size_t records = 0;

    GroupReadCompletion completion =
        GroupReadCompletion::Reading;
};


// Scheduler-independent physical input reader.
//
// One batch-fill operation per physical group may
// be outstanding at any time.
//
// begin_batch and finish_batch are coordinator operations.
//
// Between them, fill_stream may be executed concurrently
// for distinct stream IDs. Each stream must be filled once.
//
// All fill tasks must complete before finish_batch,
// cancellation, reader destruction or batch reuse.
//
// This object creates no application-level worker threads.

class PhysicalGroupBatchReader {

public:

    PhysicalGroupBatchReader(
        std::vector<InputStreamSpec> streams,
        std::size_t input_group_index,
        const BundleReaderOptions& options = {},
        std::uint64_t max_records = 0,
        bool defer_fastq_decode = false
    );

    ~PhysicalGroupBatchReader();

    PhysicalGroupBatchReader(
        const PhysicalGroupBatchReader&
    ) = delete;

    PhysicalGroupBatchReader& operator=(
        const PhysicalGroupBatchReader&
    ) = delete;

    std::shared_ptr<const BatchStreamLayout>
    layout() const noexcept;

    std::uint64_t bundles_read() const noexcept;

    GroupReadCompletion completion() const noexcept;

    // Returns zero if the group is complete.
    //
    // Otherwise returns the maximum number of
    // records to read from each physical stream.

    std::size_t begin_batch(
        SequencingBatch& batch,
        std::optional<std::uint64_t>
            first_global_ordinal = std::nullopt
    );

    StreamFillResult fill_stream(
        StreamId stream,
        SequencingBatch& batch
    );

    GroupBatchResult finish_batch(
        SequencingBatch& batch
    );

    // Synchronous convenience interface using the
    // same implementation as parallel stream filling.

    GroupBatchResult next(
        SequencingBatch& batch,
        std::optional<std::uint64_t>
            first_global_ordinal = std::nullopt
    );

    // Called only after all outstanding fill tasks
    // have completed or propagated their exceptions.

    void fail() noexcept;

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};


const char* group_read_completion_name(
    GroupReadCompletion completion
) noexcept;

} // namespace unidex
