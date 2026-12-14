#pragma once

#include "unidex/sequencing_bundle.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace unidex {

using StreamId = std::size_t;


// Immutable stream layout.
//
// Construct once for a physical input layout and
// share across all associated batches.

class BatchStreamLayout {
public:

    explicit BatchStreamLayout(
        std::vector<std::string> names
    );

    std::size_t size() const noexcept;

    const std::string& name(StreamId id) const;

    std::optional<StreamId> find(
        std::string_view name
    ) const noexcept;

    StreamId require(
        std::string_view name
    ) const;

private:

    std::vector<std::string> names_;
};


struct SequencingBatchPosition {

    std::size_t input_group_index = 0;

    std::uint64_t batch_ordinal = 0;

    std::uint64_t first_group_ordinal = 1;

    // Assigned by ordered run coordination when known.
    std::optional<std::uint64_t>
        first_global_ordinal;
};


class SequencingBundleView;


class SequencingBatch {

public:

    SequencingBatch(
        std::shared_ptr<const BatchStreamLayout> layout,
        std::size_t capacity
    );

    SequencingBatch(const SequencingBatch&) = delete;

    SequencingBatch& operator=(
        const SequencingBatch&
    ) = delete;

    SequencingBatch(SequencingBatch&&) noexcept = default;

    SequencingBatch& operator=(
        SequencingBatch&&
    ) noexcept = default;

    std::size_t size() const noexcept;

    std::size_t capacity() const noexcept;

    const BatchStreamLayout& layout() const noexcept;

    const SequencingBatchPosition&
        position() const noexcept;

    // Reset logical contents without discarding
    // previously allocated record storage.
    //
    // The producer must overwrite every active slot.

    void reset(
        const SequencingBatchPosition& position
    );

    // Mutable access for producers before publication.

    SequencingRecord& slot(
        StreamId stream,
        std::size_t index
    );

    std::string& identity_slot(
        std::size_t index
    );

    // Publish the initialized prefix of each stream.

    void seal(std::size_t count);

    bool sealed() const noexcept;

    // Internal exclusive producer/consumer handoff. A deferred batch is not
    // sealed/readable until the processing worker has decoded every stream.
    void begin_raw_fastq();
    std::string& raw_fastq_stream(StreamId stream);
    void defer_raw_fastq(std::size_t count);
    bool raw_fastq_pending() const noexcept;
    void decode_raw_fastq(const BundleReaderOptions& options);

    const SequencingRecord& record(
        StreamId stream,
        std::size_t index
    ) const;

    const std::string& identity(
        std::size_t index
    ) const;

    std::uint64_t group_ordinal(
        std::size_t index
    ) const;

    std::optional<std::uint64_t> global_ordinal(
        std::size_t index
    ) const;

    SequencingBundleView view(
        std::size_t index
    ) const;

private:

    void require_active_index(
        std::size_t index
    ) const;

    std::shared_ptr<const BatchStreamLayout> layout_;

    std::size_t capacity_ = 0;

    std::size_t size_ = 0;

    bool sealed_ = false;

    SequencingBatchPosition position_;

    std::vector<std::vector<SequencingRecord>>
        streams_;

    std::vector<std::string> identities_;
    std::vector<std::string> raw_fastq_;
    std::optional<std::size_t> raw_count_;
};


// Non-owning read-only view.
//
// Valid only while its owning batch remains alive
// and has not been reset or moved.
//
// Never retain a view after returning a batch to
// the reusable buffer pool.

class SequencingBundleView {

public:

    SequencingBundleView(
        const SequencingBatch& batch,
        std::size_t index
    );

    const BatchStreamLayout&
        layout() const noexcept;

    std::size_t input_group_index() const noexcept;

    std::uint64_t group_ordinal() const;

    std::optional<std::uint64_t>
        global_ordinal() const;

    const std::string& identity() const;

    const SequencingRecord& record(
        StreamId stream
    ) const;

    const SequencingRecord* find(
        std::string_view stream
    ) const;

    // Compatibility bridge for the existing engine.
    //
    // Not intended for the final optimized hot path.

    SequencingBundle materialize() const;

private:

    const SequencingBatch* batch_;

    std::size_t index_;
};

} // namespace unidex
