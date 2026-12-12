#pragma once

#include "unidex/sequencing_batch.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>

namespace unidex {

struct SequencingBatchPoolState;


struct SequencingBatchPoolStatistics {

    std::size_t capacity = 0;

    std::size_t available = 0;

    std::size_t outstanding = 0;

    std::size_t peak_outstanding = 0;

    std::uint64_t acquisitions = 0;

    std::uint64_t returns = 0;

    std::uint64_t acquisition_waits = 0;

    bool closed = false;
};


// Exclusive ownership of a reusable batch.
//
// Destruction automatically returns the batch
// to the pool. Moving a lease transfers ownership.
//
// The shared pool state remains alive even when
// an outstanding lease outlives the pool object.

class SequencingBatchLease {

public:

    SequencingBatchLease() noexcept = default;

    ~SequencingBatchLease();

    SequencingBatchLease(
        const SequencingBatchLease&
    ) = delete;

    SequencingBatchLease& operator=(
        const SequencingBatchLease&
    ) = delete;

    SequencingBatchLease(
        SequencingBatchLease&& other
    ) noexcept;

    SequencingBatchLease& operator=(
        SequencingBatchLease&& other
    ) noexcept;

    explicit operator bool() const noexcept;

    SequencingBatch& operator*() const;

    SequencingBatch* operator->() const;

    void release() noexcept;

private:

    friend class SequencingBatchPool;

    SequencingBatchLease(
        std::shared_ptr<SequencingBatchPoolState> state,
        std::size_t slot
    ) noexcept;

    std::shared_ptr<SequencingBatchPoolState> state_;

    std::size_t slot_ = 0;
};


class SequencingBatchPool {

public:

    SequencingBatchPool(
        std::shared_ptr<const BatchStreamLayout> layout,
        std::size_t batch_capacity,
        std::size_t pool_capacity
    );

    ~SequencingBatchPool();

    SequencingBatchPool(
        const SequencingBatchPool&
    ) = delete;

    SequencingBatchPool& operator=(
        const SequencingBatchPool&
    ) = delete;

    // Return an empty optional when no batch is
    // immediately available or the pool is closed.

    std::optional<SequencingBatchLease>
    try_acquire();

    // Wait until a batch becomes available.
    //
    // Closing the pool wakes blocked callers,
    // which receive an empty optional.

    std::optional<SequencingBatchLease>
    acquire();

    // Prevent additional acquisitions and wake
    // waiting producers.
    //
    // Existing leases remain valid.

    void close() noexcept;

    SequencingBatchPoolStatistics
    statistics() const;

private:

    std::shared_ptr<SequencingBatchPoolState> state_;
};

} // namespace unidex
