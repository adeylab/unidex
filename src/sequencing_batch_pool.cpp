#include "unidex/sequencing_batch_pool.hpp"

#include <algorithm>
#include <condition_variable>
#include <mutex>
#include <stdexcept>
#include <utility>
#include <vector>

namespace unidex {

struct SequencingBatchPoolState {

    std::mutex mutex;

    std::condition_variable available_changed;

    std::vector<std::unique_ptr<SequencingBatch>>
        batches;

    // Reserved to full capacity during construction.
    // Returning a lease does not require allocation.

    std::vector<std::size_t> free_slots;

    SequencingBatchPoolStatistics stats;
};


SequencingBatchLease::SequencingBatchLease(
    std::shared_ptr<SequencingBatchPoolState> state,
    std::size_t slot
) noexcept
    : state_(std::move(state)),
      slot_(slot)
{
}


SequencingBatchLease::~SequencingBatchLease()
{
    release();
}


SequencingBatchLease::SequencingBatchLease(
    SequencingBatchLease&& other
) noexcept
    : state_(std::move(other.state_)),
      slot_(other.slot_)
{
}


SequencingBatchLease&
SequencingBatchLease::operator=(
    SequencingBatchLease&& other
) noexcept
{
    if (this != &other) {

        release();

        state_ = std::move(other.state_);
        slot_ = other.slot_;
    }

    return *this;
}


SequencingBatchLease::operator bool() const noexcept
{
    return static_cast<bool>(state_);
}


SequencingBatch&
SequencingBatchLease::operator*() const
{
    if (!state_) {

        throw std::logic_error(
            "Access to empty sequencing batch lease"
        );
    }

    return *state_->batches[slot_];
}


SequencingBatch*
SequencingBatchLease::operator->() const
{
    return &operator*();
}


void SequencingBatchLease::release() noexcept
{
    if (!state_)
        return;

    auto state = std::move(state_);

    {
        std::lock_guard lock(state->mutex);

        state->free_slots.push_back(slot_);

        ++state->stats.returns;

        --state->stats.outstanding;

        state->stats.available =
            state->free_slots.size();
    }

    state->available_changed.notify_one();
}


SequencingBatchPool::SequencingBatchPool(
    std::shared_ptr<const BatchStreamLayout> layout,
    std::size_t batch_capacity,
    std::size_t pool_capacity
)
    : state_(
        std::make_shared<SequencingBatchPoolState>()
      )
{
    if (
        !layout
        || !batch_capacity
        || !pool_capacity
    ) {
        throw std::invalid_argument(
            "Invalid sequencing batch pool capacity"
        );
    }

    state_->batches.reserve(pool_capacity);

    state_->free_slots.reserve(pool_capacity);

    for (
        std::size_t i = 0;
        i < pool_capacity;
        ++i
    ) {

        state_->batches.push_back(
            std::make_unique<SequencingBatch>(
                layout,
                batch_capacity
            )
        );

        state_->free_slots.push_back(i);
    }

    state_->stats.capacity = pool_capacity;
    state_->stats.available = pool_capacity;
}


SequencingBatchPool::~SequencingBatchPool()
{
    close();
}


std::optional<SequencingBatchLease>
SequencingBatchPool::try_acquire()
{
    auto state = state_;

    std::lock_guard lock(state->mutex);

    if (
        state->stats.closed
        || state->free_slots.empty()
    ) {
        return std::nullopt;
    }

    const auto slot =
        state->free_slots.back();

    state->free_slots.pop_back();

    ++state->stats.acquisitions;
    ++state->stats.outstanding;

    state->stats.available =
        state->free_slots.size();

    state->stats.peak_outstanding =
        std::max(
            state->stats.peak_outstanding,
            state->stats.outstanding
        );

    // Every newly acquired batch begins unsealed.
    // Existing physical record allocations remain.

    state->batches[slot]->reset(
        SequencingBatchPosition{}
    );

    return SequencingBatchLease(
        std::move(state),
        slot
    );
}


std::optional<SequencingBatchLease>
SequencingBatchPool::acquire()
{
    auto state = state_;

    std::unique_lock lock(state->mutex);

    if (
        !state->stats.closed
        && state->free_slots.empty()
    ) {
        ++state->stats.acquisition_waits;

        state->available_changed.wait(
            lock,
            [&]() {

                return state->stats.closed
                    || !state->free_slots.empty();
            }
        );
    }

    if (state->stats.closed)
        return std::nullopt;

    const auto slot =
        state->free_slots.back();

    state->free_slots.pop_back();

    ++state->stats.acquisitions;
    ++state->stats.outstanding;

    state->stats.available =
        state->free_slots.size();

    state->stats.peak_outstanding =
        std::max(
            state->stats.peak_outstanding,
            state->stats.outstanding
        );

    state->batches[slot]->reset(
        SequencingBatchPosition{}
    );

    return SequencingBatchLease(
        std::move(state),
        slot
    );
}


void SequencingBatchPool::close() noexcept
{
    {
        std::lock_guard lock(state_->mutex);

        state_->stats.closed = true;
    }

    state_->available_changed.notify_all();
}


SequencingBatchPoolStatistics
SequencingBatchPool::statistics() const
{
    std::lock_guard lock(state_->mutex);

    return state_->stats;
}

} // namespace unidex
