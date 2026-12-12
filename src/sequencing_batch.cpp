#include "unidex/sequencing_batch.hpp"

#include <limits>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

std::uint64_t checked_ordinal(
    std::uint64_t first,
    std::size_t offset
)
{
    if (
        offset >
        std::numeric_limits<std::uint64_t>::max()
            - first
    ) {
        throw std::overflow_error(
            "Sequencing batch ordinal overflow"
        );
    }

    return first + offset;
}

} // namespace


BatchStreamLayout::BatchStreamLayout(
    std::vector<std::string> names
)
    : names_(std::move(names))
{
    if (names_.empty()) {
        throw std::invalid_argument(
            "Batch requires at least one stream"
        );
    }

    for (std::size_t i = 0; i < names_.size(); ++i) {

        if (names_[i].empty()) {
            throw std::invalid_argument(
                "Empty batch stream name"
            );
        }

        for (std::size_t j = 0; j < i; ++j) {

            if (names_[i] == names_[j]) {
                throw std::invalid_argument(
                    "Duplicate batch stream: "
                    + names_[i]
                );
            }
        }
    }
}


std::size_t BatchStreamLayout::size() const noexcept
{
    return names_.size();
}


const std::string& BatchStreamLayout::name(
    StreamId id
) const
{
    return names_.at(id);
}


std::optional<StreamId> BatchStreamLayout::find(
    std::string_view name
) const noexcept
{
    // Intended for compilation/setup or compatibility.
    // Processing workers should use numeric stream IDs.

    for (StreamId i = 0; i < names_.size(); ++i) {

        if (names_[i] == name)
            return i;
    }

    return std::nullopt;
}


StreamId BatchStreamLayout::require(
    std::string_view name
) const
{
    auto found = find(name);

    if (!found) {
        throw std::out_of_range(
            "Unknown batch stream: "
            + std::string(name)
        );
    }

    return *found;
}


SequencingBatch::SequencingBatch(
    std::shared_ptr<const BatchStreamLayout> layout,
    std::size_t capacity
)
    : layout_(std::move(layout)),
      capacity_(capacity)
{
    if (!layout_ || !capacity_) {
        throw std::invalid_argument(
            "Invalid sequencing batch layout or capacity"
        );
    }

    streams_.resize(layout_->size());

    for (auto& stream : streams_)
        stream.resize(capacity_);

    identities_.resize(capacity_);
}


std::size_t SequencingBatch::size() const noexcept
{
    return size_;
}


std::size_t SequencingBatch::capacity() const noexcept
{
    return capacity_;
}


const BatchStreamLayout&
SequencingBatch::layout() const noexcept
{
    return *layout_;
}


const SequencingBatchPosition&
SequencingBatch::position() const noexcept
{
    return position_;
}


void SequencingBatch::reset(
    const SequencingBatchPosition& position
)
{
    if (!position.first_group_ordinal) {
        throw std::invalid_argument(
            "Group ordinals must be one-based"
        );
    }

    if (
        position.first_global_ordinal
        && !*position.first_global_ordinal
    ) {
        throw std::invalid_argument(
            "Global ordinals must be one-based"
        );
    }

    position_ = position;
    size_ = 0;
    sealed_ = false;
}


SequencingRecord& SequencingBatch::slot(
    StreamId stream,
    std::size_t index
)
{
    if (sealed_) {
        throw std::logic_error(
            "Cannot modify a sealed batch"
        );
    }

    return streams_.at(stream).at(index);
}


std::string& SequencingBatch::identity_slot(
    std::size_t index
)
{
    if (sealed_) {
        throw std::logic_error(
            "Cannot modify a sealed batch"
        );
    }

    return identities_.at(index);
}


void SequencingBatch::seal(std::size_t count)
{
    if (sealed_) {
        throw std::logic_error(
            "Batch already sealed"
        );
    }

    if (count > capacity_) {
        throw std::out_of_range(
            "Batch size exceeds capacity"
        );
    }

    if (count) {

        checked_ordinal(
            position_.first_group_ordinal,
            count - 1
        );

        if (position_.first_global_ordinal) {
            checked_ordinal(
                *position_.first_global_ordinal,
                count - 1
            );
        }
    }

    size_ = count;
    sealed_ = true;
}


bool SequencingBatch::sealed() const noexcept
{
    return sealed_;
}


void SequencingBatch::require_active_index(
    std::size_t index
) const
{
    if (!sealed_) {
        throw std::logic_error(
            "Cannot read an unsealed batch"
        );
    }

    if (index >= size_) {
        throw std::out_of_range(
            "Inactive sequencing batch record"
        );
    }
}


const SequencingRecord& SequencingBatch::record(
    StreamId stream,
    std::size_t index
) const
{
    require_active_index(index);

    return streams_.at(stream)[index];
}


const std::string& SequencingBatch::identity(
    std::size_t index
) const
{
    require_active_index(index);

    return identities_[index];
}


std::uint64_t SequencingBatch::group_ordinal(
    std::size_t index
) const
{
    require_active_index(index);

    return checked_ordinal(
        position_.first_group_ordinal,
        index
    );
}


std::optional<std::uint64_t>
SequencingBatch::global_ordinal(
    std::size_t index
) const
{
    require_active_index(index);

    if (!position_.first_global_ordinal)
        return std::nullopt;

    return checked_ordinal(
        *position_.first_global_ordinal,
        index
    );
}


SequencingBundleView SequencingBatch::view(
    std::size_t index
) const
{
    require_active_index(index);

    return SequencingBundleView(*this, index);
}


SequencingBundleView::SequencingBundleView(
    const SequencingBatch& batch,
    std::size_t index
)
    : batch_(&batch),
      index_(index)
{
    // Validate the view at construction.

    (void)batch_->identity(index_);
}


const BatchStreamLayout&
SequencingBundleView::layout() const noexcept
{
    return batch_->layout();
}


std::size_t
SequencingBundleView::input_group_index() const noexcept
{
    return batch_->position().input_group_index;
}


std::uint64_t
SequencingBundleView::group_ordinal() const
{
    return batch_->group_ordinal(index_);
}


std::optional<std::uint64_t>
SequencingBundleView::global_ordinal() const
{
    return batch_->global_ordinal(index_);
}


const std::string&
SequencingBundleView::identity() const
{
    return batch_->identity(index_);
}


const SequencingRecord&
SequencingBundleView::record(
    StreamId stream
) const
{
    return batch_->record(stream, index_);
}


const SequencingRecord*
SequencingBundleView::find(
    std::string_view stream
) const
{
    auto id = layout().find(stream);

    if (!id)
        return nullptr;

    return &record(*id);
}


SequencingBundle
SequencingBundleView::materialize() const
{
    SequencingBundle result;

    result.ordinal = global_ordinal().value_or(
        group_ordinal()
    );

    result.identity = identity();

    for (StreamId id = 0; id < layout().size(); ++id) {

        result.streams.emplace(
            layout().name(id),
            record(id)
        );
    }

    return result;
}

} // namespace unidex
