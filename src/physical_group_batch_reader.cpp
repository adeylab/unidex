#include "unidex/physical_group_batch_reader.hpp"

#include <algorithm>
#include <atomic>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

bool terminal(GroupReadCompletion completion)
{
    return completion == GroupReadCompletion::Eof
        || completion == GroupReadCompletion::LimitReached
        || completion == GroupReadCompletion::Failed;
}

} // anonymous namespace


struct PhysicalGroupBatchReader::Impl {

    struct Source {

        InputStreamSpec specification;

        std::unique_ptr<FastqReader> fastq;

        std::unique_ptr<AlignmentReader> alignment;

        // State is independent for each stream.
        //
        // 0 = not started
        // 1 = filling
        // 2 = complete
        // 3 = failed

        std::atomic<unsigned int> state{0};

        StreamFillResult result;

        bool next(SequencingRecord& record)
        {
            if (fastq)
                return fastq->next(record);

            return alignment->next(record);
        }
    };

    BundleReaderOptions options;

    std::shared_ptr<const BatchStreamLayout> layout;

    std::vector<std::unique_ptr<Source>> sources;

    std::size_t input_group_index = 0;

    std::uint64_t count = 0;

    std::uint64_t batch_ordinal = 0;

    std::uint64_t max_records = 0;

    GroupReadCompletion completion =
        GroupReadCompletion::NotStarted;

    SequencingBatch* active_batch = nullptr;

    std::size_t requested_records = 0;
    bool defer_fastq_decode = false;
};


PhysicalGroupBatchReader::PhysicalGroupBatchReader(
    std::vector<InputStreamSpec> streams,
    std::size_t input_group_index,
    const BundleReaderOptions& options,
    std::uint64_t max_records,
    bool defer_fastq_decode
)
    : impl_(std::make_unique<Impl>())
{
    impl_->options = options;

    impl_->input_group_index = input_group_index;

    impl_->max_records = max_records;
    impl_->defer_fastq_decode = defer_fastq_decode;
    if (defer_fastq_decode && std::any_of(streams.begin(),streams.end(),[](const auto& s){return s.format!=InputRecordFormat::Fastq;}))
        throw std::invalid_argument("Deferred FASTQ decoding requires all FASTQ streams");

    if (streams.empty()) {

        throw std::invalid_argument(
            "At least one input stream is required"
        );
    }

    std::set<std::string> names;

    std::set<std::filesystem::path> paths;

    std::vector<std::string> ordered_names;

    for (const auto& stream : streams) {

        if (
            stream.name.empty()
            || !names.insert(stream.name).second
        ) {
            throw std::invalid_argument(
                "Empty or repeated logical stream name: "
                + stream.name
            );
        }

        if (
            !std::filesystem::is_regular_file(
                stream.path
            )
        ) {
            throw std::runtime_error(
                "Input file not found: "
                + stream.path.string()
            );
        }

        const auto canonical =
            std::filesystem::canonical(stream.path);

        if (!paths.insert(canonical).second) {

            throw std::invalid_argument(
                "Input file assigned to multiple streams: "
                + canonical.string()
            );
        }

        if (
            stream.format == InputRecordFormat::Alignment
            && streams.size() != 1
        ) {
            throw std::invalid_argument(
                "Multiple-stream alignment input "
                "is not implemented yet"
            );
        }

        ordered_names.push_back(stream.name);
    }

    impl_->layout =
        std::make_shared<const BatchStreamLayout>(
            std::move(ordered_names)
        );

    for (auto& stream : streams) {

        auto source =
            std::make_unique<Impl::Source>();

        source->specification =
            std::move(stream);

        if (
            source->specification.format
            == InputRecordFormat::Fastq
        ) {

            source->fastq =
                std::make_unique<FastqReader>(
                    source->specification.path,
                    options.fastq
                );

        } else {

            source->alignment =
                std::make_unique<AlignmentReader>(
                    source->specification.path,
                    options.alignment
                );
        }

        impl_->sources.push_back(
            std::move(source)
        );
    }
}


PhysicalGroupBatchReader::~PhysicalGroupBatchReader()
    = default;


std::shared_ptr<const BatchStreamLayout>
PhysicalGroupBatchReader::layout() const noexcept
{
    return impl_->layout;
}


std::uint64_t
PhysicalGroupBatchReader::bundles_read() const noexcept
{
    return impl_->count;
}


GroupReadCompletion
PhysicalGroupBatchReader::completion() const noexcept
{
    return impl_->completion;
}


std::size_t PhysicalGroupBatchReader::begin_batch(
    SequencingBatch& batch,
    std::optional<std::uint64_t> first_global_ordinal
)
{
    if (impl_->active_batch) {

        throw std::logic_error(
            "Physical group already has an active batch"
        );
    }

    if (
        impl_->completion
        == GroupReadCompletion::Failed
    ) {
        throw std::logic_error(
            "Cannot resume failed physical group"
        );
    }

    if (terminal(impl_->completion))
        return 0;

    if (
        batch.layout().size()
        != impl_->layout->size()
    ) {
        throw std::invalid_argument(
            "Incompatible sequencing batch layout"
        );
    }

    for (
        StreamId id = 0;
        id < impl_->layout->size();
        ++id
    ) {

        if (
            batch.layout().name(id)
            != impl_->layout->name(id)
        ) {
            throw std::invalid_argument(
                "Incompatible sequencing batch stream order"
            );
        }
    }

    auto requested = batch.capacity();

    if (impl_->max_records) {

        if (impl_->count >= impl_->max_records) {

            impl_->completion =
                GroupReadCompletion::LimitReached;

            return 0;
        }

        const auto remaining =
            impl_->max_records - impl_->count;

        requested = static_cast<std::size_t>(
            std::min<std::uint64_t>(
                requested,
                remaining
            )
        );
    }

    if (
        impl_->count
        == std::numeric_limits<std::uint64_t>::max()
    ) {
        throw std::overflow_error(
            "Input group ordinal overflow"
        );
    }

    SequencingBatchPosition position;

    position.input_group_index =
        impl_->input_group_index;

    position.batch_ordinal =
        impl_->batch_ordinal;

    position.first_group_ordinal =
        impl_->count + 1;

    position.first_global_ordinal =
        first_global_ordinal;

    batch.reset(position);
    if (impl_->defer_fastq_decode) batch.begin_raw_fastq();

    for (auto& source : impl_->sources) {

        source->result = {};

        source->state.store(
            0,
            std::memory_order_relaxed
        );
    }

    impl_->requested_records = requested;

    impl_->active_batch = &batch;

    impl_->completion =
        GroupReadCompletion::Reading;

    return requested;
}


StreamFillResult PhysicalGroupBatchReader::fill_stream(
    StreamId stream,
    SequencingBatch& batch
)
{
    if (impl_->active_batch != &batch) {

        throw std::logic_error(
            "Batch is not active for this input group"
        );
    }

    auto& source =
        *impl_->sources.at(stream);

    unsigned int expected = 0;

    if (
        !source.state.compare_exchange_strong(
            expected,
            1
        )
    ) {
        throw std::logic_error(
            "Physical stream fill already started"
        );
    }

    try {

        StreamFillResult result;
        if (impl_->defer_fastq_decode) {
            result.records=source.fastq->read_raw_records(batch.raw_fastq_stream(stream),impl_->requested_records);
            result.eof=result.records<impl_->requested_records;
        } else while (
            result.records < impl_->requested_records
        ) {

            if (
                !source.next(
                    batch.slot(
                        stream,
                        result.records
                    )
                )
            ) {

                result.eof = true;
                break;
            }

            ++result.records;
        }

        source.result = result;

        source.state.store(
            2,
            std::memory_order_release
        );

        return result;

    } catch (...) {

        source.state.store(
            3,
            std::memory_order_release
        );

        throw;
    }
}


GroupBatchResult PhysicalGroupBatchReader::finish_batch(
    SequencingBatch& batch
)
{
    if (impl_->active_batch != &batch) {

        throw std::logic_error(
            "Cannot finish an inactive batch"
        );
    }

    // The caller must synchronize all fill tasks.

    for (const auto& source : impl_->sources) {

        if (
            source->state.load(
                std::memory_order_acquire
            ) != 2
        ) {
            throw std::logic_error(
                "Cannot finish before all streams complete"
            );
        }
    }

    try {

        const auto records =
            impl_->sources.front()->result.records;

        const auto eof =
            impl_->sources.front()->result.eof;

        for (const auto& source : impl_->sources) {

            if (
                source->result.records != records
                || source->result.eof != eof
            ) {
                throw std::runtime_error(
                    "Input streams have different "
                    "record counts in batch "
                    + std::to_string(
                        impl_->batch_ordinal
                    )
                    + ": "
                    + source->specification.name
                );
            }
        }

        if (impl_->defer_fastq_decode) {
            batch.defer_raw_fastq(records);
        } else {
        // Preserve original BundleReader semantics.
        //
        // FASTQ mate suffix normalization is optional.
        // Alignment read names are not normalized.
        // Empty identities are always invalid.

        for (
            std::size_t i = 0;
            i < records;
            ++i
        ) {

            auto& identity =
                batch.identity_slot(i);

            for (
                StreamId stream = 0;
                stream < impl_->sources.size();
                ++stream
            ) {

                const auto& source =
                    *impl_->sources[stream];

                const auto& record =
                    batch.slot(stream, i);

                auto observed = std::string_view(record.name);
                if (source.fastq && impl_->options.strip_mate_suffix
                    && (observed.ends_with("/1") || observed.ends_with("/2")))
                    observed.remove_suffix(2);

                if (observed.empty()) {

                    throw std::runtime_error(
                        "Empty normalized read identity "
                        "in stream "
                        + source.specification.name
                    );
                }

                if (stream == 0) {

                    identity = observed;

                } else if (
                    impl_->options.validate_read_names
                    && observed != identity
                ) {
                    throw std::runtime_error(
                        "Read synchronization failure "
                        "at bundle "
                        + std::to_string(
                            impl_->count + i + 1
                        )
                        + ": "
                        + impl_->sources.front()
                            ->specification.name
                        + "=" + identity
                        + ", "
                        + source.specification.name
                        + "=" + std::string(observed)
                    );
                }

                if (
                    record.ordinal
                    != impl_->count + i + 1
                ) {
                    throw std::runtime_error(
                        "Unexpected physical record ordinal"
                    );
                }
            }
        }

        batch.seal(records);
        }

        impl_->count += records;

        if (records)
            ++impl_->batch_ordinal;

        impl_->active_batch = nullptr;

        impl_->requested_records = 0;

        if (
            impl_->max_records
            && impl_->count >= impl_->max_records
        ) {

            impl_->completion =
                GroupReadCompletion::LimitReached;

        } else if (eof) {

            impl_->completion =
                GroupReadCompletion::Eof;

        } else {

            impl_->completion =
                GroupReadCompletion::Reading;
        }

        return {
            records,
            impl_->completion
        };

    } catch (...) {

        fail();

        throw;
    }
}


GroupBatchResult PhysicalGroupBatchReader::next(
    SequencingBatch& batch,
    std::optional<std::uint64_t> first_global_ordinal
)
{
    try {

        const auto requested = begin_batch(
            batch,
            first_global_ordinal
        );

        if (!requested) {

            return {
                0,
                impl_->completion
            };
        }

        for (
            StreamId stream = 0;
            stream < impl_->sources.size();
            ++stream
        ) {

            fill_stream(stream, batch);
        }

        const auto result=finish_batch(batch);
        if (batch.raw_fastq_pending()) batch.decode_raw_fastq(impl_->options);
        return result;

    } catch (...) {

        fail();

        throw;
    }
}


void PhysicalGroupBatchReader::fail() noexcept
{
    impl_->completion =
        GroupReadCompletion::Failed;

    impl_->active_batch = nullptr;

    impl_->requested_records = 0;
}


const char* group_read_completion_name(
    GroupReadCompletion completion
) noexcept
{
    switch (completion) {

        case GroupReadCompletion::NotStarted:
            return "not_started";

        case GroupReadCompletion::Reading:
            return "reading";

        case GroupReadCompletion::Eof:
            return "eof";

        case GroupReadCompletion::LimitReached:
            return "limit_reached";

        case GroupReadCompletion::Failed:
            return "failed";
    }

    return "unknown";
}

} // namespace unidex
