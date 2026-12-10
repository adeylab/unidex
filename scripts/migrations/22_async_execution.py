from pathlib import Path

path = Path("src/serial_execution.cpp")
text = path.read_text()

marker = "// Persistent asynchronous molecular pipeline."

if marker in text:
    print("ASYNC_EXECUTION=ALREADY_APPLIED")
    raise SystemExit(0)


def replace(old, new):

    global text

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    text = text.replace(old, new, 1)


replace(
    '#include "unidex/parallel_batch.hpp"',

    '''#include "unidex/ordered_pipeline.hpp"
#include <atomic>
#include <optional>'''
)

replace(
    '''    std::size_t peak_assay_threads = 1;''',

    '''    std::size_t peak_assay_threads = 1;

    std::size_t peak_pending_batches = 0;

    std::atomic<double> assay_worker_seconds{0.0};'''
)

start = text.index(
    '    auto refill_batch = [&]()'
)

end = text.index(
    '    while (!limit || physical < limit) {',
    start
)

text = text[:start] + r'''
    // Persistent asynchronous molecular pipeline.

    using Batch = std::vector<EvaluatedBundle>;

    const auto assay_workers =
        total_threads > 2
        ? total_threads - 2
        : std::size_t{0};

    const auto worker_divisor =
        std::max<std::size_t>(1, assay_workers);

    // Subdivide the configured batch to permit
    // concurrent processing by persistent workers.

    const auto chunk_size =
        std::max<std::size_t>(
            1,
            std::min<std::size_t>(
                1024,
                1 + (batch_size - 1) / worker_divisor
            )
        );

    const auto queue_setting =
        processing.value(
            "queue_batches",
            Json(nullptr)
        );

    const auto queue_capacity =
        queue_setting.is_null()
        ? 2 * worker_divisor + 2
        : queue_setting.get<std::size_t>();

    if (!queue_capacity) {

        throw std::invalid_argument(
            "Pipeline queue capacity must be positive"
        );
    }

    // Owned exclusively by the asynchronous producer.

    std::uint64_t submitted_bundles = 0;

    auto produce_batch =
        [&]() -> std::optional<Batch>
    {
        if (
            reader_eof
            || (limit && submitted_bundles >= limit)
        ) {

            return std::nullopt;
        }

        const auto read_start = Clock::now();

        Batch produced;

        produced.reserve(chunk_size);

        for (
            std::size_t i = 0;
            i < chunk_size;
            ++i
        ) {

            if (
                limit
                && submitted_bundles >= limit
            ) {

                break;
            }

            EvaluatedBundle item;

            if (!reader.next(item.input)) {

                reader_eof = true;

                break;
            }

            produced.push_back(
                std::move(item)
            );

            ++submitted_bundles;
        }

        reading_seconds += elapsed(read_start);

        if (produced.empty()) {

            return std::nullopt;
        }

        return produced;
    };

    auto process_batch = [&](Batch& produced)
    {
        const auto assay_start = Clock::now();

        for (auto& item : produced) {

            if (!eligible_for_assay(item.input)) {

                continue;
            }

            item.results.reserve(contexts.size());

            for (const auto& context : contexts) {

                item.results.push_back(
                    context->assay.process(
                        item.input.bundle
                    )
                );
            }
        }

        assay_worker_seconds.fetch_add(
            elapsed(assay_start),
            std::memory_order_relaxed
        );
    };

    std::unique_ptr<OrderedPipeline<Batch>> pipeline;

    if (total_threads > 1) {

        peak_assay_threads = worker_divisor;

        pipeline =
            std::make_unique<OrderedPipeline<Batch>>(
                assay_workers,
                queue_capacity,
                produce_batch,
                process_batch
            );
    }

    auto refill_batch = [&]()
    {
        batch.clear();

        batch_cursor = 0;

        if (pipeline) {

            if (!pipeline->next(batch)) {

                return false;
            }

        } else {

            // Original serial behavior.

            const auto read_start = Clock::now();

            EvaluatedBundle item;

            const bool available =
                reader.next(item.input);

            reading_seconds += elapsed(read_start);

            if (!available) {

                reader_eof = true;

                return false;
            }

            batch.push_back(std::move(item));
        }

        ++batches_processed;

        peak_batch_bundles = std::max(
            peak_batch_bundles,
            batch.size()
        );

        return true;
    };

''' + text[end:]


# Ensure the producer is joined before any access to
# its final reader state or timing counters.

replace(
    '''                reached_eof = reader_eof;

                break;''',

    '''                if (pipeline) {

                    pipeline->join();

                    pipeline->check_error();
                }

                reached_eof = reader_eof;

                break;'''
)

replace(
    '''    retire_completed_groups(
        reader.completed_groups()
    );''',

    '''    if (pipeline) {

        pipeline->join();

        pipeline->check_error();

        peak_pending_batches =
            pipeline->peak_pending_batches();

        assay_seconds =
            assay_worker_seconds.load(
                std::memory_order_relaxed
            );
    }

    retire_completed_groups(
        reader.completed_groups()
    );'''
)


# Update execution reporting.

replace(
    '"parallel_batched"',
    '"parallel_async"'
)

replace(
    '"ordered_batches"',
    '"ordered_pipeline"'
)

replace(
    '''            {"peak_assay_threads",
                peak_assay_threads},''',

    '''            {"peak_assay_threads",
                peak_assay_threads},

            {"pipeline_chunk_size",
                total_threads > 1
                ? chunk_size : std::size_t{1}},

            {"queue_capacity_batches",
                total_threads > 1
                ? queue_capacity : std::size_t{0}},

            {"peak_pending_batches",
                peak_pending_batches},

            {"persistent_assay_workers",
                total_threads > 1
                ? assay_workers : std::size_t{0}},'''
)

replace(
    '''            {"assay_seconds", assay_seconds},''',

    '''            {"assay_seconds", assay_seconds},

            {"stage_timing_semantics",
                total_threads > 1
                ? "overlapping_stages; assay_seconds_is_sum_of_worker_elapsed_time"
                : "sequential_stages"},'''
)

path.write_text(text)

print("ASYNC_EXECUTION=PASS")
