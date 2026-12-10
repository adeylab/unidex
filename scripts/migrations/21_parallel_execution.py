from pathlib import Path

path = Path("src/serial_execution.cpp")
text = path.read_text()

marker = "// Ordered parallel molecular batches."

if marker in text:

    print("PARALLEL_EXECUTION=ALREADY_APPLIED")
    raise SystemExit(0)


def replace(old, new):

    global text

    count = text.count(old)

    if count != 1:

        raise RuntimeError(
            f"Expected one anchor, found {count}:\n{old}"
        )

    text = text.replace(old, new, 1)


# ============================================================
# 1. Register the reusable batch executor.
# ============================================================

replace(
    '#include "unidex/serial_execution.hpp"',

    '''#include "unidex/serial_execution.hpp"
#include "unidex/parallel_batch.hpp"

#include <algorithm>
#include <memory>
#include <utility>
#include <vector>'''
)


# ============================================================
# 2. Enable the total thread budget.
# ============================================================

replace(
    '''    if (processing.at("threads") != 1) {

        throw std::runtime_error(
            "Initial serial execution requires "
            "--threads 1"
        );
    }''',

    '''    const auto threads =
        processing.at("threads")
            .get<std::size_t>();

    if (!threads) {

        throw std::runtime_error(
            "Execution requires a positive thread budget"
        );
    }

    // Explicit independent stage allocation is deferred.
    // Do not silently ignore such settings.

    if (threads > 1) {

        for (const auto* field : {

            "input_threads",
            "processing_threads",
            "output_threads"

        }) {

            if (
                processing.contains(field)
                && !processing.at(field).is_null()
            ) {

                throw std::runtime_error(
                    std::string(
                        "Explicit stage thread allocation "
                        "is not supported by the initial "
                        "parallel engine: "
                    ) + field
                );
            }
        }
    }'''
)


# ============================================================
# 3. Read the general processing settings.
# ============================================================

replace(
    '''    const auto limit =
        processing.value(''',

    '''    const auto total_threads =
        processing.at("threads")
            .get<std::size_t>();

    const auto batch_size =
        processing.value(
            "batch_size",
            std::size_t{10000}
        );

    if (!batch_size) {

        throw std::invalid_argument(
            "Processing batch_size must be positive"
        );
    }

    const auto limit =
        processing.value('''
)


# ============================================================
# 4. Introduce bounded batch reading and assay evaluation.
#
# Physical record validation and output publication remain
# in the existing ordered consumer.
# ============================================================

replace(
    '''    ManifestBundle input;

    bool reached_eof = false;

    while (!limit || physical < limit) {

        const auto read_start = Clock::now();

        const bool available =
            reader.next(input);

        reading_seconds +=
            elapsed(read_start);

        if (!available) {

            reached_eof = true;

            break;
        }''',

    '''    ManifestBundle input;

    bool reached_eof = false;

    // Ordered parallel molecular batches.

    struct EvaluatedBundle {

        ManifestBundle input;

        std::vector<AssayResult> results;
    };

    std::vector<EvaluatedBundle> batch;

    std::size_t batch_cursor = 0;

    std::uint64_t batches_processed = 0;

    std::size_t peak_batch_bundles = 0;

    std::size_t peak_assay_threads = 1;

    bool reader_eof = false;

    auto eligible_for_assay =
        [&](const ManifestBundle& item)
    {
        if (ultima) {

            const auto& record =
                item.bundle.streams.at("R1");

            const auto flags =
                record.alignment_flags;

            if (
                (flags & (0x100 | 0x800))
                || !(flags & 0x4)
                || (flags & 0x1)
                || (flags & 0x10)
            ) {

                return false;
            }

            if (
                !record.read_group
                || *record.read_group
                    != expected_rg(
                        manifest.groups.at(
                            item.input_group_index
                        )
                    )
            ) {

                return false;
            }
        }

        for (
            const auto& [name, record] :
            item.bundle.streams
        ) {

            (void)name;

            if (
                record.sequence.empty()
                || !record.qualities
                || record.sequence.size()
                    != record.qualities->size()
            ) {

                return false;
            }
        }

        return true;
    };

    auto refill_batch = [&]()
    {
        batch.clear();

        batch_cursor = 0;

        if (reader_eof) {
            return false;
        }

        auto target =
            total_threads == 1
            ? std::size_t{1}
            : batch_size;

        if (limit) {

            target = static_cast<std::size_t>(
                std::min<std::uint64_t>(
                    target,
                    limit - physical
                )
            );
        }

        const auto read_start = Clock::now();

        for (
            std::size_t i = 0;
            i < target;
            ++i
        ) {

            EvaluatedBundle item;

            if (!reader.next(item.input)) {

                reader_eof = true;

                break;
            }

            batch.push_back(
                std::move(item)
            );
        }

        reading_seconds += elapsed(read_start);

        if (batch.empty()) {

            return false;
        }

        ++batches_processed;

        peak_batch_bundles =
            std::max(
                peak_batch_bundles,
                batch.size()
            );

        // Keep the one-thread path equivalent to the
        // existing serial execution behavior.

        if (total_threads == 1) {

            return true;
        }

        const auto assay_start = Clock::now();

        const auto workers =
            std::min(
                total_threads,
                batch.size()
            );

        peak_assay_threads =
            std::max(
                peak_assay_threads,
                workers
            );

        parallel_for_ordered_batch(

            batch.size(),

            workers,

            [&](std::size_t i) {

                auto& item = batch.at(i);

                // The ordered consumer will classify
                // excluded and invalid physical inputs.

                if (!eligible_for_assay(item.input)) {

                    return;
                }

                item.results.reserve(
                    contexts.size()
                );

                for (const auto& context : contexts) {

                    item.results.push_back(
                        context->assay.process(
                            item.input.bundle
                        )
                    );
                }
            }
        );

        assay_seconds += elapsed(assay_start);

        return true;
    };

    while (!limit || physical < limit) {

        if (batch_cursor == batch.size()) {

            if (!refill_batch()) {

                reached_eof = reader_eof;

                break;
            }
        }

        auto& evaluated =
            batch.at(batch_cursor++);

        input = std::move(evaluated.input);'''
)


# ============================================================
# 5. Consume the ordered assay results.
#
# The serial fallback evaluates the original input normally.
# ============================================================

replace(
    '''        const auto assay_start = Clock::now();

        std::vector<AssayResult> results;

        std::vector<std::size_t> matching;

        results.reserve(contexts.size());''',

    '''        const auto assay_start = Clock::now();

        auto results =
            std::move(evaluated.results);

        std::vector<std::size_t> matching;

        if (total_threads == 1) {

            results.reserve(contexts.size());

            for (const auto& context : contexts) {

                results.push_back(
                    context->assay.process(
                        input.bundle
                    )
                );
            }

            assay_seconds += elapsed(assay_start);
        }

        if (results.size() != contexts.size()) {

            throw std::runtime_error(
                "Missing parallel assay results for "
                + input.input_group_id
            );
        }'''
)

replace(
    '''            results.push_back(
                context.assay.process(input.bundle)
            );

            const auto& result = results.back();''',

    '''            const auto& result = results.at(i);'''
)

replace(
    '''        assay_seconds += elapsed(assay_start);

        for (const auto i : matching) {''',

    '''        for (const auto i : matching) {'''
)


# ============================================================
# 6. Report the actual execution engine and batch settings.
# ============================================================

replace(
    '''        {"execution_engine", "serial"},''',

    '''        {"execution_engine",
            total_threads == 1
            ? "serial"
            : "parallel_batched"},'''
)

replace(
    '''        {"threads", 1},''',

    '''        {"threads", total_threads},

        {"parallel_execution", {

            {"strategy",
                total_threads == 1
                ? "serial"
                : "ordered_batches"},

            {"configured_batch_size",
                batch_size},

            {"batches_processed",
                batches_processed},

            {"peak_batch_bundles",
                peak_batch_bundles},

            {"peak_assay_threads",
                peak_assay_threads},

            {"preserve_read_order", true}
        }},'''
)

path.write_text(text)

print("PARALLEL_EXECUTION=PASS")
