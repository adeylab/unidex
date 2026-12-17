#include "unidex/resource_planner.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <thread>

#ifdef __linux__
#include <sched.h>
#include <sys/resource.h>
#include <unistd.h>
#endif

namespace unidex {

namespace {

std::size_t checked_add(
    std::size_t a,
    std::size_t b
) {

    if (b > std::numeric_limits<std::size_t>::max() - a)
        throw std::overflow_error(
            "Execution allocation overflow"
        );

    return a + b;
}

std::size_t checked_multiply(
    std::size_t a,
    std::size_t b
) {

    if (a && b >
        std::numeric_limits<std::size_t>::max() / a)
        throw std::overflow_error(
            "Execution allocation overflow"
        );

    return a * b;
}

} // namespace

std::size_t ResourceBudget::effective_threads() const {

    auto result = std::min(
        requested_threads,
        affinity_threads
    );

    if (cpu_quota_threads) {

        if (!std::isfinite(*cpu_quota_threads)
            || *cpu_quota_threads <= 0)
            throw std::invalid_argument(
                "Invalid CPU quota"
            );

        const auto quota = std::max(
            1.0,
            std::floor(*cpu_quota_threads)
        );

        if (quota < static_cast<double>(result))
            result = static_cast<std::size_t>(quota);
    }

    return result;
}

std::size_t ExecutionAllocation::reader_threads(
    const AllocationWorkload& workload
) const {

    return checked_multiply(
        reader_teams,
        workload.streams_per_group
    );
}

std::size_t ExecutionAllocation::bgzf_helper_threads(
    const AllocationWorkload& workload
) const {

    return bgzf_input_codec_workers
        ? reader_threads(workload)
        : 0;
}

std::size_t ExecutionAllocation::reserved_threads(
    const AllocationWorkload& workload
) const {

    auto total = reader_threads(workload);

    for (const auto count : {
        bgzf_helper_threads(workload),
        bgzf_input_codec_workers,
        workload.shared_cram_codec_workers,
        application_workers,
        writer_threads,
        std::size_t{1}
    }) {

        total = checked_add(total, count);
    }

    return total;
}

ResourceBudget detect_resource_budget(
    std::size_t requested_threads
) {

    if (!requested_threads)
        throw std::invalid_argument(
            "Requested threads must be positive"
        );

    ResourceBudget result;

    result.requested_threads = requested_threads;

    result.affinity_threads = std::max(
        1u,
        std::thread::hardware_concurrency()
    );

#ifdef __linux__

    cpu_set_t cpus;

    CPU_ZERO(&cpus);

    if (sched_getaffinity(
        0, sizeof(cpus), &cpus
    ) == 0) {

        const auto count = CPU_COUNT(&cpus);

        if (count > 0)
            result.affinity_threads =
                static_cast<std::size_t>(count);
    }

    struct rlimit files {};

    if (getrlimit(RLIMIT_NOFILE, &files) == 0
        && files.rlim_cur != RLIM_INFINITY) {

        result.open_file_limit =
            static_cast<unsigned long long>(
                files.rlim_cur
            );
    }

    const auto pages = sysconf(
        _SC_AVPHYS_PAGES
    );

    const auto page_size = sysconf(
        _SC_PAGESIZE
    );

    if (pages > 0 && page_size > 0) {

        result.available_memory_bytes =
            static_cast<unsigned long long>(pages)
            * static_cast<unsigned long long>(
                page_size
            );
    }

#endif

    return result;
}

std::optional<std::string> validate_allocation(
    const ResourceBudget& budget,
    const AllocationWorkload& workload,
    const ExecutionAllocation& allocation
) {

    if (!workload.input_groups
        || !workload.streams_per_group)
        return "Invalid input workload";

    if (!allocation.reader_teams
        || !allocation.application_workers
        || !allocation.writer_threads)
        return "Required execution pool is empty";

    if (allocation.reader_teams >
        workload.input_groups)
        return "Reader teams exceed input groups";

    if (allocation.writer_threads >
        workload.maximum_writer_threads)
        return "Writer threads exceed writer limit";

    if (allocation.bgzf_input_codec_workers
        && (
            workload.input_format !=
                PlannerInputFormat::Fastq
            || !workload.bgzf_input_available
        ))
        return "BGZF input codecs are unavailable";

    try {

        if (allocation.reserved_threads(workload)
            > budget.effective_threads())
            return "Execution allocation exceeds budget";

    } catch (const std::exception& error) {

        return error.what();
    }

    return std::nullopt;
}

std::vector<AllocationCandidate>
generate_allocation_candidates(
    const ResourceBudget& budget,
    const AllocationWorkload& workload
) {

    std::vector<AllocationCandidate> result;

    const auto threads = budget.effective_threads();

    if (threads < 8
        || !workload.input_groups
        || !workload.streams_per_group
        || !workload.maximum_writer_threads
        || workload.shared_cram_codec_workers
            >= threads)
        return result;

    const auto streams =
        workload.streams_per_group;

    const auto scaled = [threads](
        std::size_t at_64
    ) {

        return std::max<std::size_t>(
            1,
            static_cast<std::size_t>(
                std::llround(
                    static_cast<double>(at_64)
                    * static_cast<double>(threads)
                    / 64.0
                )
            )
        );
    };

    const auto add = [&](
        std::string label,
        std::size_t readers,
        std::size_t bgzf,
        std::size_t workers,
        std::size_t writers
    ) {

        ExecutionAllocation candidate {

            std::min(
                readers,
                workload.input_groups
            ),

            bgzf,
            workers,

            std::min(
                writers,
                workload.maximum_writer_threads
            )
        };

        // Preserve reader/codec/writer choices where
        // possible while fitting the application pool
        // within the authoritative budget.

        try {

            candidate.application_workers = 1;

            const auto minimum =
                candidate.reserved_threads(workload);

            if (minimum > threads)
                return;

            candidate.application_workers =
                std::min(
                    workers,
                    threads - minimum + 1
                );

        } catch (const std::exception&) {

            return;
        }

        if (validate_allocation(
            budget, workload, candidate
        ))
            return;

        for (const auto& existing : result) {

            if (existing.allocation == candidate)
                return;
        }

        result.push_back({
            std::move(label),
            candidate
        });
    };

    const auto writers = std::max<std::size_t>(
        1, scaled(4)
    );

    if (workload.input_format ==
        PlannerInputFormat::Fastq) {

        const auto reader_base =
            std::max<std::size_t>(
                1,
                threads / streams / 8
            );

        const auto readers = std::min(
            workload.input_groups,
            reader_base
        );

        const auto bgzf = workload.bgzf_input_available
            ? scaled(
                workload.input_groups == 1 ? 4 : 8
            )
            : 0;

        add(
            "compact",
            readers, bgzf, scaled(16), writers
        );

        add(
            "application_capacity",
            readers, bgzf, scaled(24), writers
        );

        add(
            "input_capacity",
            readers,
            workload.bgzf_input_available
                ? scaled(8) : 0,
            scaled(16),
            writers
        );

        add(
            "reader_fanin",
            readers + 1,
            bgzf,
            scaled(20),
            writers
        );

        add(
            "minimum_application",
            readers,
            bgzf,
            scaled(12),
            writers
        );

    } else {

        const auto readers = std::max<std::size_t>(
            1,
            scaled(8) / streams
        );

        add(
            "compact",
            readers, 0, scaled(24), writers
        );

        add(
            "application_capacity",
            readers, 0, scaled(32), writers
        );

        add(
            "reduced_reader_fanin",
            std::max<std::size_t>(
                1, readers / 2
            ),
            0, scaled(32), writers
        );

        add(
            "increased_reader_fanin",
            readers + std::max<std::size_t>(
                1, readers / 2
            ),
            0, scaled(32), writers
        );
    }

    // Ensure low-resource workloads have a candidate
    // where the preferred scaled allocations do not fit.

    if (result.empty()) {

        add(
            "minimum_viable",
            1, 0, 1, 1
        );
    }

    return result;
}

} // namespace unidex
