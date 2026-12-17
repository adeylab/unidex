#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace unidex {

struct ResourceBudget {

    std::size_t requested_threads = 1;
    std::size_t affinity_threads = 1;

    std::optional<double> cpu_quota_threads;

    std::optional<unsigned long long> available_memory_bytes;
    std::optional<unsigned long long> open_file_limit;

    std::optional<unsigned long long> cgroup_memory_limit_bytes;
    std::optional<unsigned long long> cgroup_memory_available_bytes;

    std::string cgroup_version;
    std::string cgroup_path;


    std::size_t effective_threads() const;
};

enum class PlannerInputFormat {

    Fastq,
    Cram,
    Bam,
    Other
};

struct AllocationWorkload {

    PlannerInputFormat input_format =
        PlannerInputFormat::Other;

    std::size_t input_groups = 1;
    std::size_t streams_per_group = 1;

    std::size_t shared_cram_codec_workers = 0;
    std::size_t maximum_writer_threads = 4;

    bool bgzf_input_available = false;
};

struct ExecutionAllocation {

    std::size_t reader_teams = 1;
    std::size_t bgzf_input_codec_workers = 0;
    std::size_t application_workers = 1;
    std::size_t writer_threads = 1;

    std::size_t reader_threads(
        const AllocationWorkload& workload
    ) const;

    std::size_t bgzf_helper_threads(
        const AllocationWorkload& workload
    ) const;

    std::size_t reserved_threads(
        const AllocationWorkload& workload
    ) const;

    bool operator==(
        const ExecutionAllocation&
    ) const = default;
};

struct AllocationCandidate {

    std::string label;

    ExecutionAllocation allocation;
};

ResourceBudget detect_resource_budget(
    std::size_t requested_threads
);

std::optional<std::string> validate_allocation(
    const ResourceBudget& budget,
    const AllocationWorkload& workload,
    const ExecutionAllocation& allocation
);

std::vector<AllocationCandidate>
generate_allocation_candidates(
    const ResourceBudget& budget,
    const AllocationWorkload& workload
);

} // namespace unidex
