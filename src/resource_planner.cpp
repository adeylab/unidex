#include "unidex/resource_planner.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <filesystem>
#include <sstream>
#include <string>
#include <charconv>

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


#ifdef __linux__

namespace fs = std::filesystem;

std::optional<unsigned long long> parse_unsigned(
    const std::string& text
) {

    if (text.empty())
        return std::nullopt;

    unsigned long long result = 0;

    const auto parsed = std::from_chars(
        text.data(),
        text.data() + text.size(),
        result
    );

    if (parsed.ec != std::errc{}
        || parsed.ptr != text.data() + text.size())
        return std::nullopt;

    return result;
}

std::optional<unsigned long long> read_unsigned_file(
    const fs::path& path
) {

    std::ifstream input(path);

    std::string token;

    if (!(input >> token))
        return std::nullopt;

    return parse_unsigned(token);
}

std::optional<double> read_cpu_quota(
    const fs::path& path
) {

    std::ifstream input(path);

    std::string quota_text;
    std::string period_text;

    if (!(input >> quota_text >> period_text))
        return std::nullopt;

    const auto quota = parse_unsigned(quota_text);
    const auto period = parse_unsigned(period_text);

    if (!quota || !period || !*quota || !*period)
        return std::nullopt;

    return static_cast<double>(*quota)
        / static_cast<double>(*period);
}

template<typename T>
void retain_minimum(
    std::optional<T>& destination,
    T value
) {

    if (!destination || value < *destination)
        destination = value;
}

std::string decode_mount_field(
    const std::string& text
) {

    std::string result;

    for (std::size_t i = 0; i < text.size(); ++i) {

        if (text[i] == '\\'
            && i + 3 < text.size()
            && text[i + 1] >= '0'
            && text[i + 1] <= '7'
            && text[i + 2] >= '0'
            && text[i + 2] <= '7'
            && text[i + 3] >= '0'
            && text[i + 3] <= '7') {

            const auto value =
                (text[i + 1] - '0') * 64
                + (text[i + 2] - '0') * 8
                + (text[i + 3] - '0');

            result += static_cast<char>(value);

            i += 3;

        } else {

            result += text[i];
        }
    }

    return result;
}

std::optional<fs::path> relative_cgroup_path(
    const fs::path& child,
    const fs::path& root
) {

    const auto relative =
        child.lexically_normal().lexically_relative(
            root.lexically_normal()
        );

    if (relative.empty() || relative.is_absolute())
        return std::nullopt;

    for (const auto& part : relative) {

        if (part == "..")
            return std::nullopt;
    }

    return relative;
}

std::optional<std::string> unified_cgroup_membership() {

    std::ifstream input("/proc/self/cgroup");

    std::string line;

    while (std::getline(input, line)) {

        if (line.rfind("0::", 0) == 0)
            return line.substr(3);
    }

    return std::nullopt;
}

void detect_cgroup_v2(ResourceBudget& result) {

    const auto membership =
        unified_cgroup_membership();

    if (!membership)
        return;

    result.cgroup_version = "v2";
    result.cgroup_path = *membership;

    std::ifstream mounts("/proc/self/mountinfo");

    std::string line;

    while (std::getline(mounts, line)) {

        const auto separator = line.find(" - ");

        if (separator == std::string::npos)
            continue;

        std::istringstream after(
            line.substr(separator + 3)
        );

        std::string filesystem_type;

        after >> filesystem_type;

        if (filesystem_type != "cgroup2")
            continue;

        std::istringstream before(
            line.substr(0, separator)
        );

        std::string mount_id;
        std::string parent_id;
        std::string device;
        std::string root_text;
        std::string mount_text;

        if (!(before >> mount_id
                     >> parent_id
                     >> device
                     >> root_text
                     >> mount_text))
            continue;

        const fs::path mount_root =
            decode_mount_field(root_text);

        const fs::path mount_point =
            fs::path(
                decode_mount_field(mount_text)
            ).lexically_normal();

        const auto relative = relative_cgroup_path(
            fs::path(*membership),
            mount_root
        );

        if (!relative)
            continue;

        auto current =
            (mount_point / *relative)
            .lexically_normal();

        std::error_code ec;

        if (!fs::is_directory(current, ec))
            continue;

        while (true) {

            if (const auto quota =
                read_cpu_quota(current / "cpu.max")) {

                retain_minimum(
                    result.cpu_quota_threads,
                    *quota
                );
            }

            if (const auto limit =
                read_unsigned_file(
                    current / "memory.max"
                )) {

                retain_minimum(
                    result.cgroup_memory_limit_bytes,
                    *limit
                );

                if (const auto used =
                    read_unsigned_file(
                        current / "memory.current"
                    )) {

                    const auto available =
                        *used < *limit
                        ? *limit - *used
                        : 0ULL;

                    retain_minimum(
                        result.cgroup_memory_available_bytes,
                        available
                    );
                }
            }

            if (current == mount_point)
                break;

            const auto parent =
                current.parent_path();

            if (parent == current
                || !relative_cgroup_path(
                    parent,
                    mount_point
                ))
                break;

            current = parent;
        }
    }
}

std::optional<unsigned long long>
linux_available_memory() {

    std::ifstream input("/proc/meminfo");

    std::string line;

    while (std::getline(input, line)) {

        std::istringstream row(line);

        std::string label;
        unsigned long long kib = 0;

        if ((row >> label >> kib)
            && label == "MemAvailable:") {

            if (kib >
                std::numeric_limits<
                    unsigned long long
                >::max() / 1024ULL)
                return std::nullopt;

            return kib * 1024ULL;
        }
    }

    return std::nullopt;
}

#endif // __linux__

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

    if (const auto available = linux_available_memory())
        result.available_memory_bytes = available;

    detect_cgroup_v2(result);

    if (result.cgroup_memory_available_bytes)
        retain_minimum(
            result.available_memory_bytes,
            *result.cgroup_memory_available_bytes
        );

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

        if (readers < workload.input_groups) add(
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
