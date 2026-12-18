#include "unidex/resource_planner.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <limits>

using namespace unidex;

namespace {

ResourceBudget make_budget(std::size_t threads) {

    ResourceBudget result;

    result.requested_threads = threads;
    result.affinity_threads = threads;

    return result;
}

} // namespace

TEST_CASE(
    "Resource budget respects configured and affinity limits",
    "[resource_planner]"
) {

    auto budget = make_budget(64);

    REQUIRE(budget.effective_threads() == 64);

    budget.affinity_threads = 32;

    REQUIRE(budget.effective_threads() == 32);

    budget.cpu_quota_threads = 12.5;

    REQUIRE(budget.effective_threads() == 12);

    budget.cpu_quota_threads = 0.5;

    REQUIRE(budget.effective_threads() == 1);
}

TEST_CASE(
    "FASTQ allocation accounts for helper threads",
    "[resource_planner]"
) {

    AllocationWorkload workload;

    workload.input_format = PlannerInputFormat::Fastq;
    workload.input_groups = 1;
    workload.streams_per_group = 4;
    workload.bgzf_input_available = true;
    workload.maximum_writer_threads = 8;

    ExecutionAllocation allocation {
        1, 4, 16, 4
    };

    REQUIRE(
        allocation.reader_threads(workload) == 4
    );

    REQUIRE(
        allocation.bgzf_helper_threads(workload) == 4
    );

    REQUIRE(
        allocation.reserved_threads(workload) == 33
    );

    REQUIRE_FALSE(
        validate_allocation(
            make_budget(64),
            workload,
            allocation
        ).has_value()
    );
}

TEST_CASE(
    "CRAM allocation includes shared codec workers",
    "[resource_planner]"
) {

    AllocationWorkload workload;

    workload.input_format = PlannerInputFormat::Cram;
    workload.input_groups = 96;
    workload.streams_per_group = 1;
    workload.shared_cram_codec_workers = 8;
    workload.maximum_writer_threads = 4;

    ExecutionAllocation allocation {
        8, 0, 32, 4
    };

    REQUIRE(
        allocation.reserved_threads(workload) == 53
    );

    REQUIRE_FALSE(
        validate_allocation(
            make_budget(64),
            workload,
            allocation
        ).has_value()
    );
}

TEST_CASE(
    "Planner rejects invalid allocations",
    "[resource_planner]"
) {

    AllocationWorkload workload;

    workload.input_format = PlannerInputFormat::Cram;
    workload.input_groups = 32;
    workload.shared_cram_codec_workers = 8;
    workload.maximum_writer_threads = 4;

    const auto budget = make_budget(64);

    REQUIRE(
        validate_allocation(
            budget, workload, {33, 0, 16, 4}
        ).has_value()
    );

    REQUIRE(
        validate_allocation(
            budget, workload, {8, 4, 16, 4}
        ).has_value()
    );

    REQUIRE(
        validate_allocation(
            budget, workload, {8, 0, 60, 4}
        ).has_value()
    );

    REQUIRE(
        validate_allocation(
            budget, workload, {8, 0, 16, 5}
        ).has_value()
    );

    REQUIRE(
        validate_allocation(
            budget, workload, {8, 0, 0, 4}
        ).has_value()
    );
}

TEST_CASE(
    "Planner rejects overflowing resource accounting",
    "[resource_planner]"
) {

    AllocationWorkload workload;

    workload.input_groups =
        std::numeric_limits<std::size_t>::max();

    workload.streams_per_group = 4;

    ExecutionAllocation allocation {

        std::numeric_limits<std::size_t>::max(),
        0, 1, 1
    };

    REQUIRE(
        validate_allocation(
            make_budget(64),
            workload,
            allocation
        ).has_value()
    );
}

TEST_CASE(
    "Candidates remain valid across workload scales",
    "[resource_planner]"
) {

    for (const auto threads : {
        8u, 16u, 24u, 32u, 48u, 64u, 128u
    }) {

        for (const auto groups : {
            1u, 4u, 8u, 32u, 96u, 192u
        }) {

            for (const auto format : {

                PlannerInputFormat::Fastq,
                PlannerInputFormat::Cram,
                PlannerInputFormat::Bam

            }) {

                auto budget = make_budget(threads);

                AllocationWorkload workload;

                workload.input_groups = groups;

                workload.input_format = format;

                workload.streams_per_group =
                    format == PlannerInputFormat::Fastq
                    ? 4 : 1;

                workload.bgzf_input_available =
                    format == PlannerInputFormat::Fastq;

                workload.shared_cram_codec_workers =
                    format == PlannerInputFormat::Cram
                    ? std::min(8u, threads / 4)
                    : 0;

                const auto candidates =
                    generate_allocation_candidates(
                        budget, workload
                    );

                REQUIRE_FALSE(candidates.empty());

                for (const auto& candidate :
                    candidates) {

                    REQUIRE_FALSE(
                        validate_allocation(
                            budget,
                            workload,
                            candidate.allocation
                        ).has_value()
                    );
                }

                for (std::size_t i = 0;
                    i < candidates.size(); ++i) {

                    for (std::size_t j = i + 1;
                        j < candidates.size(); ++j) {

                        REQUIRE_FALSE(
                            candidates[i].allocation
                            ==
                            candidates[j].allocation
                        );
                    }
                }
            }
        }
    }
}

TEST_CASE(
    "Candidate generation includes qualified seed regions",
    "[resource_planner]"
) {

    const auto budget = make_budget(64);

    const auto contains = [&](
        AllocationWorkload workload,
        ExecutionAllocation expected
    ) {

        const auto candidates =
            generate_allocation_candidates(
                budget, workload
            );

        return std::any_of(
            candidates.begin(),
            candidates.end(),
            [&](const auto& candidate) {

                return candidate.allocation ==
                    expected;
            }
        );
    };

    AllocationWorkload il1;

    il1.input_format = PlannerInputFormat::Fastq;
    il1.input_groups = 1;
    il1.streams_per_group = 4;
    il1.bgzf_input_available = true;

    REQUIRE(contains(il1, {1, 4, 16, 4}));
    REQUIRE(contains(il1, {1, 8, 16, 4}));

    auto il4 = il1;

    il4.input_groups = 4;

    REQUIRE(contains(il4, {2, 8, 16, 4}));
    REQUIRE(contains(il4, {2, 8, 24, 4}));

    AllocationWorkload ug;

    ug.input_format = PlannerInputFormat::Cram;
    ug.input_groups = 96;
    ug.shared_cram_codec_workers = 8;

    REQUIRE(contains(ug, {8, 0, 24, 4}));
    REQUIRE(contains(ug, {8, 0, 32, 4}));
    REQUIRE(contains(ug, {12, 0, 32, 4}));
}

TEST_CASE(
    "Detected resource budget respects user ceiling",
    "[resource_planner]"
) {

    const auto budget = detect_resource_budget(64);

    REQUIRE(budget.requested_threads == 64);

    REQUIRE(budget.affinity_threads >= 1);

    REQUIRE(budget.effective_threads() <= 64);

    REQUIRE(budget.effective_threads() >= 1);
}

#include "unidex/automatic_calibration.hpp"
#include <filesystem>
#include <fstream>

TEST_CASE("P11 production calibration controls parse exact unsigned tuples", "[resource_planner][calibration]") {
    using unidex::calibration_detail::parse_allocation;
    const auto parsed=parse_allocation("8,0,24,4");
    REQUIRE(parsed.reader_teams==8);
    REQUIRE(parsed.bgzf_input_codec_workers==0);
    REQUIRE(parsed.application_workers==24);
    REQUIRE(parsed.writer_threads==4);
    for (const auto* invalid : {"", "8,0,24", "8,0,24,4,5", "8,0,24,", "-1,0,24,4", "8,a,24,4", "8,0,24,4x", "8, 0,24,4"}) {
        REQUIRE_THROWS(parse_allocation(invalid));
    }
}

TEST_CASE("P11 private calibration scratch cleans after success and exception", "[resource_planner][calibration]") {
    using unidex::calibration_detail::Scratch;
    namespace fs=std::filesystem;
    fs::path path;
    {
        Scratch scratch(fs::temp_directory_path());
        path=scratch.path;
        std::ofstream(path/"sample")<<"temporary";
        REQUIRE(fs::exists(path/"sample"));
        scratch.clean();
        REQUIRE_FALSE(fs::exists(path));
    }
    try {
        Scratch scratch(fs::temp_directory_path());
        path=scratch.path;
        fs::create_directory(path/"nested");
        std::ofstream(path/"nested"/"sample")<<"temporary";
        throw std::runtime_error("test failure");
    } catch (const std::runtime_error&) {
        REQUIRE_FALSE(fs::exists(path));
    }
}
