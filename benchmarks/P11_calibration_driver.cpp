#include "unidex/configuration.hpp"
#include "unidex/serial_execution.hpp"
#include "unidex/resource_planner.hpp"
#include "unidex/calibration_selector.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <cstdlib>

namespace fs = std::filesystem;

using json = nlohmann::json;
using namespace unidex;
using Clock = std::chrono::steady_clock;

static ExecutionAllocation allocation_from_json(
    const json& j
) {

    return {
        j.at(0).get<std::size_t>(),
        j.at(1).get<std::size_t>(),
        j.at(2).get<std::size_t>(),
        j.at(3).get<std::size_t>()
    };
}

static json allocation_json(
    const ExecutionAllocation& a
) {

    return json::array({
        a.reader_teams,
        a.bgzf_input_codec_workers,
        a.application_workers,
        a.writer_threads
    });
}

static void write_json(
    const fs::path& path,
    const json& value
) {

    std::ofstream out(path);

    if (!out)
        throw std::runtime_error(
            "Cannot write " + path.string()
        );

    out << value.dump(2) << '\n';

    if (!out)
        throw std::runtime_error(
            "Failed writing " + path.string()
        );
}

static json run_once(
    ConfigurationResolver& resolver,
    const fs::path& config,
    std::uint64_t limit,
    const std::optional<ExecutionAllocation>& allocation
) {

    const auto start = Clock::now();

    const auto merged = resolver.merge_run(config);

    auto report = execute_serial(
        merged,
        limit,
        allocation
    );

    const auto elapsed =
        std::chrono::duration<double>(
            Clock::now() - start
        ).count();

    if (!report.at("published").get<bool>())
        throw std::runtime_error(
            "Execution failed publication"
        );

    report["development_wall_seconds"] = elapsed;

    return report;
}

static void selector_tests() {

    ResourceBudget budget;

    budget.requested_threads = 64;
    budget.affinity_threads = 64;

    AllocationWorkload workload;

    workload.input_format =
        PlannerInputFormat::Cram;

    workload.input_groups = 32;
    workload.streams_per_group = 1;
    workload.shared_cram_codec_workers = 8;
    workload.maximum_writer_threads = 4;

    std::vector<CalibrationMeasurement> rows = {

        {
            "fastest",
            {8, 0, 32, 4},
            1000000.0,
            1.0,
            true
        },

        {
            "efficient",
            {8, 0, 24, 4},
            970000.0,
            1.0,
            true
        },

        {
            "too_slow",
            {4, 0, 16, 4},
            900000.0,
            1.0,
            true
        },

        {
            "invalid_budget",
            {8, 0, 64, 4},
            2000000.0,
            1.0,
            true
        },

        {
            "failed",
            {4, 0, 12, 4},
            3000000.0,
            1.0,
            false
        }
    };

    const auto selected =
        select_calibrated_allocation(
            budget, workload, rows
        );

    if (!selected
        || rows[*selected].label != "efficient")
        throw std::runtime_error(
            "Calibration selector regression"
        );

    for (auto& row : rows)
        row.valid = false;

    if (select_calibrated_allocation(
            budget, workload, rows
        ))
        throw std::runtime_error(
            "Selector accepted failed measurements"
        );
}

int main(int argc, char** argv) {

    try {

        selector_tests();

        if (argc == 2
            && std::string(argv[1]) == "--self-test") {

            std::cout << "SELECTOR SELF-TEST PASS\n";

            return 0;
        }

        if (argc != 2)
            throw std::runtime_error(
                "Expected calibration plan JSON"
            );

        const auto plan =
            load_json_file(argv[1]);

        ConfigurationPaths paths;

        paths.installation_root =
            plan.at("installation_root")
                .get<std::string>();

        paths.global_config =
            plan.at("global_config")
                .get<std::string>();

        ConfigurationResolver resolver(paths);

        const auto report_dir = fs::path(
            plan.at("report_directory")
                .get<std::string>()
        );

        fs::create_directories(report_dir);

        const auto budget = detect_resource_budget(
            plan.at("threads")
                .get<std::size_t>()
        );

        AllocationWorkload workload;

        const auto format =
            plan.at("input_format")
                .get<std::string>();

        workload.input_format =
            format == "fastq"
            ? PlannerInputFormat::Fastq
            : PlannerInputFormat::Cram;

        workload.input_groups =
            plan.at("input_groups");

        workload.streams_per_group =
            plan.at("streams_per_group");

        workload.shared_cram_codec_workers =
            plan.at("cram_codec_workers");

        workload.maximum_writer_threads =
            plan.at("maximum_writer_threads");

        workload.bgzf_input_available =
            format == "fastq";

        const auto fixed =
            allocation_from_json(
                plan.at("fixed_allocation")
            );

        if (const auto error =
                validate_allocation(
                    budget, workload, fixed
                ))
            throw std::runtime_error(*error);

        // Gate 1: repeated execution with the
        // identical explicitly typed allocation.

        for (const auto& run :
             plan.at("isolation_runs")) {

            const auto label =
                run.at("label").get<std::string>();

            std::cout
                << "ISOLATION RUN " << label
                << std::endl;

            const auto report = run_once(
                resolver,
                run.at("config").get<std::string>(),
                run.at("records_per_group"),
                fixed
            );

            if (
                report.at("parallel_execution")
                    .at("allocation_policy")
                != "P11_typed_allocation"
            )
                throw std::runtime_error(
                    "Typed allocation was not used"
                );

            write_json(
                report_dir / (label + ".json"),
                report
            );
        }

        // Gate 2: evaluate the actual planner's
        // generated allocations.

        const auto candidates =
            generate_allocation_candidates(
                budget,
                workload
            );

        if (candidates.empty())
            throw std::runtime_error(
                "No valid calibration candidates"
            );

        std::vector<CalibrationMeasurement> measurements;

        json measurement_report = json::array();

        const auto calibration_start = Clock::now();

        std::size_t candidate_index = 0;

        for (const auto& candidate : candidates) {

            if (candidate_index >=
                plan.at("candidate_configs").size())
                break;

            const auto& run =
                plan.at("candidate_configs")
                    .at(candidate_index);

            std::cout
                << "CALIBRATION CANDIDATE "
                << candidate.label
                << std::endl;

            const auto report = run_once(
                resolver,
                run.at("config").get<std::string>(),
                run.at("records_per_group"),
                candidate.allocation
            );

            const auto& parallel =
                report.at("parallel_execution");

            const auto reserved =
                candidate.allocation.reserved_threads(
                    workload
                );

            if (
                parallel.at("allocated_execution_threads")
                    .get<std::size_t>() != reserved
            )
                throw std::runtime_error(
                    "Candidate resource accounting mismatch"
                );

            const double seconds =
                report.at("timing")
                    .at("processing_seconds");

            const double reads =
                report.at("physical_bundles");

            const double rate = reads / seconds;

            measurements.push_back({
                candidate.label,
                candidate.allocation,
                rate,
                seconds,
                true
            });

            measurement_report.push_back({
                {"label", candidate.label},
                {"allocation",
                    allocation_json(
                        candidate.allocation
                    )},
                {"reserved_threads", reserved},
                {"read_sets", reads},
                {"processing_seconds", seconds},
                {"processing_rate", rate},
                {"execution_wall_seconds",
                    report.at("development_wall_seconds")}
            });

            write_json(
                report_dir /
                    (
                        "candidate_" +
                        std::to_string(candidate_index)
                        + ".json"
                    ),
                report
            );

            ++candidate_index;
        }

        const auto selected =
            select_calibrated_allocation(
                budget,
                workload,
                measurements
            );

        if (!selected)
            throw std::runtime_error(
                "No acceptable calibration allocation"
            );

        const auto chosen = measurements[*selected];

        const double calibration_seconds =
            std::chrono::duration<double>(
                Clock::now() - calibration_start
            ).count();

        write_json(
            report_dir / "calibration_selection.json",
            {
                {"measurements", measurement_report},
                {"selected_label", chosen.label},
                {"selected_allocation",
                    allocation_json(chosen.allocation)},
                {"selected_reserved_threads",
                    chosen.allocation.reserved_threads(
                        workload
                    )},
                {"effective_threads",
                    budget.effective_threads()},
                {"calibration_seconds",
                    calibration_seconds}
            }
        );

        // Gate 3: production-equivalent execution
        // in the same process after calibration.

        std::cout
            << "SELECTED " << chosen.label
            << "\nPRODUCTION TRANSITION"
            << std::endl;

        const auto& production =
            plan.at("production");

        const auto report = run_once(
            resolver,
            production.at("config")
                .get<std::string>(),
            production.at("records_per_group"),
            chosen.allocation
        );

        write_json(
            report_dir / "production.json",
            report
        );

        std::cout
            << "CALIBRATION DRIVER PASS"
            << std::endl;

        return 0;

    } catch (const std::exception& error) {

        std::cerr
            << "CALIBRATION DRIVER FAILED: "
            << error.what() << '\n';

        return 1;
    }
}
