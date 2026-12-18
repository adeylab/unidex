#pragma once

#include "unidex/configuration.hpp"
#include "unidex/progress_reporter.hpp"
#include "unidex/resource_planner.hpp"
#include <optional>

#include <cstdint>
#include <vector>
#include <string>

namespace unidex {

// Development-stage serial execution.
//
// Resolve configuration, discover input, perform
// physical preflight, execute the assay, validate
// outputs and publish the completed run.

nlohmann::json execute_serial(
    const MergedRun& merged,
    std::uint64_t max_records_per_group = 0,
    const std::optional<ExecutionAllocation>&
        execution_allocation = std::nullopt,
    const std::vector<std::string>& calibration_groups = {},
    const nlohmann::json& calibration_report = nullptr,
    ProgressReporter* progress = nullptr
);

} // namespace unidex
