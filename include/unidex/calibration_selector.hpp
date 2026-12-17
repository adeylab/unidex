#pragma once

#include "unidex/resource_planner.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace unidex {

struct CalibrationMeasurement {

    std::string label;

    ExecutionAllocation allocation;

    double read_sets_per_second = 0.0;

    double elapsed_seconds = 0.0;

    bool valid = false;
};

inline std::optional<std::size_t>
select_calibrated_allocation(
    const ResourceBudget& budget,
    const AllocationWorkload& workload,
    const std::vector<CalibrationMeasurement>& measurements,
    double throughput_fraction = 0.95
) {

    if (!std::isfinite(throughput_fraction)
        || throughput_fraction <= 0.0
        || throughput_fraction > 1.0)
        throw std::invalid_argument(
            "Invalid calibration throughput fraction"
        );

    const auto eligible = [&](const auto& measurement) {

        return measurement.valid
            && std::isfinite(
                measurement.read_sets_per_second
            )
            && measurement.read_sets_per_second > 0.0
            && !validate_allocation(
                budget,
                workload,
                measurement.allocation
            );
    };

    double best = 0.0;

    for (const auto& measurement : measurements) {

        if (eligible(measurement))
            best = std::max(
                best,
                measurement.read_sets_per_second
            );
    }

    if (best <= 0.0)
        return std::nullopt;

    const double threshold =
        best * throughput_fraction;

    std::optional<std::size_t> selected;

    std::size_t selected_threads =
        std::numeric_limits<std::size_t>::max();

    double selected_rate = 0.0;

    for (std::size_t i = 0;
         i < measurements.size(); ++i) {

        const auto& measurement = measurements[i];

        if (!eligible(measurement)
            || measurement.read_sets_per_second
                < threshold)
            continue;

        const auto threads =
            measurement.allocation.reserved_threads(
                workload
            );

        if (!selected
            || threads < selected_threads
            || (
                threads == selected_threads
                && measurement.read_sets_per_second
                    > selected_rate
            )) {

            selected = i;
            selected_threads = threads;

            selected_rate =
                measurement.read_sets_per_second;
        }
    }

    return selected;
}

} // namespace unidex
