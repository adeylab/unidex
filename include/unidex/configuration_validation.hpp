#pragma once

#include "unidex/resolved_configuration.hpp"

#include <string>
#include <vector>

namespace unidex {

struct ValidationIssue {

    std::string severity;

    std::string mode;

    std::string path;

    std::string message;
};


struct ValidationReport {

    std::vector<ValidationIssue> issues;

    void error(
        const std::string& mode,
        const std::string& path,
        const std::string& message
    );

    void warning(
        const std::string& mode,
        const std::string& path,
        const std::string& message
    );

    bool passed() const;

    std::size_t error_count() const;

    std::size_t warning_count() const;

    nlohmann::json summary() const;
};


ValidationReport validate_configuration(
    const ResolvedRun& run
);

}  // namespace unidex
