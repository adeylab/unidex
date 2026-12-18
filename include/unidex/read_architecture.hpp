#pragma once

#include "unidex/configuration.hpp"
#include "unidex/resolved_configuration.hpp"

namespace unidex {

nlohmann::json describe_architecture(
    const MergedRun& run
);

nlohmann::json describe_architecture(
    const ResolvedRun& run
);

}  // namespace unidex
