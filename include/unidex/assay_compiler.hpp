#pragma once

#include "unidex/executable_assay.hpp"
#include "unidex/resolved_configuration.hpp"

#include <set>
#include <string>

namespace unidex {

struct AssayCompilerOptions {

    // Permitted metadata values from validated
    // input headers or an explicit run manifest.

    std::set<std::string> allowed_read_groups;
};


// Compile the supported executable subset of
// a resolved assay mode.
//
// The caller must perform run-level semantic
// validation before invoking this function.

CompiledAssayDefinition compile_assay(
    const ResolvedMode& mode,
    const AssayCompilerOptions& options = {}
);


// Describe the actual compiled execution objects.

nlohmann::json describe_compiled_assay(
    const CompiledAssayDefinition& definition
);

} // namespace unidex
