#pragma once

#include "unidex/output_assembler.hpp"

#include <map>
#include <set>
#include <string>

namespace unidex {

struct OutputCompilerOptions {

    // Applicable metadata values, organized by
    // resolved barcode role.
    std::map<
        std::string,
        std::set<std::string>
    > metadata_values;

    std::set<std::string> input_read_groups;

    int writer_threads = 1;

    // Protect against accidental construction of
    // extremely large alignment headers.
    std::size_t maximum_read_groups = 100000;
};

UnifiedOutputOptions compile_output_options(
    const ResolvedMode& mode,
    const OutputCompilerOptions& options = {}
);

} // namespace unidex
