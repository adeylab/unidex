#pragma once

#include "unidex/inherited_alignment_tags.hpp"

#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace unidex {

enum class OutputMate {

    Single,

    First,

    Second
};


struct OutputRecord {

    std::string name;

    std::string sequence;

    std::optional<
        std::vector<std::uint8_t>
    > qualities;

    OutputMate mate = OutputMate::Single;

    std::optional<std::string> read_group;

    // Configurable SAM string-valued auxiliary tags.
    // RG is handled separately.

    std::map<
        std::string,
        std::string
    > string_tags;

    InheritedAlignmentTagsPtr inherited_tags;
};


// Validate properties shared by the output formats.

void validate_output_record(
    const OutputRecord& record
);

}  // namespace unidex
