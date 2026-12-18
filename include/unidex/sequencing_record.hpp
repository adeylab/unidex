#pragma once

#include "unidex/inherited_alignment_tags.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace unidex {

struct SequencingRecord {

    std::uint64_t ordinal = 0;

    std::string name;

    // Additional FASTQ header content after the read ID.
    std::string header_comment;

    std::string sequence;

    // Numeric Phred scores.
    // nullopt indicates that qualities are unavailable.

    std::optional<
        std::vector<std::uint8_t>
    > qualities;

    std::optional<std::string> read_group;

    std::uint16_t alignment_flags = 0;
    InheritedAlignmentTagsPtr inherited_tags;
};

}  // namespace unidex
