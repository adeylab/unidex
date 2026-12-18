#pragma once

#include <memory>
#include <string>
#include <vector>

namespace unidex {

// BAM auxiliary fields as native type byte followed by payload bytes.
// RG is represented by SequencingRecord/OutputRecord::read_group instead.
struct InheritedAlignmentTag {
    std::string name;
    std::string typed_payload;
    bool operator==(const InheritedAlignmentTag&) const = default;
};

using InheritedAlignmentTags = std::vector<InheritedAlignmentTag>;
using InheritedAlignmentTagsPtr = std::shared_ptr<const InheritedAlignmentTags>;

} // namespace unidex
