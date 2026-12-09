#!/usr/bin/env python3

import re
from pathlib import Path

header = Path("include/unidex/adapter_matcher.hpp")
source = Path("src/adapter_matcher.cpp")
optimized = Path("src/adapter_matcher_optimized.cpp")

h = header.read_text()
s = source.read_text()
o = optimized.read_text()

if "bit_patterns_" in h:
    assert "bit_patterns_" in s
    assert "bit_patterns_" in o
    print("Adapter patterns already precomputed")
    raise SystemExit(0)

# Add the required headers.

include = '#include "unidex/bit_edit_distance.hpp"\n'

if include not in h:
    h = h.replace(
        "#pragma once\n",
        "#pragma once\n\n" + include,
        1
    )

if "#include <optional>" not in h:
    h = h.replace(
        "#pragma once\n",
        "#pragma once\n\n#include <optional>\n",
        1
    )

# Locate the AdapterMatcher private section.

pattern = (
    r"(class\s+AdapterMatcher\s*\{"
    r"[\s\S]*?\bprivate:\s*)"
)

matches = list(re.finditer(pattern, h))

assert len(matches) == 1, (
    "AdapterMatcher private section",
    len(matches)
)

position = matches[0].end()

h = (
    h[:position]
    + "\n"
    + "    // Immutable precomputed reference masks.\n"
    + "    std::vector<std::optional<BitEditPattern>>\n"
    + "        bit_patterns_;\n\n"
    + h[position:]
)

# Locate the constructor body.
#
# The existing source uses opening and closing
# function braces on their own lines.

pattern = (
    r"(?ms)^AdapterMatcher::AdapterMatcher\s*\("
    r".*?^\{"
    r".*?^\}"
)

matches = list(re.finditer(pattern, s))

assert len(matches) == 1, (
    "AdapterMatcher constructor",
    len(matches)
)

constructor = matches[0].group()

assert constructor.endswith("}")

initialization = """
    // Precompute immutable masks after validating
    // and materializing the adapter references.

    bit_patterns_.reserve(size());

    for (std::size_t i = 0; i < size(); ++i) {

        const auto& reference = sequence(i);

        if (
            options().metric == BarcodeDistanceMetric::Edit
            && reference.size() <= 64
        ) {

            bit_patterns_.emplace_back(
                std::in_place,
                reference
            );

        } else {

            bit_patterns_.emplace_back(std::nullopt);
        }
    }
"""

replacement = constructor[:-1] + initialization + "}"

s = (
    s[:matches[0].start()]
    + replacement
    + s[matches[0].end():]
)

# Replace construction at every alignment start.

old = "const BitEditPattern pattern(reference);"

new = (
    "const auto& pattern = "
    "bit_patterns_.at(adapter_index).value();"
)

assert o.count(old) == 1

o = o.replace(old, new)

# Apply changes only after all assertions pass.

header.write_text(h)
source.write_text(s)
optimized.write_text(o)

print("ADAPTER_PATTERN_PRECOMPUTATION=PASS")
