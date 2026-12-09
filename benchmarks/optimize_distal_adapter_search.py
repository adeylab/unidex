#!/usr/bin/env python3

from pathlib import Path

path = Path("src/read_trimmer.cpp")
text = path.read_text()

include = (
    '#include "unidex/adapter_search_candidates.hpp"\n'
)

marker = (
    "const auto candidate_starts ="
)

if marker in text:

    print("Distal seed filter already installed")

    raise SystemExit(0)

if include not in text:

    text = include + text

start = text.index(
    "DistalChoice choose_distal_adapter("
)

end = text.index(
    "struct ResidualChoice",
    start
)

section = text[start:end]

anchor = (
    "    std::optional<std::size_t> region_end;\n"
)

assert section.count(anchor) == 1

section = section.replace(

    anchor,

    anchor + """

    // Lossless full-reference candidate filter.
    // Terminal partial candidates remain enabled.

    const auto candidate_starts =
        adapter_search_candidates(
            sequence,
            matcher
        );
"""
)

anchor = (
    "        const auto matches =\n"
    "            matcher.match_at(sequence, position);\n"
)

assert section.count(anchor) == 1

section = section.replace(

    anchor,

    """        if (!candidate_starts[position]) {
            continue;
        }

""" + anchor
)

text = (

    text[:start]

    + section

    + text[end:]
)

path.write_text(text)

print("DISTAL_SEED_FILTER_INTEGRATION=PASS")
