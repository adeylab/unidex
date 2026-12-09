#!/usr/bin/env python3

import re
from pathlib import Path


targets = {

    "src/executable_assay.cpp": [

        ("ExecutableAssay::process", "AssayTotal"),
    ],

    "src/joint_read_parser.cpp": [

        ("JointReadParser::parse", "JointParser"),

        ("generate_candidates", "CandidateGeneration"),
    ],

    "src/adapter_matcher.cpp": [

        ("AdapterMatcher::match_at", "AdapterMatching"),
    ],

    "src/adaptive_barcode_matcher.cpp": [

        ("AdaptiveBarcodeMatcher::match", "BarcodeMatching"),
    ],

    "src/read_trimmer.cpp": [

        ("ReadTrimmer::trim", "TrimmingTotal"),

        ("choose_distal_adapter", "DistalTrimming"),

        ("trim_residual", "ResidualTrimming"),

        ("trim_internal_adapters", "InternalTrimming"),

        ("trim_quality", "QualityTrimming"),

        ("extract_trimmed_record", "RecordExtraction"),
    ],
}


updates = {}


for filename, functions in targets.items():

    path = Path(filename)

    text = path.read_text()

    include = '#include "unidex/profiling.hpp"\n'

    if include not in text:

        text = include + text

    for function, region in functions:

        scope = f"UNIDEX_PROFILE_SCOPE({region});"

        if scope in text:

            print(filename, region, "already present")

            continue

        pattern = (
            r"(?m)^[A-Za-z_][A-Za-z0-9_:<> ,*&]*[ \t]+"
            + re.escape(function)
            + r"\s*\([^{};]*?\)"
            + r"\s*(?:const\s*)?"
            + r"(?:noexcept\s*)?\{"
        )

        matches = list(
            re.finditer(pattern, text, re.DOTALL)
        )

        assert len(matches) == 1, (
            filename,
            function,
            len(matches)
        )

        position = matches[0].end()

        text = (
            text[:position]
            + "\n    "
            + scope
            + "\n"
            + text[position:]
        )

        print(filename, region, "READY")

    updates[path] = text


# Attach profiling data to the existing pilot report.

path = Path("benchmarks/inspect_compiled_assay.cpp")

text = path.read_text()

include = '#include "unidex/profiling.hpp"\n'

if include not in text:

    text = include + text

marker = "        const auto processing_start ="

if "reset_profile_counters();" not in text:

    assert text.count(marker) == 1

    text = text.replace(
        marker,
        "        reset_profile_counters();\n\n"
        + marker
    )

marker = '        report["assigned_fraction_physical"] ='

if 'report["profiling"]' not in text:

    assert text.count(marker) == 1

    text = text.replace(
        marker,
        '        report["profiling"] = profile_summary();\n\n'
        + marker
    )

updates[path] = text


# Apply changes only after all anchors validate.

for path, text in updates.items():

    path.write_text(text)

print("\nPROFILING_INSTRUMENTATION=PASS")
