#!/usr/bin/env python3

import json

from pathlib import Path

pending = {}


def read(path):

    return Path(path).read_text()


def stage(path, text):

    pending[Path(path)] = text


def replace(text, old, new, context):

    count = text.count(old)

    if count != 1:

        raise RuntimeError(

            f"{context}: expected one anchor, "
            f"found {count}"
        )

    return text.replace(old, new, 1)


# ============================================================
# Manifest extensions
# ============================================================

path = "include/unidex/input_discovery.hpp"

text = read(path)

text = replace(

    text,

    "    std::vector<DiscoveredFile> files;",

    """    std::vector<DiscoveredFile> files;

    // Run-specific PCR identity and vendor metrics.
    nlohmann::json ultima_metadata = nullptr;""",

    "InputGroup metadata"
)

text = replace(

    text,

    "    nlohmann::json discovery_settings;",

    """    nlohmann::json discovery_settings;

    nlohmann::json ultima_discovery = nullptr;""",

    "InputManifest metadata"
)

stage(path, text)


# ============================================================
# Discovery integration
# ============================================================

path = "src/input_discovery.cpp"

text = read(path)

text = replace(

    text,

    '#include "unidex/run_paths.hpp"',

    '''#include "unidex/run_paths.hpp"
#include "unidex/ultima_discovery.hpp"''',

    "Discovery include"
)

text = replace(

    text,

    """void discover_ultima(
    InputManifest& manifest
)""",

    """void discover_ultima(
    InputManifest& manifest,
    const Json& ultima_settings
)""",

    "Ultima discovery interface"
)

start = text.index(
    "void discover_ultima("
)

end = text.index(
    "std::vector<std::string> required_streams(",
    start
)

section = text[start:end]

section = replace(

    section,

    """    std::set<fs::path> seen;""",

    """    const auto prefix =
        ultima_settings.value(
            "prefix",
            std::string("")
        );

    std::set<fs::path> seen;""",

    "Ultima prefix configuration"
)

anchor = """        if (path.extension() != ".cram") {"""

section = replace(

    section,

    anchor,

    """        if (!prefix.empty()) {

            const bool prefix_matches =
                filename.starts_with(prefix)
                && (
                    filename.size() == prefix.size()
                    || filename[prefix.size()] == '_'
                    || filename[prefix.size()] == '-'
                    || prefix.back() == '_'
                    || prefix.back() == '-'
                );

            if (!prefix_matches) {

                manifest.excluded_files.push_back({

                    path,

                    "ultima_prefix_mismatch"
                });

                continue;
            }
        }

""" + anchor,

    "Physical prefix filter"
)

text = text[:start] + section + text[end:]

text = replace(

    text,

    "        discover_ultima(result);",

    """        discover_ultima(
            result,
            first.at("input").value(
                "ultima",
                Json::object()
            )
        );

        reconcile_ultima_inputs(
            run,
            result
        );""",

    "Ultima reconciliation integration"
)

# Include metadata in JSON output only for Ultima groups.

text = replace(

    text,

    """        {"total_bytes", total_bytes()}
    };
}""",

    """        {"total_bytes", total_bytes()},

        {"ultima", ultima_metadata}
    };
}""",

    "InputGroup JSON metadata"
)

text = replace(

    text,

    """        {"input_groups", input_groups}""",

    """        {"input_groups", input_groups},

        {"ultima_discovery", ultima_discovery}""",

    "InputManifest JSON metadata"
)

stage(path, text)


# ============================================================
# Schema generator
# ============================================================

path = "scripts/generate_schemas.py"

text = read(path)

# Index selection schema is declared later in the file.
# Referencing it here is supported because all definitions
# are generated before writing the schema.

anchor = 'define("input", obj({'

text = replace(

    text,

    anchor,

    '''define("ultima_pcr_selection", obj({
    "indexes": array(
        ref("index_selection"),
        minimum=1,
        unique=True
    )
}, required=("indexes",)))

define("ultima_input", obj({
    "prefix": S,
    "minimum_reads": I,
    "identifier_column": S,
    "pcr_selection": nullable(
        ref("ultima_pcr_selection")
    )
}))

''' + anchor,

    "Ultima discovery schema"
)

text = replace(

    text,

    '    "discovery": ref("discovery"),',

    '''    "discovery": ref("discovery"),
    "ultima": ref("ultima_input"),''',

    "Ultima input schema reference"
)

stage(path, text)


# ============================================================
# Global defaults
# ============================================================

path = "unidex.json"

config = json.loads(read(path))

config["input"]["ultima"] = {

    "_comment": (

        "Ultima PCR input discovery. Automatic "
        "selection excludes positive read counts below "
        "minimum_reads. Explicit PCR selections "
        "override this threshold."
    ),

    "minimum_reads": 1000000,

    "identifier_column": "ultima_id"
}

stage(

    path,

    json.dumps(config, indent=4) + "\n"
)


# ============================================================
# CMake integration
# ============================================================

path = "CMakeLists.txt"

text = read(path)

text = replace(

    text,

    "src/input_discovery.cpp",

    """src/input_discovery.cpp
    src/ultima_discovery.cpp""",

    "CMake source registration"
)

stage(path, text)


# ============================================================
# Apply
# ============================================================

for path, text in pending.items():

    path.write_text(text)

    print("Updated:", path)

print("ULTIMA_DISCOVERY_INTEGRATION=PASS")
