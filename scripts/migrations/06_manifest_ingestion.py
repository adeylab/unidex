#!/usr/bin/env python3

import sys

from pathlib import Path

fragment = Path(sys.argv[1]).read_text()

pending = {}


def read(path):

    return Path(path).read_text()


def stage(path, text):

    pending[Path(path)] = text


def replace(text, old, new, context):

    if text.count(old) != 1:

        raise RuntimeError(
            f"{context}: expected one anchor, "
            f"found {text.count(old)}"
        )

    return text.replace(old, new, 1)


# ============================================================
# Public manifest loader declaration
# ============================================================

path = "include/unidex/ultima_discovery.hpp"

text = read(path)

anchor = "} // namespace unidex"

text = replace(

    text,

    anchor,

    """void load_ultima_input_manifest(
    const MergedRun& run,
    InputManifest& manifest,
    const std::filesystem::path& supplied_path
);

""" + anchor,

    "Manifest loader declaration"
)

stage(path, text)


# ============================================================
# Native manifest implementation
# ============================================================

path = "src/ultima_discovery.cpp"

text = read(path)

text = replace(

    text,

    "#include <algorithm>",

    """#include <algorithm>
#include <charconv>
#include <sys/stat.h>""",

    "Manifest loader includes"
)

anchor = "} // namespace unidex"

text = replace(

    text,

    anchor,

    fragment + "\n" + anchor,

    "Manifest loader implementation"
)

stage(path, text)


# ============================================================
# Discovery entry point
# ============================================================

path = "src/input_discovery.cpp"

text = read(path)

anchor = """    if (!fs::is_directory(paths.input_directory)) {"""

addition = """    const auto explicit_manifest =
        first.at("input").value(
            "manifest",
            Json(nullptr)
        );

    if (!explicit_manifest.is_null()) {

        if (
            !explicit_manifest.is_string()
            || explicit_manifest.get<std::string>().empty()
        ) {

            throw std::runtime_error(
                "input.manifest must be a nonempty path"
            );
        }

        fs::path manifest_path =
            explicit_manifest.get<std::string>();

        // Relative manifest paths are relative to the
        // run configuration, not the working directory.

        if (manifest_path.is_relative()) {

            manifest_path =
                run.source_file.parent_path()
                / manifest_path;
        }

        manifest_path =
            fs::canonical(manifest_path);

        result.platform =
            first.at("input").at("platform")
                .get<std::string>();

        result.format =
            first.at("input").at("format")
                .get<std::string>();

        if (
            result.platform != "ultima"
            || result.format != "cram"
        ) {

            throw std::runtime_error(
                "Explicit manifest ingestion currently "
                "requires Ultima CRAM inputs"
            );
        }

        result.required_streams =
            required_streams(run);

        if (
            result.required_streams
            != std::vector<std::string>{"R1"}
        ) {

            throw std::runtime_error(
                "Ultima input manifest requires "
                "one logical R1 stream"
            );
        }

        result.input_directory =
            manifest_path.parent_path();

        result.output_directory =
            fs::weakly_canonical(
                paths.output_directory
            );

        for (const auto& mode : run.modes) {

            const auto& cfg =
                mode.configuration;

            const auto& input =
                cfg.at("input");

            const auto mode_paths =
                resolve_run_paths(
                    cfg,
                    run.name,
                    run.installation_root
                );

            if (
                input.value(
                    "manifest",
                    Json(nullptr)
                ) != explicit_manifest

                || input.at("platform")
                    != result.platform

                || input.at("format")
                    != result.format

                || fs::weakly_canonical(
                    mode_paths.output_directory
                ) != result.output_directory

                || input.value(
                    "ultima",
                    Json::object()
                ) != first.at("input").value(
                    "ultima",
                    Json::object()
                )

                || cfg.value(
                    "index_registry",
                    Json::object()
                ) != first.value(
                    "index_registry",
                    Json::object()
                )

                || cfg.at("paths").at("indexes")
                    != first.at("paths").at("indexes")
            ) {

                throw std::runtime_error(
                    "Incompatible shared manifest "
                    "settings in mode " + mode.name
                );
            }
        }

        result.discovery_settings = {

            {"method", "explicit_manifest"},

            {"manifest", manifest_path.string()},

            {"automatic_filters_applied", false}
        };

        load_ultima_input_manifest(
            run,
            result,
            manifest_path
        );

        return result;
    }

"""

text = replace(

    text,

    anchor,

    addition + anchor,

    "Explicit manifest discovery branch"
)

stage(path, text)


# ============================================================
# Configuration schema
# ============================================================

path = "scripts/generate_schemas.py"

text = read(path)

anchor = '    "ultima": ref("ultima_input"),'

text = replace(

    text,

    anchor,

    anchor + '\n    "manifest": nullable(S),',

    "Explicit manifest schema"
)

stage(path, text)


# ============================================================
# Apply after all source anchors have been validated
# ============================================================

for path, text in pending.items():

    path.write_text(text)

    print("Updated:", path)

print("MANIFEST_INGESTION_PATCH=PASS")
