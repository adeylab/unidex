from pathlib import Path

path = Path("src/input_discovery.cpp")
text = path.read_text()

marker = "// Generic physical input preparation."

if marker in text:
    print("GENERIC_INPUT=ALREADY_APPLIED")
    raise SystemExit(0)


def replace(old, new):
    global text

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    text = text.replace(old, new, 1)


replace(
    "#include <fnmatch.h>",
    """#include <fnmatch.h>
#include <sys/stat.h>"""
)


anchor = """std::vector<std::string> required_streams(
    const MergedRun& run
)"""

assert text.count(anchor) == 1

text = text.replace(anchor, r'''
// Generic physical input preparation.

bool generic_format_matches(
    const fs::path& path,
    const std::string& format
)
{
    if (format == "fastq") {

        return is_fastq(path);
    }

    if (format == "bam") {

        return path.extension() == ".bam";
    }

    if (format == "cram") {

        return path.extension() == ".cram";
    }

    return false;
}


bool within_directory(
    const fs::path& path,
    const fs::path& directory
)
{
    const auto relative =
        path.lexically_relative(directory);

    return !relative.empty()
        && *relative.begin() != "..";
}


void load_generic_manifest(
    InputManifest& manifest,
    const fs::path& source
)
{
    if (source.extension() != ".json") {

        throw std::runtime_error(
            "Generic input manifests must be JSON"
        );
    }

    const auto document = load_json_file(source);

    if (
        document.at("manifest_schema_version") != 1
        || document.at("format") != manifest.format
    ) {

        throw std::runtime_error(
            "Incompatible generic input manifest"
        );
    }

    if (
        document.contains("platform")
        && document.at("platform") != manifest.platform
    ) {

        throw std::runtime_error(
            "Manifest platform disagrees with configuration"
        );
    }

    const auto& groups =
        document.at("input_groups");

    if (!groups.is_array() || groups.empty()) {

        throw std::runtime_error(
            "Input manifest requires nonempty input_groups"
        );
    }

    if (
        manifest.format != "fastq"
        && manifest.required_streams.size() != 1
    ) {

        throw std::runtime_error(
            "Current alignment input reader supports "
            "one physical sequence stream"
        );
    }

    std::set<fs::path> seen;

    std::set<std::string> identifiers;

    std::set<std::pair<std::uint64_t, std::uint64_t>>
        seen_inodes;

    for (const auto& row : groups) {

        InputGroup group;

        group.id =
            row.at("id").get<std::string>();

        if (
            group.id.empty()
            || !identifiers.insert(group.id).second
        ) {

            throw std::runtime_error(
                "Empty or duplicate input group identifier"
            );
        }

        const auto& streams =
            row.at("streams");

        if (!streams.is_object()) {

            throw std::runtime_error(
                "Manifest streams must be an object"
            );
        }

        for (
            const auto& name
            : manifest.required_streams
        ) {

            if (!streams.contains(name)) {

                throw std::runtime_error(
                    "Missing required stream "
                    + name + " in " + group.id
                );
            }

            const auto& entry =
                streams.at(name);

            fs::path physical =
                entry.is_string()
                ? entry.get<std::string>()
                : entry.at("path").get<std::string>();

            if (physical.is_relative()) {

                physical =
                    source.parent_path() / physical;
            }

            physical = fs::canonical(physical);

            if (
                !fs::is_regular_file(physical)
                || !generic_format_matches(
                    physical, manifest.format
                )
            ) {

                throw std::runtime_error(
                    "Invalid manifest input: "
                    + physical.string()
                );
            }

            if (
                within_directory(
                    physical,
                    manifest.output_directory
                )
                || within_directory(
                    manifest.output_directory,
                    physical.parent_path()
                )
            ) {

                throw std::runtime_error(
                    "Output overlaps physical input"
                );
            }

            struct stat info {};

            if (::stat(physical.c_str(), &info) != 0) {

                throw std::runtime_error(
                    "Cannot stat input: "
                    + physical.string()
                );
            }

            const auto inode = std::make_pair(
                static_cast<std::uint64_t>(info.st_dev),
                static_cast<std::uint64_t>(info.st_ino)
            );

            if (!seen_inodes.insert(inode).second) {

                throw std::runtime_error(
                    "Duplicate physical input inode"
                );
            }

            auto file = make_file(
                name,
                physical,
                manifest.format == "fastq"
                ? InputRecordFormat::Fastq
                : InputRecordFormat::Alignment,
                seen
            );

            if (
                entry.is_object()
                && entry.contains("size_bytes")
                && entry.at("size_bytes")
                    != file.size_bytes
            ) {

                throw std::runtime_error(
                    "Manifest file-size mismatch: "
                    + physical.string()
                );
            }

            group.files.push_back(
                std::move(file)
            );
        }

        manifest.groups.push_back(
            std::move(group)
        );
    }
}


void discover_generic(
    InputManifest& manifest
)
{
    if (manifest.required_streams.size() != 1) {

        throw std::runtime_error(
            "Generic automatic discovery requires one "
            "logical stream. Use an explicit manifest "
            "for synchronized multiple-stream inputs."
        );
    }

    const auto& settings =
        manifest.discovery_settings;

    const auto patterns =
        settings.at("patterns")
            .get<std::vector<std::string>>();

    const auto exclusions =
        settings.value(
            "exclude_patterns",
            std::vector<std::string>{}
        );

    std::set<fs::path> seen;

    for (
        const auto& path
        : list_files(
            manifest.input_directory,
            settings.value("recursive", false)
        )
    ) {

        if (
            !generic_format_matches(
                path, manifest.format
            )
            || !matches_any(
                patterns,
                path.filename().string()
            )
        ) {

            continue;
        }

        const auto relative =
            path.lexically_relative(
                manifest.input_directory
            ).string();

        if (
            matches_any(exclusions, relative)
            || matches_any(
                exclusions,
                path.filename().string()
            )
        ) {

            manifest.excluded_files.push_back({
                path,
                "exclude_pattern"
            });

            continue;
        }

        InputGroup group;

        group.id = relative;

        group.files.push_back(
            make_file(
                manifest.required_streams.front(),
                path,
                manifest.format == "fastq"
                ? InputRecordFormat::Fastq
                : InputRecordFormat::Alignment,
                seen
            )
        );

        manifest.groups.push_back(
            std::move(group)
        );
    }
}


''' + anchor, 1)


# Remove the Ultima-only restriction on explicit manifests.

start = text.index(
    '        if (\n'
    '            result.platform != "ultima"'
)

end = text.index(
    '        result.input_directory =',
    start
)

text = text[:start] + '''        result.required_streams =
            required_streams(run);

        if (result.required_streams.empty()) {

            throw std::runtime_error(
                "No required manifest streams"
            );
        }

''' + text[end:]


replace(
    """        load_ultima_input_manifest(
            run,
            result,
            manifest_path
        );""",

    """        if (
            result.platform == "ultima"
            && result.format == "cram"
        ) {

            if (
                result.required_streams
                != std::vector<std::string>{"R1"}
            ) {

                throw std::runtime_error(
                    "Ultima PCR discovery requires R1"
                );
            }

            load_ultima_input_manifest(
                run,
                result,
                manifest_path
            );

        } else {

            load_generic_manifest(
                result,
                manifest_path
            );
        }"""
)


replace(
    '''        result.platform != "illumina"
        && result.platform != "ultima"''',

    '''        result.platform != "illumina"
        && result.platform != "ultima"
        && result.platform != "generic"'''
)


replace(
    '''        discover_illumina(result);

    } else {''',

    '''        discover_illumina(result);

    } else if (result.platform == "generic") {

        discover_generic(result);

    } else {'''
)

path.write_text(text)

print("GENERIC_INPUT=PASS")
