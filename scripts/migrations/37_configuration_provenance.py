from pathlib import Path

path = Path("configuration/aggregate_runs.py")
text = path.read_text()

old = """    resolved = resolve(
        result, command
    )

    baseline = None"""

new = """    # Preserve the original user-level configuration
    # documents independently of compiled annotations.

    result["_comment_aggregation"]["source_configurations"] = [
        load(path) for path in paths
    ]

    if len(paths) == 1:

        result["_comment_user_run_config"] = load(
            paths[0]
        )

    resolved = resolve(
        result, command
    )

    baseline = None"""

assert text.count(old) == 1

path.write_text(
    text.replace(old, new, 1)
)


path = Path("src/serial_execution.cpp")
text = path.read_text()

old = '''    write_json(
        partitions.staging_directory()
            / "_unidex_run_config.json",
        load_json_file(merged.source_file)
    );'''

new = '''    const auto supplied_configuration =
        load_json_file(merged.source_file);

    auto archived_run_configuration =
        supplied_configuration;

    if (
        supplied_configuration.contains(
            "_comment_user_run_config"
        )
    ) {

        archived_run_configuration =
            supplied_configuration.at(
                "_comment_user_run_config"
            );

    }

    write_json(
        partitions.staging_directory()
            / "_unidex_run_config.json",
        archived_run_configuration
    );'''

assert text.count(old) == 1

path.write_text(
    text.replace(old, new, 1)
)

print("CONFIGURATION_PROVENANCE=PASS")
