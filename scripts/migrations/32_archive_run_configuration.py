from pathlib import Path

path = Path("src/serial_execution.cpp")
text = path.read_text()

old = '''    // Preserve startup provenance before processing.'''

new = '''    // Preserve startup provenance before processing.

    write_json(
        partitions.staging_directory()
            / "_unidex_run_config.json",
        load_json_file(merged.source_file)
    );'''

if '"_unidex_run_config.json"' in text:

    print("RUN_CONFIGURATION_ARCHIVE=ALREADY_APPLIED")

else:

    assert text.count(old) == 1

    path.write_text(text.replace(old, new, 1))

    print("RUN_CONFIGURATION_ARCHIVE=PASS")
