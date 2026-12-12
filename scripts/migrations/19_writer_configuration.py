import json

from pathlib import Path

global_path = Path("unidex.json")
schema_path = Path("scripts/generate_schemas.py")
serial_path = Path("src/serial_execution.cpp")
main_path = Path("src/main.cpp")

config = json.loads(global_path.read_text())
schema = schema_path.read_text()
serial = serial_path.read_text()
main = main_path.read_text()

defaults = {
    "_comment": "General computational settings for output partition management.",
    "strategy": "direct",
    "buffer_memory_mb": 128,
    "partition_buffer_kb": 256
}

states = [
    "writer_management" in config["output"],
    '"writer_management": obj({' in schema,
    "// Configure run-wide writer management." in serial
]

if all(states):
    print("WRITER_CONFIGURATION=ALREADY_APPLIED")
    raise SystemExit(0)

if any(states):
    raise RuntimeError("Partially applied migration")


def replace(text, old, new):

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    return text.replace(old, new, 1)


# General installation defaults.

config["output"]["writer_management"] = defaults


# JSON schema.

schema = replace(
    schema,
    '''    "max_open_files": P
}))''',
    '''    "max_open_files": P,

    "writer_management": obj({
        "strategy": enum("direct", "buffered_spool"),
        "buffer_memory_mb": integer(1, 65536),
        "partition_buffer_kb": integer(1, 67108864)
    })
}))'''
)


# Connect the resolved settings to the partition manager.
# This anchor is independent of the platform-specific
# partition retirement implementation.

serial = replace(
    serial,
    '''    PartitionManager partitions(
        partition_options
    );''',
    '''    // Configure run-wide writer management.

    const auto management =
        output.value(
            "writer_management",
            Json::object()
        );

    const auto strategy =
        management.value(
            "strategy",
            std::string("direct")
        );

    if (strategy == "direct") {

        partition_options.writer_strategy =
            WriterManagementStrategy::Direct;

    } else if (strategy == "buffered_spool") {

        partition_options.writer_strategy =
            WriterManagementStrategy::BufferedSpool;

    } else {

        throw std::invalid_argument(
            "Unknown writer management strategy: "
            + strategy
        );
    }

    auto read_positive_integer =
        [&](const std::string& key,
            std::int64_t fallback,
            std::int64_t maximum)
    {
        const auto value =
            management.value(key, Json(fallback));

        if (!value.is_number_integer()) {

            throw std::invalid_argument(
                "Writer management requires an integer: "
                + key
            );
        }

        if (
            value < 1
            || value > maximum
        ) {

            throw std::invalid_argument(
                "Writer management value out of range: "
                + key
            );
        }

        return value.get<std::size_t>();
    };

    const auto memory_mb =
        read_positive_integer(
            "buffer_memory_mb", 128, 65536
        );

    const auto partition_kb =
        read_positive_integer(
            "partition_buffer_kb", 256, 67108864
        );

    partition_options.buffer_memory_bytes =
        memory_mb * 1024ULL * 1024ULL;

    partition_options.partition_buffer_bytes =
        partition_kb * 1024ULL;

    if (
        partition_options.partition_buffer_bytes
        > partition_options.buffer_memory_bytes
    ) {

        throw std::invalid_argument(
            "Partition buffer exceeds global writer buffer budget"
        );
    }

    PartitionManager partitions(
        partition_options
    );'''
)


# Update the outdated build-info label.

main = main.replace(
    '"serial_ultima"',
    '"serial"'
)

# Write after all migration anchors have been checked.

global_path.write_text(
    json.dumps(config, indent=4) + "\n"
)

schema_path.write_text(schema)
serial_path.write_text(serial)
main_path.write_text(main)

print("WRITER_CONFIGURATION=PASS")
