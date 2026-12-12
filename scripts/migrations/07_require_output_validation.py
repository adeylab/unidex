from pathlib import Path

header = Path("include/unidex/partition_manager.hpp")
source = Path("src/partition_manager.cpp")

h = header.read_text()
s = source.read_text()


def replace(text, old, new):

    assert text.count(old) == 1, old

    return text.replace(old, new, 1)


h = replace(
    h,
    "void validate_outputs() const;",
    "void validate_outputs();"
)

h = replace(
    h,
    "    bool published_ = false;",
    """    bool validated_ = false;

    bool published_ = false;"""
)

start = s.index(
    "void PartitionManager::validate_outputs() const"
)

end = s.index(
    "void PartitionManager::publish()",
    start
)

s = s[:start] + '''void PartitionManager::validate_outputs()
{
    if (!finalized_ || failed_ || published_) {

        throw std::logic_error(
            "Validate only finalized staged outputs"
        );
    }

    validated_ = false;

    try {

        for (const auto& [key, partition] : partitions_) {

            (void)key;

            const auto validation =
                validate_physical_output(

                    partition.staged_paths,

                    partition.destination.format,

                    partition.destination.layout,

                    partition.writer->bundles_written()
                );

            if (
                validation.records
                != partition.writer->records_written()
            ) {

                throw std::runtime_error(
                    "Independent output validation failed"
                );
            }
        }

        validated_ = true;

    } catch (...) {

        failed_ = true;

        throw;
    }
}


''' + s[end:]

s = replace(
    s,
    """            "Publish only finalized outputs"
        );
    }""",

    """            "Publish only finalized outputs"
        );
    }

    if (!validated_) {

        throw std::logic_error(
            "Physical output validation is required "
            "before publication"
        );
    }"""
)

s = replace(
    s,
    '        {"published", published_},',

    '''        {"published", published_},

        {"validated", validated_},'''
)

header.write_text(h)
source.write_text(s)

print("OUTPUT_VALIDATION_GATE=PASS")
