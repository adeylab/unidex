from pathlib import Path

source = Path("src/serial_execution.cpp")
cmake = Path("CMakeLists.txt")

text = source.read_text()
build = cmake.read_text()

marker = "// Archive universal molecular QC."

if marker in text:

    print("INTEGRATED_QC=ALREADY_APPLIED")
    raise SystemExit(0)


def replace(old, new):

    global text

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    text = text.replace(old, new, 1)


replace(
    '#include "unidex/ordered_pipeline.hpp"',

    '''#include "unidex/ordered_pipeline.hpp"
#include "unidex/qc_collector.hpp"
#include "unidex/read_architecture.hpp"'''
)


# Each mode owns independent QC counters.

replace(
    '''    UnifiedOutputOptions writer_options;

    bool retire_by_pcr = false;''',

    '''    UnifiedOutputOptions writer_options;

    ModeQc qc;

    bool retire_by_pcr = false;'''
)


replace(
    '''          writer_options(
              compile_output_options(mode, output)
          )
    {''',

    '''          writer_options(
              compile_output_options(mode, output)
          ),
          qc(
              mode.configuration.value(
                  "qc", Json::object()
              )
          )
    {'''
)


# Run-wide input QC.

replace(
    '''    OutputCounterManager counters;''',

    '''    OutputCounterManager counters;

    RunInputQc input_qc(
        config.value("qc", Json::object())
    );'''
)


# Save the already-resolved architecture.

replace(
    '''    BundleReaderOptions reader_options;''',

    '''    write_json(
        partitions.staging_directory()
            / "_unidex_architecture.json",
        describe_architecture(resolved)
    );

    BundleReaderOptions reader_options;'''
)


# Count every consumed input once.

replace(
    '''        ++physical;

        auto& stats =''',

    '''        ++physical;

        input_qc.observe(input.bundle);

        auto& stats ='''
)


# Count every evaluated assay before assignment policy.

replace(
    '''            ++context.outcomes[
                assay_status_name(result.status)
            ];''',

    '''            ++context.outcomes[
                assay_status_name(result.status)
            ];

            context.qc.observe_evaluation(result);'''
)


# Count only emitted assignments in output QC.

replace(
    '''        ++context.emitted;

        const auto records =''',

    '''        ++context.emitted;

        context.qc.observe_emission(result);

        const auto records ='''
)


# Archive the collected statistics before publication.

replace(
    '''    report["status"] = "complete";''',

    '''    // Archive universal molecular QC.

    Json molecular_qc = {

        {"schema_version", 1},

        {"run", resolved.name},

        {"input", input_qc.summary()},

        {"modes", Json::object()}
    };

    for (const auto& context : contexts) {

        molecular_qc["modes"][context->name] =
            context->qc.summary();
    }

    write_json(
        partitions.staging_directory()
            / "_unidex_qc.json",
        molecular_qc
    );

    report["qc_file"] = "_unidex_qc.json";

    report["architecture_file"] =
        "_unidex_architecture.json";

    report["status"] = "complete";'''
)


# Register the new collector with the core library.

anchor = "    src/serial_execution.cpp"

assert build.count(anchor) == 1

build = build.replace(
    anchor,
    anchor + "\n    src/qc_collector.cpp",
    1
)

source.write_text(text)
cmake.write_text(build)

print("INTEGRATED_QC=PASS")
