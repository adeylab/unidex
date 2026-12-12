from pathlib import Path

main = Path("src/main.cpp")
cmake = Path("CMakeLists.txt")

text = main.read_text()
build = cmake.read_text()


def replace(text, old, new):

    assert text.count(old) == 1, old[:200]

    return text.replace(old, new, 1)


text = replace(
    text,
    '#include "unidex/input_preflight.hpp"',
    '''#include "unidex/input_preflight.hpp"
#include "unidex/serial_execution.hpp"'''
)

text = replace(
    text,
    "    bool preflight_input = false;",
    """    bool preflight_input = false;

    bool execute = false;"""
)

anchor = """    app.add_option(
        "--preflight-records","""

addition = '''    auto* execute_option = app.add_flag(
        "--execute",
        execute,
        "Execute the validated serial demultiplexing pipeline"
    )->needs(run_config_option);

    execute_option->excludes(show_config_option);
    execute_option->excludes(resolve_config_option);
    execute_option->excludes(validate_config_option);
    execute_option->excludes(architecture_option);
    execute_option->excludes(discovery_option);
    execute_option->excludes(preflight_option);

'''

text = replace(
    text,
    anchor,
    addition + anchor
)

text = replace(
    text,
    """                && !preflight_input
            )""",

    """                && !preflight_input
                && !execute
            )"""
)

text = replace(
    text,
    '''                    "Demultiplexing is not implemented yet. "
                    "Use --show-config to inspect the "
                    "merged configuration."''',

    '''                    "Use --execute to run demultiplexing "
                    "or --show-config to inspect configuration."'''
)

anchor = """            if (preflight_input) {"""

addition = """            if (execute) {

                if (!index_directory.empty()) {

                    throw std::runtime_error(
                        "For execution, configure the index "
                        "directory in the run JSON"
                    );
                }

                const auto report =
                    unidex::execute_serial(merged);

                std::cout
                    << report.dump(4)
                    << '\\\\n';

                return EXIT_SUCCESS;
            }

"""

text = replace(
    text,
    anchor,
    addition + anchor
)

# Advertise the available engine without claiming that
# all planned demultiplexing modes are implemented.

text = replace(
    text,
    '            {"development_phase", "initial_framework"},',
    '            {"development_phase", "serial_execution"},'
)

text = replace(
    text,
    '            {"demultiplexing_implemented", false},',
    '''            {"demultiplexing_implemented", true},
            {"execution_engine", "serial_ultima"},
            {"parallel_execution_implemented", false},'''
)

build = replace(
    build,
    "    src/input_preflight.cpp",
    """    src/input_preflight.cpp
    src/serial_execution.cpp"""
)

main.write_text(text)

cmake.write_text(build)

print("SERIAL_EXECUTION_CLI=PASS")
