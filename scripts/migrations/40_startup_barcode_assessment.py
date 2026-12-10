from pathlib import Path

path = Path("src/serial_execution.cpp")
text = path.read_text()


def replace(old, new):

    global text

    assert text.count(old) == 1, old

    text = text.replace(old, new, 1)


replace(
    '#include "unidex/serial_execution.hpp"',
    '''#include "unidex/serial_execution.hpp"
#include "unidex/barcode_assessment.hpp"'''
)

replace(
    "    check_execution_scope(resolved);",
    '''    check_execution_scope(resolved);

    const auto barcode_assessment =
        assess_run_barcodes(resolved);

    for (const auto& warning :
        barcode_assessment.at("warnings")
    ) {

        std::cerr
            << "UniDex WARNING: "
            << warning.get<std::string>()
            << '\\n';
    }'''
)

replace(
    '''    write_json(
        partitions.staging_directory()
            / "_unidex_input_manifest.json",''',
    '''    write_json(
        partitions.staging_directory()
            / "_unidex_barcode_assessment.json",
        barcode_assessment
    );

    write_json(
        partitions.staging_directory()
            / "_unidex_input_manifest.json",'''
)

path.write_text(text)

print("STARTUP_BARCODE_ASSESSMENT=PASS")
