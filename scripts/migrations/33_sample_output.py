from pathlib import Path
import re


def replace(text, old, new):

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    return text.replace(old, new, 1)


def remove_guard(text, message):

    pattern = (
        r'\n    if \(\n'
        r'        config\.contains\("annotations"\)'
        r'[\s\S]*?'
        + re.escape(message)
        + r'[\s\S]*?\n    \}\n'
    )

    updated, n = re.subn(
        pattern, "\n", text, count=1
    )

    assert n == 1, message

    return updated


changes = {}


# ------------------------------------------------------------
# Output assembler interface
# ------------------------------------------------------------

path = Path("include/unidex/output_assembler.hpp")
text = path.read_text()

text = replace(
    text,
    '#include "unidex/barcode_combination.hpp"',
    '''#include "unidex/barcode_combination.hpp"
#include "unidex/sample_annotation.hpp"'''
)

text = replace(
    text,
    "    OutputBundle bundle;",
    '''    OutputBundle bundle;

    std::string sample;'''
)

text = replace(
    text,
    "        BarcodeCombination,\n        Constant",
    "        BarcodeCombination,\n        Constant,\n        Sample"
)

text = replace(
    text,
    "    BarcodeRepresentationResolver resolver_;",
    '''    BarcodeRepresentationResolver resolver_;

    SampleAnnotation annotation_;'''
)

changes[path] = text


# ------------------------------------------------------------
# Output assembler implementation
# ------------------------------------------------------------

path = Path("src/output_assembler.cpp")
text = path.read_text()

text = replace(
    text,
    "      resolver_(mode)",
    """      resolver_(mode),
      annotation_(mode)"""
)

text = remove_guard(
    text,
    "Annotation output is not implemented yet"
)

text = replace(
    text,
    '''            "original_name",
            "mode",
            "run"''',
    '''            "original_name",
            "mode",
            "run",
            "sample"'''
)

text = replace(
    text,
    '''    for (const auto& role : partition_roles_) {

        if (
            role != "mode"
            && !resolver_.has_role(role)
        ) {''',
    '''    for (const auto& role : partition_roles_) {

        if (role == "sample") {

            if (!annotation_.enabled()) {
                throw std::invalid_argument(
                    "Sample partitioning requires annotations"
                );
            }

            continue;
        }

        if (
            role != "mode"
            && !resolver_.has_role(role)
        ) {'''
)

text = replace(
    text,
    '''        } else if (source == "barcode") {''',
    '''        } else if (
            source == "sample"
            || source == "annotation"
        ) {

            if (
                !annotation_.enabled()
                || tag == "RG"
            ) {
                throw std::invalid_argument(
                    "Sample tag requires annotations "
                    "and cannot use RG"
                );
            }

            binding.source = TagSource::Sample;

        } else if (source == "barcode") {'''
)

text = replace(
    text,
    '''    assembled.mode = mode_;''',
    '''    assembled.mode = mode_;

    assembled.sample = annotation_.assign(result);'''
)

text = replace(
    text,
    '''            {"run", run_}
        });''',
    '''            {"run", run_},

            {"sample", assembled.sample}
        });'''
)

text = replace(
    text,
    '''        } else {

            const auto& barcode =
                result.barcodes.at(role);

            assembled.partition_key''',
    '''        } else if (role == "sample") {

            assembled.partition_key.push_back(
                assembled.sample
            );

            assembled.partition_values.emplace(
                role, assembled.sample
            );

        } else {

            const auto& barcode =
                result.barcodes.at(role);

            assembled.partition_key'''
)

text = replace(
    text,
    '''        auto value =
            render_tag(binding, result);''',
    '''        auto value =
            binding.source == TagSource::Sample
            ? assembled.sample
            : render_tag(binding, result);'''
)

changes[path] = text


# ------------------------------------------------------------
# Partition router
# ------------------------------------------------------------

path = Path("src/partition_router.cpp")
text = path.read_text()

text = replace(
    text,
    '''        if (!mode.barcodes.contains(role)) {''',
    '''        if (
            role != "sample"
            && !mode.barcodes.contains(role)
        ) {'''
)

changes[path] = text


# ------------------------------------------------------------
# Configuration schema
# ------------------------------------------------------------

path = Path("scripts/generate_schemas.py")
text = path.read_text()

text = replace(
    text,
    '''define("annotations", obj({
    "enabled": B,''',
    '''define("annotation_rule", obj({
    "sample_id": S,
    "barcodes": mapping(UNIQUE_STRINGS)
}, required=("sample_id", "barcodes")))

define("annotations", obj({
    "enabled": B,
    "rules": array(ref("annotation_rule")),
    "legacy_assignments": mapping(S),
    "samples": mapping(mapping(ref("barcode"))),'''
)

text = replace(
    text,
    '''        "barcode_combination",
        "annotation",''',
    '''        "barcode_combination",
        "sample",
        "annotation",'''
)

changes[path] = text


# ------------------------------------------------------------
# Execution scope
# ------------------------------------------------------------

path = Path("src/serial_execution.cpp")
text = path.read_text()

text = remove_guard(
    text,
    "Execution-level sample annotations"
)

changes[path] = text


for path, text in changes.items():

    path.write_text(text)

print("SAMPLE_OUTPUT_INTEGRATION=PASS")
