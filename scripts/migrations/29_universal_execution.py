from pathlib import Path

path = Path("src/serial_execution.cpp")
text = path.read_text()

marker = "// Physical format and assay output are independent."

if marker in text:
    print("UNIVERSAL_EXECUTION=ALREADY_APPLIED")
    raise SystemExit(0)


def replace(old, new):
    global text

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    text = text.replace(old, new, 1)


start = text.index(
    '    const bool ultima =',
    text.index("void check_mode_execution_scope(")
)

end = text.index(
    '    if (\n'
    '        !output.value("write_assigned"',
    start
)

text = text[:start] + r'''
    // Physical format and assay output are independent.

    const auto format =
        input.at("format").get<std::string>();

    const bool alignment_input =
        format == "bam" || format == "cram";

    if (format != "fastq" && !alignment_input) {

        throw std::runtime_error(
            "Unsupported physical input format: "
            + format
        );
    }

    const auto layout =
        input.at("layout").get<std::string>();

    if (
        layout != "single_end"
        && layout != "paired_end"
    ) {

        throw std::runtime_error(
            "Unsupported physical input layout"
        );
    }

    if (
        alignment_input
        && (
            layout != "single_end"
            || input.at("required_streams").size() != 1
        )
    ) {

        throw std::runtime_error(
            "Paired or multiple-stream alignment input "
            "requires a future physical reader extension"
        );
    }

    if (
        output.at("format") != "fastq"
        && output.at("format") != "bam"
        && output.at("format") != "cram"
    ) {

        throw std::runtime_error(
            "Unsupported output format"
        );
    }

    // The existing assembler independently validates
    // configured output reads and their output layout.

    if (
        input.contains("reverse_complement_streams")
        && !input.at("reverse_complement_streams").empty()
    ) {

        throw std::runtime_error(
            "Physical stream reverse complementation "
            "is not implemented in this execution engine"
        );
    }

    if (input.contains("streams")) {

        for (
            const auto& [name, source]
            : input.at("streams").items()
        ) {

            if (source.is_object()) {

                const auto type =
                    source.value(
                        "source", std::string("")
                    );

                if (
                    type != (
                        alignment_input
                        ? "alignment_sequence"
                        : "fastq"
                    )
                ) {

                    throw std::runtime_error(
                        "Unsupported physical stream source: "
                        + name + "/" + type
                    );
                }

            } else {

                throw std::runtime_error(
                    "Explicit physical paths must be "
                    "provided through input.manifest"
                );
            }
        }
    }

''' + text[end:]


replace(
    '''    if (ultima) {

        const auto alignment =
            input.value("alignment", Json::object());''',

    '''    if (alignment_input) {

        const auto alignment =
            input.value("alignment", Json::object());'''
)


# Use the physical format, not the vendor, to determine
# whether alignment flags need validation.

replace(
    '''    const bool illumina =
        manifest.platform == "illumina"
        && manifest.format == "fastq";

    if (
        (!ultima && !illumina)
        || manifest.groups.empty()''',

    '''    const bool alignment_input =
        manifest.format == "bam"
        || manifest.format == "cram";

    if (
        (manifest.format != "fastq" && !alignment_input)
        || manifest.groups.empty()'''
)


# Retain Ultima-specific metadata preparation.
# For generic alignment inputs, allow unrestricted RG
# metadata recognition unless manifest validation is requested.

replace(
    '''    AssayCompilerOptions compiler_options;

    compiler_options.allowed_read_groups =
        read_groups;''',

    '''    if (alignment_input && !ultima) {

        for (const auto& selected : resolved.modes) {

            for (
                const auto& [role, barcode]
                : selected.barcodes
            ) {

                const auto source =
                    barcode.configuration.value(
                        "source", Json::object()
                    );

                if (
                    source.value(
                        "type", std::string("")
                    ) == "alignment_tag"
                    && source.value(
                        "validate_against_manifest", false
                    )
                ) {

                    throw std::runtime_error(
                        "Generic RG manifest validation "
                        "is not yet supported: " + role
                    );
                }
            }
        }
    }

    AssayCompilerOptions compiler_options;

    compiler_options.allowed_read_groups =
        read_groups;'''
)


# Select the alignment record from the manifest's
# logical stream rather than assume R1.

replace(
    '''        if (ultima) {

            const auto& record =
                item.bundle.streams.at("R1");''',

    '''        if (alignment_input) {

            const auto& record =
                item.bundle.streams.at(
                    manifest.required_streams.front()
                );'''
)


replace(
    '''            if (
                !record.read_group
                || *record.read_group
                    != expected_rg(''',

    '''            if (
                ultima
                && (
                    !record.read_group
                    || *record.read_group
                    != expected_rg('''
)

replace(
    '''                            item.input_group_index
                        )
                    )
            ) {''',

    '''                            item.input_group_index
                        )
                    )
                )
            ) {'''
)


# Apply equivalent validation in the ordered consumer.

replace(
    '''        if (ultima) {

            const auto& record =
                input.bundle.streams.at("R1");''',

    '''        if (alignment_input) {

            const auto& record =
                input.bundle.streams.at(
                    manifest.required_streams.front()
                );'''
)


start = text.index(
    '            const auto& group =\n'
    '                manifest.groups.at(\n'
    '                    input.input_group_index'
)

end = text.index(
    '        // FASTQ synchronization',
    start
)

original = text[start:end]

# The final closing brace belongs to the physical
# alignment validation block, not RG reconciliation.

assert original.rstrip().endswith("}")

body = original.rstrip()
body = body[:body.rfind("}")].rstrip()

text = text[:start] + (
    "            if (ultima) {\n\n"
    + "\n".join(
        "    " + line if line else ""
        for line in body.splitlines()
    )
    + "\n            }\n        }\n\n"
) + text[end:]


# Output RG identity checks are relevant only when
# the assay declares the manifest-scoped PCR output.
# FASTQ output does not require an alignment RG.

replace(
    '''            ultima
            && (
                !assembled.bundle.first.read_group''',

    '''            context.retire_by_pcr
            && writer_options.format != OutputFormat::Fastq
            && (
                !assembled.bundle.first.read_group'''
)


path.write_text(text)

print("UNIVERSAL_EXECUTION=PASS")
