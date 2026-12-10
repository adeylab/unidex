from pathlib import Path

path = Path("src/serial_execution.cpp")
text = path.read_text()


def replace(old, new):

    global text

    assert text.count(old) == 1, (
        f"Expected one occurrence:\n{old[:300]}"
    )

    text = text.replace(old, new, 1)


def replace_region(start_anchor, end_anchor, replacement):

    global text

    assert text.count(start_anchor) == 1
    assert text.count(end_anchor) == 1

    start = text.index(start_anchor)
    end = text.index(end_anchor, start)

    text = text[:start] + replacement + text[end:]


def wrap_region(start_anchor, end_anchor, condition):

    global text

    assert text.count(start_anchor) == 1
    assert text.count(end_anchor) == 1

    start = text.index(start_anchor)
    end = text.index(end_anchor, start)

    original = text[start:end].rstrip()

    indented = "\n".join(
        "    " + line if line else ""
        for line in original.splitlines()
    )

    text = (
        text[:start]
        + f"    if ({condition}) {{\n\n"
        + indented
        + "\n    }\n\n"
        + text[end:]
    )


# ============================================================
# 1. Define supported execution profiles from configuration.
# ============================================================

replace_region(
    '''    if (
        mode.name != "sciMET_ultima_UG100"''',

    '''    if (
        !output.value("write_assigned", true)''',

    r'''    const bool ultima =
        input.value("platform", std::string("")) == "ultima"
        && input.at("format") == "cram"
        && input.at("layout") == "single_end"
        && input.at("required_streams")
            == Json::array({"R1"})
        && output.at("format") == "cram"
        && output.at("partition_by")
            == Json::array({"PCR"})
        && config.at("output_reads").size() == 1
        && config.at("output_reads").contains("R1");

    const bool illumina =
        input.value("platform", std::string("")) == "illumina"
        && input.at("format") == "fastq"
        && input.at("layout") == "paired_end"
        && config.at("output_reads").size() == 2
        && config.at("output_reads").contains("R1")
        && config.at("output_reads").contains("R2")
        && output.at("partition_by")
            == Json::array({"mode"})
        && (
            output.at("format") == "fastq"
            || output.at("format") == "bam"
            || output.at("format") == "cram"
        );

    if (!ultima && !illumina) {

        throw std::runtime_error(
            "Unsupported serial execution profile: "
            "expected Ultima single-end CRAM/PCR or "
            "Illumina paired-end FASTQ/mode"
        );
    }

'''
)


# ============================================================
# 2. Alignment validation policy is relevant only to Ultima.
# ============================================================

wrap_region(
    '''    const auto alignment =
        input.value("alignment", Json::object());''',

    '''    if (
        input.value(
            "wait_for_input", Json::object()''',

    "ultima"
)


# ============================================================
# 3. Determine the execution profile after discovery.
# ============================================================

replace_region(
    '''    if (
        manifest.platform != "ultima"''',

    '''    if (fs::exists(manifest.output_directory))''',

    r'''    const bool ultima =
        manifest.platform == "ultima"
        && manifest.format == "cram";

    const bool illumina =
        manifest.platform == "illumina"
        && manifest.format == "fastq";

    if (
        (!ultima && !illumina)
        || manifest.groups.empty()
        || config.at("input").at("platform")
            != manifest.platform
        || config.at("input").at("format")
            != manifest.format
    ) {

        throw std::runtime_error(
            "Unsupported or empty execution manifest"
        );
    }

'''
)


# ============================================================
# 4. Only Ultima needs run-specific PCR sequence/RG mapping.
# ============================================================

wrap_region(
    '''    for (const auto& group : manifest.groups) {

        const auto rg = expected_rg(group);''',

    '''    std::cerr
        << "UniDex: preflight of "''',

    "ultima"
)


replace(
    '''    output_options.metadata_values["PCR"] =
        read_groups;''',

    '''    if (ultima) {

        output_options.metadata_values["PCR"] =
            read_groups;
    }'''
)


# ============================================================
# 5. Only Ultima has manifest-known partition membership.
# ============================================================

wrap_region(
    '''    for (
        std::size_t i = 0;
        i < manifest.groups.size();
        ++i
    ) {

        last_group_by_pcr[''',

    '''    std::size_t retirement_cursor = 0;''',

    "ultima"
)


replace(
    '''        [&](std::size_t completed_before)
    {
        while (''',

    '''        [&](std::size_t completed_before)
    {
        if (!ultima) {
            return;
        }

        while ('''
)


# ============================================================
# 6. Separate physical validation from assay processing.
# ============================================================

replace(
    '''        const auto& record =
            input.bundle.streams.at("R1");

        const auto flags =
            record.alignment_flags;

        auto count_outcome =''',

    '''        auto count_outcome ='''
)


replace_region(
    '''        if (flags & (0x100 | 0x800))''',

    '''        const auto assay_start = Clock::now();''',

    r'''        std::string identifier;

        if (ultima) {

            const auto& record =
                input.bundle.streams.at("R1");

            const auto flags =
                record.alignment_flags;

            if (flags & (0x100 | 0x800)) {

                count_outcome("excluded_alignment");

                continue;
            }

            if (
                !(flags & 0x4)
                || (flags & 0x1)
                || (flags & 0x10)
            ) {

                throw std::runtime_error(
                    "Unsupported physical alignment flags "
                    "in input group " + input.input_group_id
                );
            }

            const auto& group =
                manifest.groups.at(
                    input.input_group_index
                );

            identifier = expected_rg(group);

            if (
                !record.read_group
                || *record.read_group != identifier
            ) {

                throw std::runtime_error(
                    "Input-specific RG mismatch in "
                    + input.input_group_id
                );
            }
        }

        // FASTQ synchronization and physical record
        // structure are validated by BundleReader.
        //
        // Apply remaining sequence/quality checks to
        // every required physical stream.

        bool empty_sequence = false;
        bool missing_qualities = false;

        for (
            const auto& [name, record] :
            input.bundle.streams
        ) {

            (void)name;

            empty_sequence |= record.sequence.empty();

            missing_qualities |= !record.qualities;

            if (
                record.qualities
                && record.sequence.size()
                    != record.qualities->size()
            ) {

                throw std::runtime_error(
                    "Sequence/quality length mismatch in "
                    + input.input_group_id
                );
            }
        }

        if (empty_sequence) {

            count_outcome("empty_sequence");

            continue;
        }

        if (missing_qualities) {

            count_outcome("missing_qualities");

            continue;
        }

'''
)


# ============================================================
# 7. Support paired-end assembled output.
# ============================================================

replace_region(
    '''        if (
            assembled.bundle.second
            || !assembled.bundle.first.read_group''',

    '''        const auto destination =
            router.route(assembled);''',

    r'''        if (
            assembled.bundle.second.has_value()
            != (writer_options.layout == OutputLayout::PairedEnd)
        ) {

            throw std::runtime_error(
                "Unexpected assembled output layout"
            );
        }

        if (
            ultima
            && (
                !assembled.bundle.first.read_group
                || *assembled.bundle.first.read_group
                    != identifier
            )
        ) {

            throw std::runtime_error(
                "Unexpected assembled output identity"
            );
        }

'''
)


# ============================================================
# 8. Preserve Ultima partition retirement guarantees.
# ============================================================

start_anchor = '''        const auto [partition_it, partition_inserted] =
            partition_by_pcr.emplace('''

end_anchor = '''        ++cell_counts[
            assembled.barcode_identity
        ];'''

assert text.count(start_anchor) == 1
assert text.count(end_anchor) == 1

start = text.index(start_anchor)
end = text.index(end_anchor, start)

original = text[start:end].rstrip()

indented = "\n".join(
    "    " + line if line else ""
    for line in original.splitlines()
)

text = (
    text[:start]
    + "        if (ultima) {\n\n"
    + indented
    + "\n        }\n\n"
    + text[end:]
)


# ============================================================
# 9. Count retained genomic bases across all output mates.
# ============================================================

replace(
    '''        const auto bases =
            assembled.bundle.first.sequence.size();''',

    '''        const auto bases =
            assembled.bundle.first.sequence.size()
            + (
                assembled.bundle.second
                ? assembled.bundle.second->sequence.size()
                : 0
            );'''
)


# ============================================================
# 10. FASTQ groups do not have Ultima vendor metadata.
# ============================================================

replace(
    '''        const auto vendor_count =
            metadata.value(
                "vendor_total_reads",
                Json(nullptr)
            );''',

    '''        const auto vendor_count =
            metadata.is_object()
            ? metadata.value(
                "vendor_total_reads",
                Json(nullptr)
            )
            : Json(nullptr);'''
)


# ============================================================
# 11. Account for paired sequencing records correctly.
# ============================================================

replace(
    '''    if (
        output_summary.at("bundles_written") != assigned
        || output_summary.at("records_written") != assigned
    )''',

    '''    const auto records_per_bundle =
        writer_options.layout == OutputLayout::PairedEnd
        ? std::uint64_t{2}
        : std::uint64_t{1};

    const auto written_records =
        assigned * records_per_bundle;

    if (
        output_summary.at("bundles_written") != assigned
        || output_summary.at("records_written") != written_records
    )'''
)


# ============================================================
# 12. Explicit accounting fields; preserve existing fields.
# ============================================================

replace(
    '''        {"physical_records", physical},

        {"assigned", assigned},

        {"written", assigned},''',

    '''        // Legacy fields count input/output molecular
        // bundles and remain available for compatibility.

        {"physical_records", physical},

        {"assigned", assigned},

        {"written", assigned},

        // Explicit platform-independent accounting.

        {"input_platform", manifest.platform},

        {"input_format", manifest.format},

        {"input_layout",
            config.at("input").at("layout")},

        {"output_layout",
            records_per_bundle == 2
            ? "paired_end"
            : "single_end"},

        {"output_format",
            output.at("format")},

        {"physical_bundles", physical},

        {"assigned_bundles", assigned},

        {"written_bundles", assigned},

        {"written_records", written_records},'''
)


path.write_text(text)

print("GENERALIZED_SERIAL_EXECUTION=PASS")
