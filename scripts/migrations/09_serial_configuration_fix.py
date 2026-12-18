from pathlib import Path

path = Path("src/serial_execution.cpp")
text = path.read_text()


def replace(old, new):

    global text

    assert text.count(old) == 1, old[:200]

    text = text.replace(old, new, 1)


# Correct configuration field names.

replace(
    '"preserve_order"',
    '"preserve_read_order"'
)

replace(
    'Serial execution requires preserve_order',
    'Serial execution requires preserve_read_order'
)

replace(
    '"validate_outputs"',
    '"validate_output"'
)

replace(
    '"overwrite"',
    '"overwrite_existing"'
)


# Reject unsupported physical input policies.

anchor = """    if (processing.at("threads") != 1) {"""

addition = """    const auto alignment =
        input.value("alignment", Json::object());

    if (
        !alignment.value("require_unaligned", true)
        || alignment.value("include_secondary", false)
        || alignment.value("include_supplementary", false)
        || (
            alignment.contains("reference")
            && !alignment.at("reference").is_null()
        )
    ) {

        throw std::runtime_error(
            "Serial execution requires reference-free, "
            "unaligned primary input records"
        );
    }

    if (
        input.value(
            "wait_for_input", Json::object()
        ).value("enabled", false)
    ) {

        throw std::runtime_error(
            "Delayed input execution is not implemented"
        );
    }

    const auto input_validation =
        input.value("validation", Json::object());

    if (
        !input_validation.value("check_read_names", true)
        || !input_validation.value(
            "check_sequence_quality_lengths", true
        )
        || !input_validation.value(
            "check_stream_synchronization", true
        )
        || input_validation.value(
            "on_invalid_record", std::string("error")
        ) != "error"
        || input_validation.value(
            "on_unsynchronized_reads", std::string("error")
        ) != "error"
    ) {

        throw std::runtime_error(
            "Unsupported serial input validation policy"
        );
    }

    for (
        const auto* field :
        {"input_threads", "processing_threads", "output_threads"}
    ) {

        if (
            processing.contains(field)
            && !processing.at(field).is_null()
            && processing.at(field) != 1
        ) {

            throw std::runtime_error(
                std::string("Unsupported serial thread setting: ")
                + field
            );
        }
    }

"""

replace(anchor, addition + anchor)


# Remove unnecessary per-record map lookup.

replace(
    """        const auto& rg =
            rg_sequences.at(
                expected_rg(group)
            );

        (void)rg;

""",
    ""
)


# Prepare completion metadata before atomic publication.
# Staged reports explicitly identify their publication
# condition in case the final directory rename fails.

replace(
    """    write_json(
        partitions.staging_directory()
            / "_unidex_execution_summary.json",
        report
    );""",

    """    report["status"] = "complete";

    report["published"] = true;

    report["publication_condition"] =
        "Complete only when present in final output directory";

    write_json(
        partitions.staging_directory()
            / "_unidex_execution_summary.json",
        report
    );"""
)

replace(
    """    partitions.publish();

    report["status"] = "complete";

    report["published"] = true;""",

    """    try {

        partitions.publish();

    } catch (...) {

        report["status"] = "publication_failed";

        report["published"] = false;

        try {

            write_json(
                partitions.staging_directory()
                    / "_unidex_execution_summary.json",
                report
            );

        } catch (...) {
        }

        throw;
    }"""
)

path.write_text(text)

print("SERIAL_CONFIGURATION_FIX=PASS")
