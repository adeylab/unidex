from pathlib import Path

path = Path(
    "include/unidex/molecular_qualification.hpp"
)

text = path.read_text()

anchor = '''            ++tested;

            const auto result =
                assay.process(bundle);'''

replacement = '''            ++tested;

            const auto result =
                assay.process(bundle);

            auto diagnostic = [&](
                const std::string& reason
            ) {

                Json detail = {

                    {"scenario", scenario},

                    {"trial", trial},

                    {"reason", reason},

                    {"status",
                        assay_status_name(result.status)},

                    {"expected_barcodes",
                        expected_barcodes},

                    {"expected_outputs",
                        expected_outputs},

                    {"actual_outputs",
                        Json::object()},

                    {"input_sequences",
                        Json::object()},

                    {"actual_barcodes",
                        Json::object()},

                    {"parsed_components",
                        Json::object()},

                    {"trimming",
                        Json::object()}
                };

                for (
                    const auto& [name, record]
                    : bundle.streams
                ) {

                    detail["input_sequences"][name] =
                        record.sequence;
                }

                for (
                    const auto& [name, record]
                    : result.output_reads
                ) {

                    detail["actual_outputs"][name] =
                        record.sequence;
                }

                for (
                    const auto& [role, barcode]
                    : result.barcodes
                ) {

                    detail["actual_barcodes"][role] = {

                        {"matching_sequence",
                            barcode.matching_sequence},

                        {"observed_sequence",
                            barcode.observed_sequence},

                        {"distance",
                            barcode.distance}
                    };
                }

                for (
                    const auto& [stream, parsed]
                    : result.stream_results
                ) {

                    auto components = Json::array();

                    for (
                        const auto& component
                        : parsed.components
                    ) {

                        components.push_back({

                            {"id", component.id},

                            {"begin", component.begin},

                            {"end", component.end},

                            {"distance", component.distance}
                        });
                    }

                    detail["parsed_components"][stream] =
                        std::move(components);
                }

                for (
                    const auto& [name, trimmed]
                    : result.trim_results
                ) {

                    auto events = Json::array();

                    for (
                        const auto& event
                        : trimmed.events
                    ) {

                        events.push_back({

                            {"bases_removed",
                                event.bases_removed()}
                        });
                    }

                    detail["trimming"][name] = {

                        {"status",
                            trim_status_name(trimmed.status)},

                        {"total_bases_removed",
                            trimmed.bases_removed()},

                        {"events", events}
                    };
                }

                return detail;
            };'''

assert text.count(anchor) == 1

text = text.replace(
    anchor, replacement, 1
)

anchor = '''                ++rejected;

                continue;'''

replacement = '''                ++rejected;

                if (examples.size() < 100) {

                    examples.push_back(
                        diagnostic("molecule rejected")
                    );
                }

                continue;'''

assert text.count(anchor) == 1

text = text.replace(
    anchor, replacement, 1
)

anchor = '''                ++incorrect_barcode;

                continue;'''

replacement = '''                ++incorrect_barcode;

                if (examples.size() < 100) {

                    examples.push_back(
                        diagnostic(
                            "incorrect barcode identity"
                        )
                    );
                }

                continue;'''

assert text.count(anchor) == 1

text = text.replace(
    anchor, replacement, 1
)

start = text.index(
    "                if (examples.size() < 20)"
)

end = text.index(
    "\n                continue;",
    start
)

text = (
    text[:start]
    + '''                if (examples.size() < 100) {

                    examples.push_back(
                        diagnostic(
                            "unexpected retained insert"
                        )
                    );
                }
'''
    + text[end:]
)

path.write_text(text)

print("QUALIFICATION_DIAGNOSTICS=PASS")
