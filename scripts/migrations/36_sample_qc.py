from pathlib import Path
import re

path = Path("src/serial_execution.cpp")
text = path.read_text()


def replace(old, new):

    global text

    if text.count(old) == 1:

        text = text.replace(old, new, 1)
        return

    # Allow differences in source whitespace,
    # while still requiring exactly one match.

    pattern = r"\s+".join(
        re.escape(token)
        for token in old.strip().split()
    )

    matches = list(re.finditer(pattern, text))

    assert len(matches) == 1, (
        "Unexpected source anchor",
        old,
        "Matches:", len(matches)
    )

    match = matches[0]

    leading = old[:len(old) - len(old.lstrip())]

    replacement = new.removeprefix(leading)

    text = (
        text[:match.start()]
        + replacement
        + text[match.end():]
    )


replace(
    "    ModeQc qc;",
    """    ModeQc qc;

    std::map<std::string, std::uint64_t>
        sample_counts;

    bool sample_counts_enabled = false;"""
)

replace(
    """        if (!ultima) {

            return;
        }""",
    """        sample_counts_enabled =
            mode.configuration
                .value("annotations", Json::object())
                .value("enabled", false)
            && mode.configuration
                .value("qc", Json::object())
                .value("enabled", true)
            && mode.configuration
                .value("qc", Json::object())
                .value("sample_counts", true);

        if (!ultima) {

            return;
        }"""
)

replace(
    "        context.qc.observe_emission(result);",
    """        context.qc.observe_emission(result);

        if (context.sample_counts_enabled) {

            ++context.sample_counts.at(
                assembled.sample
            );
        }""".replace(
        "++context.sample_counts.at(\n"
        "                assembled.sample\n"
        "            );",
        "++context.sample_counts[assembled.sample];"
    )
)

replace(
    """        molecular_qc["modes"][context->name] =
            context->qc.summary();""",
    """        auto detail = context->qc.summary();

        if (context->sample_counts_enabled) {

            std::uint64_t total = 0;

            for (
                const auto& [sample, count]
                : context->sample_counts
            ) {

                total += count;
            }

            if (total != context->emitted) {

                throw std::runtime_error(
                    "Sample count accounting mismatch"
                );
            }

            const auto found =
                context->sample_counts.find(
                    "unassigned"
                );

            const auto unassigned =
                found == context->sample_counts.end()
                ? std::uint64_t{0}
                : found->second;

            detail["sample_statistics"] = {

                {"enabled", true},

                {"population", "emitted_molecular_bundles"},

                {"total", total},

                {"assigned_to_sample",
                    total - unassigned},

                {"unassigned", unassigned},

                {"unassigned_fraction",
                    total
                    ? Json(double(unassigned) / total)
                    : Json(nullptr)},

                {"sample_counts",
                    context->sample_counts}
            };

        } else {

            detail["sample_statistics"] = {
                {"enabled", false}
            };
        }

        molecular_qc["modes"][context->name] =
            std::move(detail);"""
)

path.write_text(text)

print("SAMPLE_QC_INTEGRATION=PASS")
