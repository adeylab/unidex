from pathlib import Path

serial_path = Path("src/serial_execution.cpp")
main_path = Path("src/main.cpp")

serial = serial_path.read_text()
main = main_path.read_text()

marker = "// Optional Slack lifecycle notifications."

if marker in serial:
    print("SLACK_LIFECYCLE=ALREADY_APPLIED")
    raise SystemExit(0)


def replace(text, old, new):

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    return text.replace(old, new, 1)


serial = replace(
    serial,
    '#include "unidex/qc_collector.hpp"',
    '''#include "unidex/qc_collector.hpp"
#include "unidex/notifications.hpp"'''
)


# Start notification before the ordered consumer loop.

serial = replace(
    serial,
    '''    while (!limit || physical < limit) {''',
    '''    // Optional Slack lifecycle notifications.

    const auto slack_settings =
        config.value("slack", Json::object());

    const bool notify_progress =
        slack_settings.value("enabled", false)
        && slack_settings.value("notify_progress", false);

    const auto progress_minutes =
        slack_settings.value(
            "progress_interval_minutes",
            60
        );

    const auto progress_interval =
        std::chrono::minutes(
            std::max(1, progress_minutes)
        );

    std::string mode_names;

    for (const auto& context : contexts) {

        if (!mode_names.empty()) {
            mode_names += ", ";
        }

        mode_names += context->name;
    }

    unidex::notify_slack(
        resolved.installation_root,
        config,
        "start",
        "*UniDex started: " + resolved.name + "*"
        + "\\\\nModes: " + mode_names
        + "\\\\nInput groups: "
        + std::to_string(manifest.groups.size())
        + "\\\\nThreads: "
        + std::to_string(total_threads)
        + "\\\\nOutput: "
        + manifest.output_directory.string()
    );

    auto last_progress = Clock::now();

    while (!limit || physical < limit) {'''
)

# Check progress before any per-record early exits.
# Counts refer to completed records preceding the
# current record.

serial = replace(
    serial,
    '''        ++physical;

        input_qc.observe(input.bundle);''',
    '''        if (
            notify_progress
            && physical > 0
            && physical % 1024 == 0
        ) {

            const auto now = Clock::now();

            if (
                now - last_progress
                >= progress_interval
            ) {

                const double rate =
                    physical
                    ? 100.0 * assigned / physical
                    : 0.0;

                unidex::notify_slack(
                    resolved.installation_root,
                    config,
                    "progress",
                    "*UniDex progress: "
                    + resolved.name + "*"
                    + "\\\\nProcessed molecules: "
                    + std::to_string(physical)
                    + "\\\\nAssigned molecules: "
                    + std::to_string(assigned)
                    + "\\\\nAssignment percentage: "
                    + std::to_string(rate)
                    + "\\\\nEmitted molecules: "
                    + std::to_string(emitted)
                );

                last_progress = Clock::now();
            }
        }

        ++physical;

        input_qc.observe(input.bundle);'''
)


# Failure notification surrounds molecular execution,
# not post-publication reporting.

main = replace(
    main,
    '#include <spawn.h>',
    '''#include <spawn.h>
#include "unidex/notifications.hpp"'''
)

main = replace(
    main,
    '''                auto report =
                    unidex::execute_serial(
                        merged,
                        max_records_per_group
                    );''',
    '''                nlohmann::json report;

                try {

                    report =
                        unidex::execute_serial(
                            merged,
                            max_records_per_group
                        );

                } catch (...) {

                    if (!merged.modes.empty()) {

                        unidex::notify_slack(
                            merged.installation_root,
                            merged.modes.front().configuration,
                            "failure",
                            "*UniDex failed: "
                            + merged.name + "*"
                            + "\\\\nSee the execution log "
                              "for failure details."
                        );
                    }

                    throw;
                }'''
)

# Correct escaping in newly generated C++ strings.

serial = serial.replace(
    "\\" * 2 + "n",
    "\\" + "n"
)

main = main.replace(
    "\\" * 2 + "n",
    "\\" + "n"
)

serial_path.write_text(serial)
main_path.write_text(main)

print("SLACK_LIFECYCLE=PASS")
