from pathlib import Path

path = Path("src/serial_execution.cpp")
text = path.read_text()

marker = "// Generic alignment header metadata."

if marker in text:
    print("GENERIC_ALIGNMENT_METADATA=ALREADY_APPLIED")
    raise SystemExit(0)

old = """        contexts.push_back(
            std::make_unique<ModeContext>(
                resolved.name,
                selected,
                compiler_options,
                output_options,
                ultima
            )
        );"""

new = """        // Generic alignment header metadata.

        auto mode_output_options = output_options;

        if (alignment_input && !ultima) {

            std::set<std::string> declared_groups;

            for (const auto& group : preflight.at("groups")) {

                for (
                    const auto& rg
                    : group.at("header_read_groups")
                ) {

                    declared_groups.insert(
                        rg.get<std::string>()
                    );
                }
            }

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
                        "tag", std::string("")
                    ) == "RG"
                ) {

                    mode_output_options.metadata_values[role] =
                        declared_groups;
                }
            }
        }

        contexts.push_back(
            std::make_unique<ModeContext>(
                resolved.name,
                selected,
                compiler_options,
                mode_output_options,
                ultima
            )
        );"""

assert text.count(old) == 1

path.write_text(
    text.replace(old, new, 1)
)

print("GENERIC_ALIGNMENT_METADATA=PASS")
