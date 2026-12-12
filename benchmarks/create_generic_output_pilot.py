#!/usr/bin/env python3

from pathlib import Path

source = Path(
    "benchmarks/demultiplex_cram_pilot.cpp"
)

target = Path(
    "benchmarks/generic_output_cram_pilot.cpp"
)

text = source.read_text()

include = (
    '#include "unidex/output_assembler.hpp"\n'
)

if include not in text:

    text = include + text

# Replace the hardcoded counter state with
# the generic assembler and counter manager.

anchor = """        std::map<std::string, std::uint64_t>
            counters;"""

assert text.count(anchor) == 1

text = text.replace(

    anchor,

    """        OutputAssembler assembler(
            resolved.name,
            mode
        );

        OutputCounterManager counters;

        std::map<std::string, std::uint64_t>
            cell_counts;

        double assembly_seconds = 0;"""
)

# Replace the hardcoded record construction.

start = text.index(
    '            const auto& pcr ='
)

end = text.index(
    '            const auto write_start =',
    start
)

text = (

    text[:start]

    + """            const auto assembly_start =
                Clock::now();

            const auto assembled =
                assembler.assemble(
                    result, counters
                );

            if (assembled.bundle.second) {

                throw std::runtime_error(
                    "Single-end pilot received paired output"
                );
            }

            const auto& out =
                assembled.bundle.first;

            if (
                out.read_group
                != std::optional<std::string>(rg)
            ) {

                throw std::runtime_error(
                    "Unexpected output read group"
                );
            }

            const auto cell_name =
                join_output_values(
                    assembled.barcode_identity,
                    "|"
                );

            ++cell_counts[cell_name];

            assembly_seconds +=
                std::chrono::duration<double>(
                    Clock::now() - assembly_start
                ).count();

"""

    + text[end:]
)

text = text.replace(

    '{"unique_barcode_combinations", counters.size()}',

    '{"unique_barcode_combinations", cell_counts.size()}'
)

text = text.replace(

    '{"cell_read_counts", counters}',

    '{"cell_read_counts", cell_counts}'
)

anchor = (
    '{"assay_seconds", assay_seconds},'
)

assert text.count(anchor) == 1

text = text.replace(

    anchor,

    anchor + """

                {"assembly_seconds", assembly_seconds},
"""
)

text = text.replace(
    "Usage: demultiplex_cram_pilot ",
    "Usage: generic_output_cram_pilot "
)

assert "counters.size()" not in text

target.write_text(text)

print("GENERIC_OUTPUT_PILOT_CREATED=PASS")
