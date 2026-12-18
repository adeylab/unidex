from pathlib import Path

path = Path("src/serial_execution.cpp")

text = path.read_text()


def replace(old, new):

    global text

    assert text.count(old) == 1, old[:200]

    text = text.replace(old, new, 1)


# ============================================================
# Determine the last contributing physical input group
# ============================================================

anchor = """    OutputCounterManager counters;"""

addition = r'''    // Ultima PCR identity is known from the validated
    // input manifest before processing begins.
    //
    // Retirement uses actual routed partition identities,
    // not a reconstruction of the router's internal keys.

    std::map<std::string, std::size_t>
        last_group_by_pcr;

    std::map<std::string, PartitionIdentity>
        partition_by_pcr;

    std::map<PartitionIdentity, std::string>
        pcr_by_partition;

    for (
        std::size_t i = 0;
        i < manifest.groups.size();
        ++i
    ) {

        last_group_by_pcr[
            expected_rg(manifest.groups.at(i))
        ] = i;
    }

    std::size_t retirement_cursor = 0;

    auto retire_completed_groups =
        [&](std::size_t completed_before)
    {
        while (
            retirement_cursor < completed_before
        ) {

            const auto rg =
                expected_rg(
                    manifest.groups.at(
                        retirement_cursor
                    )
                );

            if (
                last_group_by_pcr.at(rg)
                == retirement_cursor
            ) {

                const auto found =
                    partition_by_pcr.find(rg);

                // A valid physical input may contain
                // no assigned sequencing records.

                if (
                    found != partition_by_pcr.end()
                ) {

                    partitions.retire(found->second);

                    std::cerr
                        << "UniDex: retired PCR partition "
                        << rg
                        << "; open output files="
                        << partitions.open_files()
                        << '\n';
                }
            }

            ++retirement_cursor;
        }
    };

'''

replace(anchor, addition + anchor)


# ============================================================
# Retire partitions before processing the next input group
# ============================================================

replace(
    """        ++physical;

        auto& stats =""",

    """        retire_completed_groups(
            input.input_group_index
        );

        ++physical;

        auto& stats ="""
)


# ============================================================
# Bind each verified PCR to its actual output partition
# ============================================================

replace(
    """        const auto destination =
            router.route(assembled);

        ++cell_counts[""",

    """        const auto destination =
            router.route(assembled);

        const auto [partition_it, partition_inserted] =
            partition_by_pcr.emplace(
                identifier,
                destination.identity
            );

        if (
            !partition_inserted
            && partition_it->second != destination.identity
        ) {

            throw std::runtime_error(
                "PCR identity maps to multiple output partitions"
            );
        }

        const auto [pcr_it, pcr_inserted] =
            pcr_by_partition.emplace(
                destination.identity,
                identifier
            );

        if (
            !pcr_inserted
            && pcr_it->second != identifier
        ) {

            throw std::runtime_error(
                "Multiple PCR identities map to one partition"
            );
        }

        ++cell_counts["""
)


# ============================================================
# Retire the final completed input groups
# ============================================================

anchor = """    // Distinguish complete physical inputs from"""

addition = """    // When all manifest groups have been traversed,
    // the remaining partitions can be retired.
    //
    // A global record limit may stop inside a group;
    // such remaining writers are closed by finalize().

    retire_completed_groups(
        reader.completed_groups()
    );

"""

replace(anchor, addition + anchor)


# ============================================================
# Add execution-level resource metrics
# ============================================================

replace(
    '''        {"partition_count",
            partitions.partition_count()},''',

    '''        {"partition_count",
            partitions.partition_count()},

        {"peak_open_output_files",
            partitions.peak_open_files()},

        {"retired_partition_count",
            partitions.retired_partition_count()},'''
)

path.write_text(text)

print("SERIAL_PARTITION_RETIREMENT_PATCH=PASS")
