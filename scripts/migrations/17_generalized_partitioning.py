from pathlib import Path

serial_path = Path("src/serial_execution.cpp")
manager_path = Path("src/partition_manager.cpp")
tests_path = Path("tests/unit/test_partition_manager.cpp")

serial = serial_path.read_text()
manager = manager_path.read_text()
tests = tests_path.read_text()

marker = "// Generalized PCR partition retirement."

states = [
    marker in serial,
    'Reserved UniDex output filename' in manager,
    'Partition manager protects internal filenames' in tests
]

if all(states):
    print("GENERALIZED_PARTITIONING=ALREADY_APPLIED")
    raise SystemExit(0)

if any(states):
    raise RuntimeError(
        "Partially applied migration detected; inspect source"
    )


def replace(text, old, new):

    count = text.count(old)

    if count != 1:

        raise RuntimeError(
            f"Expected one source anchor, found {count}:\n"
            f"{old[:500]}"
        )

    return text.replace(old, new, 1)


# ============================================================
# 1. Remove platform-specific partition restrictions.
# ============================================================

serial = replace(
    serial,
    '''        && output.at("partition_by")
            == Json::array({"PCR"})
''',
    ""
)

serial = replace(
    serial,
    '''        && output.at("partition_by")
            == Json::array({"mode"})
''',
    ""
)

serial = replace(
    serial,
    '''            "expected Ultima single-end CRAM/PCR or "
            "Illumina paired-end FASTQ/mode"''',
    '''            "expected Ultima single-end CRAM or "
            "Illumina paired-end FASTQ input"'''
)


# ============================================================
# 2. Determine whether manifest-based retirement is safe.
# ============================================================

serial = replace(
    serial,
    '''    // Ultima PCR identity is known from the validated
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

    if (ultima) {''',

    '''    // Generalized PCR partition retirement.
    //
    // A partition can be retired early only if it is
    // scoped by a manifest-validated PCR identity.

    bool retire_by_pcr = false;

    if (ultima) {

        for (const auto& role : assembler.partition_roles()) {

            if (role != "PCR") {
                continue;
            }

            const auto& definition =
                mode.barcodes.at(role);

            const auto source =
                definition.configuration.value(
                    "source", Json::object()
                );

            if (
                source.is_object()
                && source.value(
                    "type", std::string("")
                ) == "alignment_tag"
                && source.value(
                    "tag", std::string("")
                ) == "RG"
                && source.value(
                    "validate_against_manifest", false
                )
            ) {

                retire_by_pcr = true;
            }
        }
    }

    std::map<std::string, std::size_t>
        last_group_by_pcr;

    std::map<std::string, std::set<PartitionIdentity>>
        partitions_by_pcr;

    std::map<PartitionIdentity, std::string>
        pcr_by_partition;

    if (retire_by_pcr) {'''
)


# ============================================================
# 3. Retire every partition associated with a completed PCR.
# ============================================================

serial = replace(
    serial,
    '''        if (!ultima) {
            return;
        }

        while (
            retirement_cursor < completed_before''',

    '''        if (!retire_by_pcr) {
            return;
        }

        while (
            retirement_cursor < completed_before'''
)

serial = replace(
    serial,
    '''                const auto found =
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
                        << '\\n';
                }''',

    '''                const auto found =
                    partitions_by_pcr.find(rg);

                // A valid PCR input may produce no
                // assigned output partitions.

                if (
                    found != partitions_by_pcr.end()
                ) {

                    const auto count =
                        found->second.size();

                    for (
                        const auto& identity :
                        found->second
                    ) {

                        partitions.retire(identity);
                    }

                    std::cerr
                        << "UniDex: retired "
                        << count
                        << " partition(s) for PCR "
                        << rg
                        << "; open output files="
                        << partitions.open_files()
                        << '\\n';
                }'''
)


# ============================================================
# 4. Allow one PCR identity to own multiple partitions.
# ============================================================

serial = replace(
    serial,
    '''        if (ultima) {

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

            const auto [pcr_it, pcr_inserted] =''',

    '''        if (retire_by_pcr) {

            // Verify the assay's PCR assignment against
            // the physical input's validated RG.

            const auto& pcr =
                result.barcodes.at("PCR");

            if (
                !pcr.metadata
                || pcr.matching_sequence != identifier
            ) {

                throw std::runtime_error(
                    "Partition PCR metadata disagrees "
                    "with physical input identity"
                );
            }

            partitions_by_pcr[identifier].insert(
                destination.identity
            );

            const auto [pcr_it, pcr_inserted] ='''
)


# ============================================================
# 5. Report partition strategy and retirement eligibility.
# ============================================================

serial = replace(
    serial,
    '''        {"partition_count",
            partitions.partition_count()},''',

    '''        {"partition_roles",
            assembler.partition_roles()},

        {"partition_retirement_policy",
            retire_by_pcr
            ? "manifest_pcr"
            : "finalize_only"},

        {"partition_count",
            partitions.partition_count()},'''
)


# ============================================================
# 6. Reserve the internal provenance filename namespace.
# ============================================================

manager = replace(
    manager,
    '''                path.filename()
                == "_unidex_output_manifest.json"''',

    '''                path.filename().string()
                    .starts_with("_unidex_")'''
)

manager = replace(
    manager,
    '''                    "Reserved output manifest filename"''',

    '''                    "Reserved UniDex output filename"'''
)


# ============================================================
# 7. Add regression coverage for internal filename protection.
# ============================================================

tests += r'''

TEST_CASE(
    "Partition manager protects internal filenames",
    "[partition_manager][publication]"
)
{
    for (const auto* name : {
        "_unidex_output_manifest.json",
        "_unidex_execution_summary.json",
        "_unidex_cell_counts.json",
        "_unidex_reserved.cram"
    }) {

        TempDirectory temp;

        const auto final = temp.path / "output";

        PartitionManager manager({final, 1});

        manager.register_mode(
            "test_mode",
            settings(OutputFormat::Cram)
        );

        auto dest = destination(
            final, "A", OutputFormat::Cram
        );

        dest.files = {final / name};

        CHECK_THROWS(
            manager.write(
                dest,
                make_bundle("A:1")
            )
        );

        CHECK(manager.failed());

        CHECK(manager.open_files() == 0);

        CHECK_FALSE(fs::exists(final));
    }
}
'''

# Write only after every source anchor has been checked.

serial_path.write_text(serial)
manager_path.write_text(manager)
tests_path.write_text(tests)

print("GENERALIZED_PARTITIONING=PASS")
