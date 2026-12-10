#include "unidex/serial_execution.hpp"

#include "unidex/alignment_reader.hpp"
#include "unidex/assay_compiler.hpp"
#include "unidex/configuration_validation.hpp"
#include "unidex/input_discovery.hpp"
#include "unidex/input_preflight.hpp"
#include "unidex/manifest_reader.hpp"
#include "unidex/output_assembler.hpp"
#include "unidex/output_compiler.hpp"
#include "unidex/partition_manager.hpp"
#include "unidex/partition_router.hpp"

#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

namespace unidex {

namespace {

using Json = nlohmann::json;

using Clock = std::chrono::steady_clock;

namespace fs = std::filesystem;


double elapsed(Clock::time_point start)
{
    return std::chrono::duration<double>(
        Clock::now() - start
    ).count();
}


void write_json(
    const fs::path& path,
    const Json& document
)
{
    std::ofstream stream(path);

    stream.exceptions(
        std::ios::badbit | std::ios::failbit
    );

    stream << document.dump(2) << '\n';

    stream.close();
}


std::string expected_rg(
    const InputGroup& group
)
{
    const auto& metadata =
        group.ultima_metadata;

    if (
        !metadata.is_object()
        || !metadata.contains("observed_ultima_id")
        || !metadata.at("observed_ultima_id").is_string()
    ) {

        throw std::runtime_error(
            "Serial Ultima execution requires a resolved "
            "PCR identifier for input group " + group.id
        );
    }

    return metadata.at(
        "observed_ultima_id"
    ).get<std::string>();
}


void check_execution_scope(
    const ResolvedRun& run
)
{
    if (run.modes.size() != 1) {

        throw std::runtime_error(
            "Initial serial execution requires one mode"
        );
    }

    const auto& mode = run.modes.front();

    const auto& config = mode.configuration;

    const auto& input = config.at("input");

    const auto& output = config.at("output");

    const auto& processing =
        config.at("processing");

    const bool ultima =
        input.value("platform", std::string("")) == "ultima"
        && input.at("format") == "cram"
        && input.at("layout") == "single_end"
        && input.at("required_streams")
            == Json::array({"R1"})
        && output.at("format") == "cram"
        && config.at("output_reads").size() == 1
        && config.at("output_reads").contains("R1");

    const bool illumina =
        input.value("platform", std::string("")) == "illumina"
        && input.at("format") == "fastq"
        && input.at("layout") == "paired_end"
        && config.at("output_reads").size() == 2
        && config.at("output_reads").contains("R1")
        && config.at("output_reads").contains("R2")
        && (
            output.at("format") == "fastq"
            || output.at("format") == "bam"
            || output.at("format") == "cram"
        );

    if (!ultima && !illumina) {

        throw std::runtime_error(
            "Unsupported serial execution profile: "
            "expected Ultima single-end CRAM or "
            "Illumina paired-end FASTQ input"
        );
    }

    if (
        !output.value("write_assigned", true)
        || output.value("write_unassigned", false)
        || output.value("write_failed", false)
        || output.value("write_singletons", false)
    ) {

        throw std::runtime_error(
            "Serial execution currently supports "
            "assigned-only output"
        );
    }

    if (
        !output.value("atomic_publish", true)
        || !output.value("validate_output", true)
        || output.value("overwrite_existing", false)
    ) {

        throw std::runtime_error(
            "Serial execution requires validated, "
            "atomic, no-replace output publication"
        );
    }

    if (ultima) {

        const auto alignment =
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

    if (processing.at("threads") != 1) {

        throw std::runtime_error(
            "Initial serial execution requires "
            "--threads 1"
        );
    }

    if (
        !processing.value(
            "preserve_read_order", true
        )
    ) {

        throw std::runtime_error(
            "Serial execution requires preserve_read_order"
        );
    }

    if (
        config.contains("annotations")
        && config.at("annotations").value(
            "enabled", false
        )
    ) {

        throw std::runtime_error(
            "Execution-level sample annotations "
            "are not implemented yet"
        );
    }
}


} // anonymous namespace


Json execute_serial(
    const MergedRun& merged,
    std::uint64_t max_records_per_group
)
{
    const auto start = Clock::now();

    const auto resolved =
        resolve_configuration(merged);

    const auto validation =
        validate_configuration(resolved);

    if (!validation.passed()) {

        throw std::runtime_error(
            validation.summary().dump(2)
        );
    }

    check_execution_scope(resolved);

    const auto& mode =
        resolved.modes.front();

    const auto& config =
        mode.configuration;

    const auto& processing =
        config.at("processing");

    const auto& output =
        config.at("output");

    const auto limit =
        processing.value(
            "max_reads",
            std::uint64_t{0}
        );

    std::cerr
        << "UniDex: discovering input\n";

    const auto manifest =
        discover_input(merged);

    const bool ultima =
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

    if (fs::exists(manifest.output_directory)) {

        throw std::runtime_error(
            "Output directory already exists: "
            + manifest.output_directory.string()
        );
    }

    std::set<std::string> read_groups;

    std::map<std::string, std::string>
        rg_sequences;

    std::map<std::string, std::string>
        sequence_rgs;

    if (ultima) {

        for (const auto& group : manifest.groups) {

            const auto rg = expected_rg(group);

            const auto& metadata =
                group.ultima_metadata;

            if (
                !metadata.contains("sequence")
                || !metadata.at("sequence").is_string()
            ) {

                throw std::runtime_error(
                    "Unresolved PCR sequence for " + group.id
                );
            }

            const auto sequence =
                metadata.at("sequence").get<std::string>();

            if (rg.empty() || sequence.empty()) {

                throw std::runtime_error(
                    "Empty PCR identity for " + group.id
                );
            }

            const auto [it, inserted] =
                rg_sequences.emplace(rg, sequence);

            if (!inserted && it->second != sequence) {

                throw std::runtime_error(
                    "Conflicting PCR sequences for " + rg
                );
            }

            const auto [reverse, reverse_inserted] =
                sequence_rgs.emplace(sequence, rg);

            if (
                !reverse_inserted
                && reverse->second != rg
            ) {

                throw std::runtime_error(
                    "PCR sequence maps to multiple RGs"
                );
            }

            read_groups.insert(rg);
        }
    }

    std::cerr
        << "UniDex: preflight of "
        << manifest.groups.size()
        << " input groups\n";

    InputPreflightOptions preflight_options;

    preflight_options.workers = 1;

    preflight_options.records_per_group = 1000;

    const auto preflight =
        preflight_input(
            merged,
            manifest,
            preflight_options
        );

    if (
        !preflight.at("passed").get<bool>()
        || !preflight.at("all_groups_inspected")
            .get<bool>()
    ) {

        throw std::runtime_error(
            "Physical input preflight failed:\n"
            + preflight.dump(2)
        );
    }

    std::cerr
        << "UniDex: compiling assay and output settings\n";

    AssayCompilerOptions compiler_options;

    compiler_options.allowed_read_groups =
        read_groups;

    ExecutableAssay assay(
        compile_assay(
            mode,
            compiler_options
        )
    );

    OutputCompilerOptions output_options;

    output_options.writer_threads = 1;

    if (ultima) {

        output_options.metadata_values["PCR"] =
            read_groups;
    }

    const auto writer_options =
        compile_output_options(
            mode,
            output_options
        );

    OutputAssembler assembler(
        resolved.name,
        mode
    );

    PartitionRouter router(
        resolved.name,
        mode
    );

    PartitionManagerOptions partition_options;

    partition_options.output_directory =
        manifest.output_directory;

    partition_options.maximum_open_files =
        output.value(
            "max_open_files",
            std::size_t{128}
        );

    // Configure run-wide writer management.

    const auto management =
        output.value(
            "writer_management",
            Json::object()
        );

    const auto strategy =
        management.value(
            "strategy",
            std::string("direct")
        );

    if (strategy == "direct") {

        partition_options.writer_strategy =
            WriterManagementStrategy::Direct;

    } else if (strategy == "buffered_spool") {

        partition_options.writer_strategy =
            WriterManagementStrategy::BufferedSpool;

    } else {

        throw std::invalid_argument(
            "Unknown writer management strategy: "
            + strategy
        );
    }

    auto read_positive_integer =
        [&](const std::string& key,
            std::int64_t fallback,
            std::int64_t maximum)
    {
        const auto value =
            management.value(key, Json(fallback));

        if (!value.is_number_integer()) {

            throw std::invalid_argument(
                "Writer management requires an integer: "
                + key
            );
        }

        if (
            value < 1
            || value > maximum
        ) {

            throw std::invalid_argument(
                "Writer management value out of range: "
                + key
            );
        }

        return value.get<std::size_t>();
    };

    const auto memory_mb =
        read_positive_integer(
            "buffer_memory_mb", 128, 65536
        );

    const auto partition_kb =
        read_positive_integer(
            "partition_buffer_kb", 256, 67108864
        );

    partition_options.buffer_memory_bytes =
        memory_mb * 1024ULL * 1024ULL;

    partition_options.partition_buffer_bytes =
        partition_kb * 1024ULL;

    if (
        partition_options.partition_buffer_bytes
        > partition_options.buffer_memory_bytes
    ) {

        throw std::invalid_argument(
            "Partition buffer exceeds global writer buffer budget"
        );
    }

    PartitionManager partitions(
        partition_options
    );

    partitions.register_mode(
        mode.name,
        writer_options
    );

    std::cerr
        << "UniDex: publication backend: "
        << partitions.publication_backend_name()
        << '\n';

    std::cerr
        << "UniDex: staging directory: "
        << partitions.staging_directory()
        << '\n';

    // Preserve startup provenance before processing.

    write_json(
        partitions.staging_directory()
            / "_unidex_resolved_config.json",
        resolved.summary(true)
    );

    write_json(
        partitions.staging_directory()
            / "_unidex_input_manifest.json",
        manifest.summary()
    );

    write_json(
        partitions.staging_directory()
            / "_unidex_preflight.json",
        preflight
    );

    write_json(
        partitions.staging_directory()
            / "_unidex_compiled_assay.json",
        describe_compiled_assay(
            assay.definition()
        )
    );

    BundleReaderOptions reader_options;

    reader_options.alignment.threads = 1;

    ManifestReader reader(
        manifest,
        reader_options,
        max_records_per_group
    );

    // Generalized PCR partition retirement.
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

    if (retire_by_pcr) {

        for (
            std::size_t i = 0;
            i < manifest.groups.size();
            ++i
        ) {

            last_group_by_pcr[
                expected_rg(manifest.groups.at(i))
            ] = i;
        }
    }

    std::size_t retirement_cursor = 0;

    auto retire_completed_groups =
        [&](std::size_t completed_before)
    {
        if (!retire_by_pcr) {
            return;
        }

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
                        << '\n';
                }
            }

            ++retirement_cursor;
        }
    };

    OutputCounterManager counters;

    std::map<std::string, std::uint64_t>
        outcomes;

    std::map<
        BarcodeCombinationKey,
        std::uint64_t
    > cell_counts;

    std::vector<Json> group_statistics;

    for (const auto& group : manifest.groups) {

        group_statistics.push_back({

            {"id", group.id},

            {"physical_records", 0},

            {"assigned", 0},

            {"retained_bases", 0},

            {"outcomes", Json::object()}
        });
    }

    std::uint64_t physical = 0;

    std::uint64_t assigned = 0;

    std::uint64_t retained_bases = 0;

    double reading_seconds = 0;

    double assay_seconds = 0;

    double assembly_seconds = 0;

    double writing_seconds = 0;

    double validation_seconds = 0;

    auto increment =
        [](Json& document, const std::string& key)
    {

        document[key] =
            document.value(
                key,
                std::uint64_t{0}
            ) + 1;
    };

    const auto processing_start = Clock::now();

    ManifestBundle input;

    bool reached_eof = false;

    while (!limit || physical < limit) {

        const auto read_start = Clock::now();

        const bool available =
            reader.next(input);

        reading_seconds +=
            elapsed(read_start);

        if (!available) {

            reached_eof = true;

            break;
        }

        retire_completed_groups(
            input.input_group_index
        );

        ++physical;

        auto& stats =
            group_statistics.at(
                input.input_group_index
            );

        increment(stats, "physical_records");

        auto count_outcome =
            [&](const std::string& status)
        {

            ++outcomes[status];

            increment(
                stats["outcomes"],
                status
            );
        };

        std::string identifier;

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

        const auto assay_start = Clock::now();

        const auto result =
            assay.process(input.bundle);

        assay_seconds +=
            elapsed(assay_start);

        count_outcome(
            assay_status_name(result.status)
        );

        if (!result.assigned()) {

            continue;
        }

        const auto assembly_start =
            Clock::now();

        const auto assembled =
            assembler.assemble(
                result,
                counters
            );

        if (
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

        const auto destination =
            router.route(assembled);

        if (retire_by_pcr) {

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
        }

        ++cell_counts[
            assembled.barcode_identity
        ];

        assembly_seconds +=
            elapsed(assembly_start);

        const auto write_start = Clock::now();

        partitions.write(
            destination,
            assembled.bundle
        );

        writing_seconds +=
            elapsed(write_start);

        ++assigned;

        const auto bases =
            assembled.bundle.first.sequence.size()
            + (
                assembled.bundle.second
                ? assembled.bundle.second->sequence.size()
                : 0
            );

        retained_bases += bases;

        increment(stats, "assigned");

        stats["retained_bases"] =
            stats["retained_bases"]
                .get<std::uint64_t>() + bases;

        if (physical % 1000000 == 0) {

            std::cerr
                << "UniDex: "
                << physical
                << " physical records; "
                << assigned
                << " assigned\n";
        }
    }

    // When all manifest groups have been traversed,
    // the remaining partitions can be retired.
    //
    // A global record limit may stop inside a group;
    // such remaining writers are closed by finalize().

    retire_completed_groups(
        reader.completed_groups()
    );

    // Distinguish complete physical inputs from
    // inputs intentionally truncated for development.

    for (
        std::size_t i = 0;
        i < group_statistics.size();
        ++i
    ) {

        auto& stats = group_statistics.at(i);

        auto completion =
            reader.group_completion().at(i);

        if (completion == "reading") {

            completion = "global_limit_reached";
        }

        stats["completion"] = completion;

        const auto& metadata =
            manifest.groups.at(i).ultima_metadata;

        const auto vendor_count =
            metadata.is_object()
            ? metadata.value(
                "vendor_total_reads",
                Json(nullptr)
            )
            : Json(nullptr);

        stats["vendor_total_reads"] = vendor_count;

        stats["read_count_validation"] =
            "not_available";

        if (!vendor_count.is_null()) {

            if (completion == "eof") {

                if (
                    stats.at("physical_records")
                    != vendor_count
                ) {

                    throw std::runtime_error(
                        "Complete physical record count "
                        "disagrees with vendor metadata: "
                        + manifest.groups.at(i).id
                    );
                }

                stats["read_count_validation"] =
                    "exact_match";

            } else {

                if (
                    stats.at("physical_records")
                        .get<std::uint64_t>()
                    > vendor_count.get<std::uint64_t>()
                ) {

                    throw std::runtime_error(
                        "Processed record count exceeds "
                        "vendor metadata"
                    );
                }

                stats["read_count_validation"] =
                    "partial_input";
            }
        }
    }

    const auto close_start = Clock::now();

    partitions.finalize();

    writing_seconds +=
        elapsed(close_start);

    const double processing_seconds =
        elapsed(processing_start);

    std::uint64_t accounted = 0;

    for (const auto& [status, count] : outcomes) {

        (void)status;

        accounted += count;
    }

    if (accounted != physical) {

        throw std::runtime_error(
            "Execution outcome accounting mismatch"
        );
    }

    const auto output_summary =
        partitions.summary();

    const auto records_per_bundle =
        writer_options.layout == OutputLayout::PairedEnd
        ? std::uint64_t{2}
        : std::uint64_t{1};

    const auto written_records =
        assigned * records_per_bundle;

    if (
        output_summary.at("bundles_written") != assigned
        || output_summary.at("records_written") != written_records
    ) {

        throw std::runtime_error(
            "Execution output count mismatch"
        );
    }

    std::uint64_t cell_total = 0;

    Json cells = Json::array();

    for (const auto& [identity, count] : cell_counts) {

        cell_total += count;

        cells.push_back({

            {"identity", identity},

            {"reads", count}
        });
    }

    if (cell_total != assigned) {

        throw std::runtime_error(
            "Cell read-count accounting mismatch"
        );
    }

    std::cerr
        << "UniDex: validating staged outputs\n";

    const auto validation_start = Clock::now();

    partitions.validate_outputs();

    validation_seconds =
        elapsed(validation_start);

    Json report = {

        {"schema_version", 1},

        {"status", "validated"},

        {"run", resolved.name},

        {"mode", mode.name},

        {"execution_engine", "serial"},

        {"publication_backend",
            partitions.publication_backend_name()},

        {"threads", 1},

        {"max_reads", limit},

        {"max_records_per_group",
            max_records_per_group},

        {"development_record_limit",
            limit > 0 || max_records_per_group > 0},

        {"reached_input_eof",
            reached_eof && reader.capped_groups() == 0},

        {"traversed_all_input_groups", reached_eof},

        // Legacy fields count input/output molecular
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

        {"written_records", written_records},

        {"retained_bases", retained_bases},

        {"unique_barcode_combinations",
            cell_counts.size()},

        {"outcomes", outcomes},

        {"input_groups", group_statistics},

        {"completed_input_groups",
            reader.exhausted_groups()},

        {"capped_input_groups",
            reader.capped_groups()},

        {"traversed_input_groups",
            reader.completed_groups()},

        {"partition_roles",
            assembler.partition_roles()},

        {"partition_retirement_policy",
            retire_by_pcr
            ? "manifest_pcr"
            : "finalize_only"},

        {"partition_count",
            partitions.partition_count()},

        {"peak_open_output_files",
            partitions.peak_open_files()},

        {"retired_partition_count",
            partitions.retired_partition_count()},

        {"output_directory",
            manifest.output_directory.string()},

        {"timing", {

            {"reading_seconds", reading_seconds},

            {"assay_seconds", assay_seconds},

            {"assembly_seconds", assembly_seconds},

            {"writing_seconds", writing_seconds},

            {"processing_seconds", processing_seconds},

            {"output_validation_seconds",
                validation_seconds},

            {"total_seconds_before_publication",
                elapsed(start)},

            {"physical_reads_per_second",
                processing_seconds > 0
                ? physical / processing_seconds
                : 0.0}
        }}
    };

    write_json(
        partitions.staging_directory()
            / "_unidex_cell_counts.json",
        cells
    );

    report["status"] = "complete";

    report["published"] = true;

    report["publication_condition"] =
        "Complete only with a validated, published output manifest";

    write_json(
        partitions.staging_directory()
            / "_unidex_execution_summary.json",
        report
    );

    std::cerr
        << "UniDex: publishing validated output\n";

    try {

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
    }

    return report;
}

} // namespace unidex
