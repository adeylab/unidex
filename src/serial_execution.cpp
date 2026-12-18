#include "unidex/serial_execution.hpp"
#include "unidex/barcode_assessment.hpp"
#include "unidex/ordered_pipeline.hpp"
#include "unidex/relaxed_batch_pipeline.hpp"
#include "unidex/persistent_chunk_pipeline.hpp"
#include "unidex/p08_counter_bank.hpp"
#include "unidex/p08_cell_reduce.hpp"
#include "unidex/p08_transition_cache.hpp"
#include "unidex/p08_dense_plan.hpp"
#include "unidex/fastq_format.hpp"
#include <htslib/thread_pool.h>
#include "unidex/parallel_fastq_emitter.hpp"
#include "unidex/qc_collector.hpp"
#include "unidex/notifications.hpp"
#include "unidex/read_architecture.hpp"
#include <atomic>
#include <cstdlib>
#include <limits>
#include <optional>

#include <algorithm>
#include <memory>
#include <utility>
#include <vector>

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
#include <iterator>
#include <set>
#include <stdexcept>
#include <string>

namespace unidex {

namespace {

using Json = nlohmann::json;

using Clock = std::chrono::steady_clock;

namespace fs = std::filesystem;

// P08J: development-only scheduling override.
// Unset preserves the existing allocation.
// Overrides may only reduce the default allocation.
std::size_t p08j_reduced_allocation(
    const char* name,
    std::size_t fallback
)
{
    const char* raw = std::getenv(name);

    if (!raw) return fallback;

    const std::string value(raw);

    if (value.empty() ||
        value.find_first_not_of("0123456789")
            != std::string::npos)
    {
        throw std::runtime_error(
            std::string("Invalid P08J allocation: ") + name
        );
    }

    const auto parsed = std::stoull(value);

    if (parsed == 0 || parsed > fallback)
    {
        throw std::runtime_error(
            std::string("P08J allocation outside permitted range: ")
            + name + "=" + value
            + "; maximum=" + std::to_string(fallback)
        );
    }

    return static_cast<std::size_t>(parsed);
}





// P11E development-only explicit execution allocation.
bool p11_explicit_allocation_requested()
{
    return std::getenv("UNIDEX_P11_READER_TEAMS")
        || std::getenv("UNIDEX_P11_INPUT_CODEC_WORKERS")
        || std::getenv("UNIDEX_P11_APPLICATION_WORKERS")
        || std::getenv("UNIDEX_P11_WRITER_THREADS");
}

std::size_t p11_explicit_allocation_value(
    const char* name,
    std::size_t minimum,
    std::size_t maximum
)
{
    const char* raw = std::getenv(name);

    if (!raw)
        throw std::runtime_error(
            std::string("Missing P11 allocation control: ") + name
        );

    const std::string value(raw);

    if (value.empty()
        || value.find_first_not_of("0123456789")
            != std::string::npos)
        throw std::runtime_error(
            std::string("Invalid P11 allocation: ") + name
        );

    const auto parsed = std::stoull(value);

    if (parsed < minimum || parsed > maximum)
        throw std::runtime_error(
            std::string("P11 allocation outside permitted range: ")
            + name
        );

    return static_cast<std::size_t>(parsed);
}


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


// Resolve physical PCR well labels to the actual run-specific RG. No
// registry-provided expected identifier is used to label molecules.
void reconcile_tier_pcr_annotations(ResolvedMode& mode, const InputManifest& manifest)
{
    if (mode.tier_pcr_annotations.empty()) return;
    if (manifest.platform != "ultima")
        throw std::runtime_error("Physical PCR annotations require an Ultima input manifest");
    for (const auto& [role, physical] : mode.tier_pcr_annotations) {
        auto& lookup = mode.tier_annotations.at(role);
        for (const auto& group : manifest.groups) {
            const auto& metadata = group.ultima_metadata;
            const auto sequence = normalize_sequence(metadata.at("sequence").get<std::string>());
            const auto found = physical.find(sequence);
            if (found == physical.end()) continue;
            const auto& annotation = found->second;
            if (!metadata.contains("index_set") || metadata.at("index_set") != annotation.source ||
                !metadata.contains("well") || metadata.at("well") != annotation.well) {
                throw std::runtime_error("Cannot uniquely reconcile annotated PCR well " +
                    annotation.source + "/" + annotation.well + " in input group " + group.id);
            }
            const auto observed = expected_rg(group);
            const auto [it, inserted] = lookup.emplace(observed, annotation.sample);
            if (!inserted && it->second != annotation.sample)
                throw std::runtime_error("Conflicting tier annotation for observed RG: " + role + "/" + observed);
        }
    }
}

void check_mode_execution_scope(
    const ResolvedMode& mode
)
{

    const auto& config = mode.configuration;

    const auto& input = config.at("input");

    const auto& output = config.at("output");

    const auto& processing =
        config.at("processing");


    // Physical format and assay output are independent.

    const auto format =
        input.at("format").get<std::string>();

    const bool alignment_input =
        format == "bam" || format == "cram";

    if (format != "fastq" && !alignment_input) {

        throw std::runtime_error(
            "Unsupported physical input format: "
            + format
        );
    }

    const auto layout =
        input.at("layout").get<std::string>();

    if (
        layout != "single_end"
        && layout != "paired_end"
    ) {

        throw std::runtime_error(
            "Unsupported physical input layout"
        );
    }

    if (
        alignment_input
        && (
            layout != "single_end"
            || input.at("required_streams").size() != 1
        )
    ) {

        throw std::runtime_error(
            "Paired or multiple-stream alignment input "
            "requires a future physical reader extension"
        );
    }

    if (
        output.at("format") != "fastq"
        && output.at("format") != "bam"
        && output.at("format") != "cram"
    ) {

        throw std::runtime_error(
            "Unsupported output format"
        );
    }

    // The existing assembler independently validates
    // configured output reads and their output layout.

    if (
        input.contains("reverse_complement_streams")
        && !input.at("reverse_complement_streams").empty()
    ) {

        throw std::runtime_error(
            "Physical stream reverse complementation "
            "is not implemented in this execution engine"
        );
    }

    if (input.contains("streams")) {

        for (
            const auto& [name, source]
            : input.at("streams").items()
        ) {

            if (source.is_object()) {

                const auto type =
                    source.value(
                        "source", std::string("")
                    );

                if (
                    type != (
                        alignment_input
                        ? "alignment_sequence"
                        : "fastq"
                    )
                ) {

                    throw std::runtime_error(
                        "Unsupported physical stream source: "
                        + name + "/" + type
                    );
                }

            } else {

                throw std::runtime_error(
                    "Explicit physical paths must be "
                    "provided through input.manifest"
                );
            }
        }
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

    if (alignment_input) {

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

    const auto threads =
        processing.at("threads")
            .get<std::size_t>();

    if (!threads) {

        throw std::runtime_error(
            "Execution requires a positive thread budget"
        );
    }

    // Explicit independent stage allocation is deferred.
    // Do not silently ignore such settings.

    if (threads > 1) {

        for (const auto* field : {

            "input_threads",
            "processing_threads",
            "output_threads"

        }) {

            if (
                processing.contains(field)
                && !processing.at(field).is_null()
            ) {

                throw std::runtime_error(
                    std::string(
                        "Explicit stage thread allocation "
                        "is not supported by the initial "
                        "parallel engine: "
                    ) + field
                );
            }
        }
    }

    // Both ordered and relaxed execution are supported.
    // The configured ordering policy selects the pathway.

}


void check_execution_scope(
    const ResolvedRun& run
)
{
    if (run.modes.empty()) {

        throw std::runtime_error(
            "No executable assay modes"
        );
    }

    const auto& first =
        run.modes.front().configuration;

    for (const auto& mode : run.modes) {

        check_mode_execution_scope(mode);

        const auto& cfg = mode.configuration;

        // Physical stream requirements can differ.
        // Discovery constructs their union.

        auto input = cfg.at("input");

        auto baseline = first.at("input");

        input.erase("required_streams");
        baseline.erase("required_streams");

        if (input != baseline) {

            throw std::runtime_error(
                "Incompatible shared input settings in "
                + mode.name
            );
        }

        if (
            cfg.at("processing")
            != first.at("processing")
        ) {

            throw std::runtime_error(
                "Incompatible shared processing settings"
            );
        }

        for (const auto* key : {
            "directory",
            "max_open_files",
            "writer_management"
        }) {

            if (
                cfg.at("output").value(
                    key, Json(nullptr)
                )
                != first.at("output").value(
                    key, Json(nullptr)
                )
            ) {

                throw std::runtime_error(
                    std::string(
                        "Incompatible shared output setting: "
                    ) + key
                );
            }
        }
    }
}


// Multimode execution contexts.

struct ModeContext {

    std::string name;

    ExecutableAssay assay;

    OutputAssembler assembler;

    PartitionRouter router;

    UnifiedOutputOptions writer_options;

    ModeQc qc;

    std::map<std::string, std::uint64_t>
        sample_counts;

    bool sample_counts_enabled = false;

    bool tier_counts_enabled = false;
    std::map<std::string, std::map<std::string, std::uint64_t>> tier_counts;
    using LabelPair = std::pair<std::string, std::string>;
    std::map<LabelPair, std::map<LabelPair, std::uint64_t>> tier_pair_counts;

    bool retire_by_pcr = false;

    std::uint64_t matched = 0;

    std::uint64_t emitted = 0;

    std::uint64_t written_records = 0;

    std::uint64_t retained_bases = 0;

    std::map<std::string, std::uint64_t>
        outcomes;

    std::map<
        BarcodeCombinationKey,
        std::uint64_t
    > cell_counts;

    ModeContext(
        const std::string& run,
        const ResolvedMode& mode,
        const AssayCompilerOptions& compiler,
        const OutputCompilerOptions& output,
        bool ultima
    )
        : name(mode.name),
          assay(compile_assay(mode, compiler)),
          assembler(run, mode),
          router(run, mode),
          writer_options(
              compile_output_options(mode, output)
          ),
          qc(
              mode.configuration.value(
                  "qc", Json::object()
              )
          )
    {
        sample_counts_enabled =
            mode.tier_annotations.empty()
            && mode.configuration
                .value("annotations", Json::object())
                .value("enabled", false)
            && mode.configuration
                .value("qc", Json::object())
                .value("enabled", true)
            && mode.configuration
                .value("qc", Json::object())
                .value("sample_counts", true);
        tier_counts_enabled = !mode.tier_annotations.empty()
            && mode.configuration.value("qc", Json::object()).value("enabled", true)
            && mode.configuration.value("qc", Json::object()).value("sample_counts", true);
        if (tier_counts_enabled) {
            for (const auto& [role, definitions] : mode.configuration.at("annotations").at("tiers").items()) {
                auto& counts = tier_counts[role];
                counts["unassigned"] = 0;
                for (const auto& [sample, selectors] : definitions.items()) {
                    (void)selectors;
                    counts[sample] = 0;
                }
            }
            for (auto first = tier_counts.begin(); first != tier_counts.end(); ++first) {
                for (auto second = std::next(first); second != tier_counts.end(); ++second)
                    tier_pair_counts[{first->first, second->first}];
            }
        }

        if (!ultima) {

            return;
        }

        for (const auto& role :
            assembler.partition_roles()
        ) {

            if (role != "PCR") {
                continue;
            }

            const auto source =
                mode.barcodes.at(role)
                    .configuration.value(
                        "source", Json::object()
                    );

            retire_by_pcr =
                source.value(
                    "type", std::string("")
                ) == "alignment_tag"

                && source.value(
                    "tag", std::string("")
                ) == "RG"

                && source.value(
                    "validate_against_manifest", false
                );
        }
    }
};


} // anonymous namespace


Json execute_serial(
    const MergedRun& merged,
    std::uint64_t max_records_per_group,
    const std::optional<ExecutionAllocation>&
        execution_allocation,
    const std::vector<std::string>& calibration_groups,
    const Json& calibration_report,
    ProgressReporter* progress
)
{
    const auto start = Clock::now();

    Json p08j_timing = Json::object();

    double p08j_pipeline_setup_seconds = 0.0;
    double p08j_pipeline_seconds = 0.0;

    auto resolved =
        resolve_configuration(merged);

    const auto validation =
        validate_configuration(resolved);

    if (!validation.passed()) {

        throw std::runtime_error(
            validation.summary().dump(2)
        );
    }

    check_execution_scope(resolved);

    const auto barcode_assessment =
        assess_run_barcodes(resolved);

    for (const auto& warning :
        barcode_assessment.at("warnings")
    ) {

        std::cerr
            << "UniDex WARNING: "
            << warning.get<std::string>()
            << '\n';
    }

    const auto& mode =
        resolved.modes.front();

    const auto& config =
        mode.configuration;

    const auto& processing =
        config.at("processing");

    const auto& output =
        config.at("output");

    const auto total_threads =
        processing.at("threads")
            .get<std::size_t>();

    const auto batch_size =
        processing.value(
            "batch_size",
            std::size_t{10000}
        );

    if (!batch_size) {

        throw std::invalid_argument(
            "Processing batch_size must be positive"
        );
    }

    const auto limit =
        processing.value(
            "max_reads",
            std::uint64_t{0}
        );

    std::cerr
        << "UniDex: discovering input\n";

    auto manifest = discover_input(merged);
    const bool calibration_sample = !calibration_groups.empty();
    if (calibration_sample && (!execution_allocation || !max_records_per_group))
        throw std::logic_error("Calibration requires typed allocation and bounded sample");

    const bool ultima =
        ultima_pcr_enabled(config.at("input"))
        && manifest.format == "cram";

    const bool alignment_input =
        manifest.format == "bam"
        || manifest.format == "cram";

    if (
        (manifest.format != "fastq" && !alignment_input)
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

    for (auto& selected : resolved.modes) {
        reconcile_tier_pcr_annotations(selected, manifest);
    }

    if (calibration_sample) {
        const std::set<std::string> wanted(calibration_groups.begin(), calibration_groups.end());
        manifest.groups.erase(std::remove_if(manifest.groups.begin(), manifest.groups.end(),
            [&](const auto& g) { return !wanted.count(g.id); }), manifest.groups.end());
        if (manifest.groups.size() != wanted.size() || wanted.size() != calibration_groups.size())
            throw std::runtime_error("Calibration input group selection mismatch");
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

    if (alignment_input && !ultima) {

        for (const auto& selected : resolved.modes) {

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
                        "validate_against_manifest", false
                    )
                ) {

                    throw std::runtime_error(
                        "Generic RG manifest validation "
                        "is not yet supported: " + role
                    );
                }
            }
        }
    }

    AssayCompilerOptions compiler_options;

    compiler_options.allowed_read_groups =
        read_groups;

    OutputCompilerOptions output_options;

    output_options.writer_threads = 1;

    if (ultima) {
        for (const auto& selected : resolved.modes) {
            for (const auto& [role, barcode] : selected.barcodes) {
                const auto source = barcode.configuration.value("source", Json::object());
                if (source.value("type", std::string()) == "alignment_tag" &&
                    source.value("tag", std::string()) == "RG")
                    output_options.metadata_values[role] = read_groups;
            }
        }
    }

    std::vector<std::unique_ptr<ModeContext>> contexts;

    for (const auto& selected : resolved.modes) {

        // Generic alignment header metadata.

        auto mode_output_options = output_options;
        if (alignment_input && parse_alignment_tag_retention(
                selected.configuration.at("output")).includes("RG")) {
            for (const auto& group : preflight.at("groups"))
                for (const auto& rg : group.at("header_read_groups"))
                    mode_output_options.input_read_groups.insert(rg.get<std::string>());
        }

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
        );
    }

    const bool multimode = contexts.size() > 1;

    const auto assignment_policy =
        processing.value(
            "mode_assignment", std::string("all")
        );

    const auto& assembler =
        contexts.front()->assembler;

    const auto& writer_options =
        contexts.front()->writer_options;

    const bool relaxed_order =
        !processing.value(
            "preserve_read_order", true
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

    // Shared codec allocation is derived from the
    // authoritative configured total thread budget.

    const bool shared_cram_input =
        manifest.format == "cram";

    const bool shared_cram_output =
        std::any_of(
            contexts.begin(),
            contexts.end(),
            [](const auto& context) {

                return context->writer_options.format
                    == OutputFormat::Cram;
            }
        );

    const bool use_shared_cram_codecs =
        !processing.value(
            "preserve_read_order", true
        )
        && total_threads >= 4
        && (
            shared_cram_input
            || shared_cram_output
        );

    const bool single_destination_cram =
        contexts.size() == 1
        && shared_cram_output
        && manifest.groups.size() == 1
        && contexts.front()->assembler.partition_roles().empty();
    const bool partitioned_cram =
        std::all_of(contexts.begin(), contexts.end(), [](const auto& context) {
            return context->writer_options.format == OutputFormat::Cram
                && !context->assembler.partition_roles().empty();
        });

    // Provisional output allocation, subject to master preflight calibration.
    // Keep the prior cap for CRAM input-only and multi-destination workloads.
    const std::size_t codec_workers =
        use_shared_cram_codecs
        ? std::min<std::size_t>(
            single_destination_cram ? 16 : 8,
            total_threads / 4
        )
        : 0;

    // A generous but bounded per-handle codec queue.
    // This is not a separate thread allocation.
    constexpr int shared_codec_queue_size = 16;

    std::shared_ptr<hts_tpool> shared_codec_pool;

    if (codec_workers) {

        auto* pool = hts_tpool_init(
            static_cast<int>(codec_workers)
        );

        if (!pool) {

            throw std::runtime_error(
                "Cannot allocate shared CRAM codec pool"
            );
        }

        shared_codec_pool =
            std::shared_ptr<hts_tpool>(
                pool,
                hts_tpool_destroy
            );

        // Set writer options before registering them
        // with the transactional partition manager.

        for (auto& context : contexts) {

            if (
                context->writer_options.format
                == OutputFormat::Cram
            ) {

                auto& options =
                    context->writer_options.alignment;

                options.threads = 1;

                options.codec_pool =
                    shared_codec_pool;

                options.codec_queue_size =
                    shared_codec_queue_size;
            }
        }
    }

    if (shared_cram_output && codec_workers) {
        // The codec pool remains live while application workers have drained.
        // Reserve a coordinator and cap independent closes by available budget.
        partition_options.cram_finalize_workers = std::max<std::size_t>(
            1, std::min<std::size_t>({8, total_threads - codec_workers - 1,
                                    partition_options.maximum_open_files}));
    }

    PartitionManager partitions(
        partition_options
    );

    for (const auto& context : contexts) {

        partitions.register_mode(
            context->name,
            context->writer_options
        );
    }

    std::cerr
        << "UniDex: publication backend: "
        << partitions.publication_backend_name()
        << '\n';

    std::cerr
        << "UniDex: staging directory: "
        << partitions.staging_directory()
        << '\n';

    // Preserve startup provenance before processing.

    const auto supplied_configuration =
        load_json_file(merged.source_file);

    // Retain submitted Excel workbooks alongside the two JSON archives.
    if (supplied_configuration.contains("_comment_aggregation")) {
        const auto& aggregation = supplied_configuration.at("_comment_aggregation");
        if (aggregation.contains("source_files")) {
            std::vector<fs::path> workbooks;
            for (const auto& value : aggregation.at("source_files")) {
                const fs::path source = value.get<std::string>();
                if (source.extension() == ".xlsx" || source.extension() == ".XLSX") {
                    workbooks.push_back(source);
                }
            }
            for (std::size_t i = 0; i < workbooks.size(); ++i) {
                const auto filename = workbooks.size() == 1
                    ? std::string("_unidex_run_config.xlsx")
                    : std::string("_unidex_run_config.") + std::to_string(i + 1) + ".xlsx";
                fs::copy_file(workbooks[i], partitions.staging_directory() / filename);
            }
        }
    }

    auto archived_run_configuration =
        supplied_configuration;

    if (
        supplied_configuration.contains(
            "_comment_user_run_config"
        )
    ) {

        archived_run_configuration =
            supplied_configuration.at(
                "_comment_user_run_config"
            );

    }

    write_json(
        partitions.staging_directory()
            / "_unidex_run_config.json",
        archived_run_configuration
    );

    write_json(
        partitions.staging_directory()
            / "_unidex_resolved_config.json",
        resolved.summary(true)
    );

    write_json(
        partitions.staging_directory()
            / "_unidex_barcode_assessment.json",
        barcode_assessment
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

    Json compiled_assays = Json::object();

    for (const auto& context : contexts) {

        compiled_assays[context->name] =
            describe_compiled_assay(
                context->assay.definition()
            );
    }

    write_json(
        partitions.staging_directory()
            / "_unidex_compiled_assay.json",
        multimode
        ? compiled_assays
        : compiled_assays.at(mode.name)
    );

    write_json(
        partitions.staging_directory()
            / "_unidex_architecture.json",
        describe_architecture(resolved)
    );

    BundleReaderOptions reader_options;

    reader_options.alignment.threads = 1;
    if (alignment_input)
        for (const auto& selected : resolved.modes)
            reader_options.alignment.retain_input_tags.merge(
                parse_alignment_tag_retention(selected.configuration.at("output")));

    if (shared_cram_input && shared_codec_pool) {

        reader_options.alignment.codec_pool =
            shared_codec_pool;

        reader_options.alignment.codec_queue_size =
            shared_codec_queue_size;
    }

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

    for (const auto& context : contexts) {

        retire_by_pcr |= context->retire_by_pcr;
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
        if (!retire_by_pcr || relaxed_order) {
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

    RunInputQc input_qc(
        config.value("qc", Json::object())
    );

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

    std::uint64_t emitted = 0;

    std::uint64_t written_records_total = 0;

    std::uint64_t retained_bases = 0;

    std::uint64_t matched_none = 0;

    std::uint64_t matched_one = 0;

    std::uint64_t matched_multiple = 0;

    std::uint64_t policy_rejected = 0;

    std::vector<std::vector<std::uint64_t>>
        overlap(
            contexts.size(),
            std::vector<std::uint64_t>(
                contexts.size(), 0
            )
        );

    double reading_seconds = 0;

    double assay_seconds = 0;

    double assembly_seconds = 0;

    double writing_seconds = 0;

    double validation_seconds = 0;

    ParallelFastqEmitterStatistics relaxed_fastq_statistics;

    std::size_t relaxed_fastq_target_bytes = 0;

    std::size_t relaxed_fastq_memory_budget = 0;

    std::size_t relaxed_fastq_pending_limit = 0;

    double relaxed_alignment_submit_seconds = 0;

    double relaxed_finalization_worker_seconds = 0;

    double relaxed_output_reduction_seconds = 0;

    std::uint64_t relaxed_output_tasks = 0;

    std::uint64_t relaxed_counter_reservations = 0;

    std::uint64_t relaxed_reserved_counters = 0;

    std::size_t relaxed_peak_pending_output_tasks = 0;

    std::size_t relaxed_output_pending_limit = 0;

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
    if(progress) {
        Json total=nullptr;
        uint64_t sum=0;
        bool known=!manifest.groups.empty() && !max_records_per_group;
        for(const auto& group:manifest.groups) {
            const auto& m=group.ultima_metadata;
            if(!m.is_object() || !m.contains("vendor_total_reads") || !m.at("vendor_total_reads").is_number_unsigned()) { known=false; break; }
            sum+=m.at("vendor_total_reads").get<uint64_t>();
        }
        if(known && sum) total=limit?std::min(sum,limit):sum;
        progress->begin(manifest.groups.size(),total);
    }

    p08j_timing["startup_seconds"] = elapsed(start);

    ManifestBundle input;

    bool reached_eof = false;

    // Ordered parallel molecular batches.

    struct EvaluatedBundle {

        ManifestBundle input;

        std::vector<AssayResult> results;
    };

    std::vector<EvaluatedBundle> batch;

    std::size_t batch_cursor = 0;

    std::uint64_t batches_processed = 0;

    std::size_t peak_batch_bundles = 0;

    std::size_t peak_assay_threads = 1;

    std::size_t peak_pending_batches = 0;

    std::atomic<double> assay_worker_seconds{0.0};

    bool reader_eof = false;

    auto eligible_for_assay =
        [&](const ManifestBundle& item)
    {
        if (alignment_input) {

            const auto& record =
                item.bundle.streams.at(
                    manifest.required_streams.front()
                );

            const auto flags =
                record.alignment_flags;

            if (
                (flags & (0x100 | 0x800))
                || !(flags & 0x4)
                || (flags & 0x1)
                || (flags & 0x10)
            ) {

                return false;
            }

            if (
                ultima
                && (
                    !record.read_group
                    || *record.read_group
                    != expected_rg(
                        manifest.groups.at(
                            item.input_group_index
                        )
                    )
                )
            ) {

                return false;
            }
        }

        for (
            const auto& [name, record] :
            item.bundle.streams
        ) {

            (void)name;

            if (
                record.sequence.empty()
                || !record.qualities
                || record.sequence.size()
                    != record.qualities->size()
            ) {

                return false;
            }
        }

        return true;
    };


    // Persistent asynchronous molecular pipeline.

    using Batch = std::vector<EvaluatedBundle>;

    const auto assay_workers =
        total_threads > 2
        ? total_threads - 2
        : std::size_t{0};

    const auto worker_divisor =
        std::max<std::size_t>(1, assay_workers);

    // Subdivide the configured batch to permit
    // concurrent processing by persistent workers.

    const auto chunk_size =
        std::max<std::size_t>(
            1,
            std::min<std::size_t>(
                1024,
                1 + (batch_size - 1) / worker_divisor
            )
        );

    const auto queue_setting =
        processing.value(
            "queue_batches",
            Json(nullptr)
        );

    const auto queue_capacity =
        queue_setting.is_null()
        ? 2 * worker_divisor + 2
        : queue_setting.get<std::size_t>();

    if (!queue_capacity) {

        throw std::invalid_argument(
            "Pipeline queue capacity must be positive"
        );
    }

    // Owned exclusively by the asynchronous producer.

    std::uint64_t submitted_bundles = 0;

    auto produce_batch =
        [&]() -> std::optional<Batch>
    {
        if (
            reader_eof
            || (limit && submitted_bundles >= limit)
        ) {

            return std::nullopt;
        }

        const auto read_start = Clock::now();

        Batch produced;

        produced.reserve(chunk_size);

        for (
            std::size_t i = 0;
            i < chunk_size;
            ++i
        ) {

            if (
                limit
                && submitted_bundles >= limit
            ) {

                break;
            }

            EvaluatedBundle item;

            if (!reader.next(item.input)) {

                reader_eof = true;

                break;
            }

            produced.push_back(
                std::move(item)
            );

            ++submitted_bundles;
        }

        reading_seconds += elapsed(read_start);

        if (produced.empty()) {

            return std::nullopt;
        }

        return produced;
    };

    auto process_batch = [&](Batch& produced)
    {
        const auto assay_start = Clock::now();

        for (auto& item : produced) {

            if (!eligible_for_assay(item.input)) {

                continue;
            }

            item.results.reserve(contexts.size());

            for (const auto& context : contexts) {

                item.results.push_back(
                    context->assay.process(
                        item.input.bundle
                    )
                );
            }
        }

        assay_worker_seconds.fetch_add(
            elapsed(assay_start),
            std::memory_order_relaxed
        );
    };



    // Compact worker-local accounting and prepared outputs.
    //
    // No physical sequencing records survive this boundary.

    struct SliceModeStatistics {

        ModeQc qc;

        std::map<std::string, std::uint64_t>
            outcomes;

        std::uint64_t matched = 0;

        std::uint64_t emitted = 0;

        explicit SliceModeStatistics(
            const ModeQc& empty_qc
        )
            : qc(empty_qc)
        {
        }
    };

    struct SliceOutput {

        std::size_t mode_index;

        PreparedOutput prepared;
    };


    struct P08CellPlan {
        const PreparedOutput metadata;
        const bool combination_counter;
        std::atomic<std::uint64_t> emissions{0};
        P08CellPlan(PreparedOutput p, bool combination)
            : metadata(std::move(p)), combination_counter(combination) {}
    };
    struct P08ReadPayload {
        std::string sequence;
        std::optional<std::vector<std::uint8_t>> qualities;
    };
    struct P08CompactOutput {
        std::size_t mode_index;
        P08CellPlan* plan;
        std::string original_name;
        P08ReadPayload first;
        std::optional<P08ReadPayload> second;
    };

    struct SliceCounterRange {

        std::uint64_t next = 0;

        std::uint64_t remaining = 0;
    };

    using SliceCounterRanges = std::map<
        OutputCounterManager::Key,
        SliceCounterRange
    >;

    struct ProcessedSlice {

        std::size_t group_index = 0;

        std::uint64_t physical = 0;

        std::uint64_t assigned = 0;

        std::uint64_t matched_none = 0;

        std::uint64_t matched_one = 0;

        std::uint64_t matched_multiple = 0;

        std::uint64_t policy_rejected = 0;

        std::optional<RunInputQc> input_qc;

        std::map<std::string, std::uint64_t>
            outcomes;

        std::vector<SliceModeStatistics> modes;

        std::vector<std::vector<std::uint64_t>>
            overlap;

        SliceCounterRanges counter_ranges;

        std::vector<SliceOutput> outputs;
        std::vector<P08CompactOutput> compact_outputs;
    };


    struct LocalOutputStatistics {

        std::uint64_t bundles = 0;

        std::uint64_t records = 0;

        std::uint64_t bases = 0;

        std::map<
            BarcodeCombinationKey,
            std::uint64_t
        > cell_counts;

        std::map<
            std::string,
            std::uint64_t
        > sample_counts;

        std::map<
            std::string,
            std::map<std::string, std::uint64_t>
        > tier_counts;

        std::map<
            ModeContext::LabelPair,
            std::map<
                ModeContext::LabelPair,
                std::uint64_t
            >
        > tier_pair_counts;
    };

    struct RoutedOutputBatch {

        PartitionDestination destination;

        std::size_t mode_index = 0;

        std::vector<OutputBundle> bundles;

        FastqBatchEstimate fastq_estimate;
    };

    struct FinalizedSlice {

        std::size_t group_index = 0;

        std::vector<LocalOutputStatistics> modes;

        std::map<
            PartitionIdentity,
            RoutedOutputBatch
        > destinations;

        double worker_seconds = 0;
    };

    // Immutable empty QC templates.
    //
    // Workers must not copy the live accumulators while
    // the coordinator is merging other results.

    const RunInputQc empty_input_qc(
        config.value("qc", Json::object())
    );

    std::vector<ModeQc> empty_mode_qc;

    empty_mode_qc.reserve(contexts.size());

    for (const auto& context : contexts) {

        empty_mode_qc.push_back(
            context->qc
        );
    }

    std::unique_ptr<
        RelaxedBatchPipeline<ProcessedSlice>
    > relaxed_pipeline;



    // Development P08 engine: direct FASTQ output, relaxed order,
    // no manifest-global prefix cap. All other configurations retain
    // the qualified P07 implementation. A run never mixes engines.
    std::vector<std::vector<InputStreamSpec>> p08_groups;
    for (const auto& group : manifest.groups)
        p08_groups.push_back(group.stream_specs());

    bool p08_uniform_layout = !p08_groups.empty()
        && !p08_groups.front().empty();
    const auto p08_streams = p08_uniform_layout
        ? p08_groups.front().size() : std::size_t{0};
    if (p08_uniform_layout) {
        for (const auto& group : p08_groups) {
            if (group.size() != p08_streams) {
                p08_uniform_layout = false;
                break;
            }
            for (std::size_t i=0; i<group.size(); ++i)
                if (group[i].name != p08_groups.front()[i].name
                    || group[i].format != p08_groups.front()[i].format)
                    p08_uniform_layout = false;
        }
    }
    const bool p08_enabled =
        relaxed_order && !limit && p08_uniform_layout
        && total_threads >= 8
        && total_threads > 1 + codec_workers + p08_streams
        && partition_options.writer_strategy == WriterManagementStrategy::Direct
        && partition_options.buffer_memory_bytes >= 256ULL * 1024 * 1024
        && std::all_of(contexts.begin(), contexts.end(), [](const auto& c) {
            return c->writer_options.format == OutputFormat::Fastq;
        });


    const bool p11_environment_allocation =
        p11_explicit_allocation_requested();

    if (execution_allocation && p11_environment_allocation)
        throw std::runtime_error(
            "Cannot combine typed and environment execution allocations"
        );

    const bool p11_explicit =
        execution_allocation.has_value()
        || p11_environment_allocation;

    if (p11_explicit && !p08_enabled)
        throw std::runtime_error(
            "P11 explicit resource allocation requires "
            "the persistent unordered FASTQ-output pipeline"
        );

    if (p11_explicit
        && (std::getenv("UNIDEX_P08_READER_TEAMS")
            || std::getenv("UNIDEX_P08_WRITER_THREADS")))
        throw std::runtime_error(
            "Cannot combine P08 and P11 allocation overrides"
        );

    P08ChunkStats p08_stats;
    P08WriterStats p08_writer_stats;
    std::size_t p08_writer_threads=0, p08_bgzf_codec_workers=0, p08_bgzf_io_reserve=0;
    double p08_writer_drain_seconds=0;
    std::atomic<std::size_t> progress_eof_groups{0};
    P08ChunkOptions p08_options;
    if(progress) p08_options.progress_eof_groups=&progress_eof_groups;
    std::size_t p08_capped_groups = 0;
    std::uint64_t p08_fragments = 0, p08_fragment_bytes = 0,
        p08_fragment_text_bytes = 0;
    double p08_molecular_cpu = 0, p08_output_cpu = 0,
        p08_encoding_cpu = 0, p08_final_reduction_cpu = 0;
    double p08_cell_reduction_wall_seconds = 0;
    std::size_t p08_tile_capacity = 0;
    p08memo::Stats p08_memo_stats;
    // Compile finite identity domains once, using exact canonical identities
    // and the actual allowed metadata values from the compiled assay. Refuse
    // observed display representations, unbounded metadata and oversized
    // products. The qualified generic path remains available for every mode.
    std::vector<std::unique_ptr<P08DensePlanTable<P08CellPlan>>> p08_plans(contexts.size());
    std::size_t p08_plan_slots=0, p08_plan_modes=0, p08_plans_created=0;
    std::uint64_t p08_compact_bundles=0;
    constexpr std::size_t max_plan_slots=2000000;
    if (p08_enabled) for (std::size_t mi=0;mi<contexts.size();++mi) {
        const auto& context=*contexts[mi];
        if (!context.assembler.stable_barcode_metadata()) continue;
        P08DenseIdentity codec;
        bool eligible=true;
        for (const auto& [role, barcode]:resolved.modes.at(mi).barcodes) {
            P08DenseIdentity::Values values;
            if (barcode.source_type=="sequence" && barcode.whitelist) {
                for (const auto& e:barcode.whitelist->entries)
                    values.emplace_back(e.matching_sequence,e.canonical_sequence);
            } else {
                for (const auto& b:context.assay.definition().metadata_barcodes)
                    if (b.role==role) for (const auto& v:b.allowed_values) values.emplace_back(v,v);
            }
            if (!codec.add_role(role,std::move(values),max_plan_slots-p08_plan_slots)) {
                eligible=false;break;
            }
        }
        if (eligible && codec.size()<=max_plan_slots-p08_plan_slots) {
            p08_plan_slots+=codec.size();++p08_plan_modes;
            p08_plans[mi]=std::make_unique<P08DensePlanTable<P08CellPlan>>(std::move(codec));
        }
    }

    auto process_chunk =
        [&](const SequencingBatch& source,
            std::size_t begin,
            std::size_t end,
            RunInputQc* persistent_input_qc,
            std::vector<ModeQc>* persistent_mode_qc,
                std::vector<SliceOutput>* persistent_outputs,
                std::vector<AssayWorkspace>* persistent_assays = nullptr,
                std::vector<P08CompactOutput>* persistent_compact = nullptr) -> ProcessedSlice
    {
        ProcessedSlice slice;

        slice.group_index =
            source.position().input_group_index;

        slice.physical = end - begin;

        if (!persistent_input_qc) slice.input_qc.emplace(empty_input_qc);

        slice.modes.reserve(contexts.size());

        for (const auto& empty : empty_mode_qc) {

            slice.modes.emplace_back(empty);
        }

        slice.overlap.assign(
            contexts.size(),
            std::vector<std::uint64_t>(
                contexts.size(),
                0
            )
        );

        if (persistent_outputs) slice.outputs.swap(*persistent_outputs);
        if (persistent_compact) slice.compact_outputs.swap(*persistent_compact);
        if (persistent_compact && p08_plan_modes) slice.compact_outputs.reserve(end-begin);
        if (!persistent_compact || p08_plan_modes!=contexts.size()) slice.outputs.reserve(end-begin);

        const auto& group =
            manifest.groups.at(
                slice.group_index
            );

        const auto identifier =
            ultima
            ? expected_rg(group)
            : std::string{};

        // Reuse temporary vectors within this slice.

        std::vector<AssayResult> results;
        std::vector<AssayResult*> evaluated;
        evaluated.reserve(contexts.size());

        std::vector<std::size_t> matching;

        results.reserve(contexts.size());

        matching.reserve(contexts.size());

        for (
            std::size_t i = begin;
            i < end;
            ++i
        ) {

            const auto view = source.view(i);

            (persistent_input_qc ? *persistent_input_qc : *slice.input_qc).observe(view);

            // Preserve the original physical-input
            // validation and exclusion order.

            if (alignment_input) {

                const auto* record =
                    view.find(
                        manifest.required_streams.front()
                    );

                if (!record) {

                    throw std::runtime_error(
                        "Missing physical alignment stream"
                    );
                }

                const auto flags =
                    record->alignment_flags;

                if (flags & (0x100 | 0x800)) {

                    ++slice.outcomes[
                        "excluded_alignment"
                    ];

                    continue;
                }

                if (
                    !(flags & 0x4)
                    || (flags & 0x1)
                    || (flags & 0x10)
                ) {

                    throw std::runtime_error(
                        "Unsupported physical alignment flags "
                        "in input group " + group.id
                    );
                }

                if (
                    ultima
                    && (
                        !record->read_group
                        || *record->read_group
                            != identifier
                    )
                ) {

                    throw std::runtime_error(
                        "Input-specific RG mismatch in "
                        + group.id
                    );
                }
            }

            bool empty_sequence = false;

            bool missing_qualities = false;

            for (
                std::size_t stream = 0;
                stream < view.layout().size();
                ++stream
            ) {

                const auto& record =
                    view.record(stream);

                empty_sequence |=
                    record.sequence.empty();

                missing_qualities |=
                    !record.qualities;

                if (
                    record.qualities
                    && record.sequence.size()
                        != record.qualities->size()
                ) {

                    throw std::runtime_error(
                        "Sequence/quality length mismatch in "
                        + group.id
                    );
                }
            }

            if (empty_sequence) {

                ++slice.outcomes["empty_sequence"];

                continue;
            }

            if (missing_qualities) {

                ++slice.outcomes["missing_qualities"];

                continue;
            }

            // Molecular recognition operates directly
            // on the immutable physical batch view.

            results.clear();
            evaluated.clear();

            matching.clear();

            for (
                std::size_t mode_index = 0;
                mode_index < contexts.size();
                ++mode_index
            ) {

                const auto& context =
                    *contexts[mode_index];

                auto& local =
                    slice.modes[mode_index];

                if (persistent_assays) {
                    evaluated.push_back(&context.assay.process_indexed(
                        view, persistent_assays->at(mode_index)));
                } else {
                    results.push_back(context.assay.process(view));
                    evaluated.push_back(&results.back());
                }

                const auto& result = *evaluated.back();

                ++local.outcomes[
                    assay_status_name(result.status)
                ];

                (persistent_mode_qc ? persistent_mode_qc->at(mode_index) : local.qc).observe_evaluation(
                    result
                );

                if (result.assigned()) {

                    ++local.matched;

                    matching.push_back(mode_index);
                }
            }

            for (const auto a : matching) {

                for (const auto b : matching) {

                    ++slice.overlap[a][b];
                }
            }

            if (matching.empty()) {

                ++slice.matched_none;

                ++slice.outcomes[
                    multimode
                    ? "no_matching_mode"
                    : assay_status_name(
                        evaluated.front()->status
                    )
                ];

                continue;
            }

            if (matching.size() == 1) {

                ++slice.matched_one;

            } else {

                ++slice.matched_multiple;
            }

            if (
                assignment_policy == "unique"
                && matching.size() > 1
            ) {

                ++slice.policy_rejected;

                ++slice.outcomes[
                    "ambiguous_mode"
                ];

                continue;
            }

            if (assignment_policy == "first") {

                matching.resize(1);
            }

            ++slice.assigned;

            ++slice.outcomes["assigned"];

            for (const auto mode_index : matching) {

                const auto& context =
                    *contexts[mode_index];

                auto& result = *evaluated[mode_index];

                auto& local =
                    slice.modes[mode_index];

                // The persistent pathway transfers retained sequence/quality
                // ownership; QC must see the intact reads before transfer.
                if (persistent_assays)
                    persistent_mode_qc->at(mode_index).observe_emission(result);
                if (persistent_compact && p08_plans[mode_index]) {
                    auto& plans=*p08_plans[mode_index];
                    const auto id=plans.codec().encode([&](const std::string& role)->std::string_view {
                        return result.barcode_at(role).matching_sequence;
                    });
                    auto& plan=plans.get(id,[&]{
                        auto metadata=context.assembler.prepare_metadata(result);
                        if (metadata.assembled.barcode_identity!=plans.codec().decode(id))
                            throw std::logic_error("Compiled identity differs from canonical output identity");
                        return std::make_unique<P08CellPlan>(std::move(metadata),
                            context.assembler.counter_scope()==CounterScope::BarcodeCombination);
                    });
                    // Retain all input-specific identity checks and perform
                    // layout validation even on a previously compiled plan.
                    if (context.retire_by_pcr) {
                        const auto& pcr=result.barcode_at("PCR");
                        if (!pcr.metadata || pcr.matching_sequence!=identifier)
                            throw std::runtime_error("Partition PCR metadata disagrees with physical input identity");
                    }
                    const bool paired=context.writer_options.layout==OutputLayout::PairedEnd;
                    if (result.output_read_count()!=(paired?2U:1U))
                        throw std::runtime_error("Unexpected compact output read count");
                    auto payload=[&](const char* read){
                        auto& r=result.output_read_at(read);
                        return P08ReadPayload{std::move(r.sequence),std::move(r.qualities)};
                    };
                    P08CompactOutput item{mode_index,&plan,std::move(result.identity),payload("R1"),std::nullopt};
                    if (paired) item.second=payload("R2");
                    if (!plan.combination_counter) ++slice.counter_ranges[plan.metadata.counter_key].remaining;
                    slice.compact_outputs.push_back(std::move(item));
                    ++local.emitted;
                    continue;
                }
                auto prepared = persistent_assays
                    ? context.assembler.prepare_moving_reads(result)
                    : context.assembler.prepare(result);

                const auto& assembled =
                    prepared.assembled;

                if (
                    assembled.bundle.second.has_value()
                    != (
                        context.writer_options.layout
                        == OutputLayout::PairedEnd
                    )
                ) {

                    throw std::runtime_error(
                        "Unexpected assembled output layout"
                    );
                }

                if (
                    context.retire_by_pcr
                    && context.writer_options.format
                        != OutputFormat::Fastq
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

                // Preserve the input-specific PCR
                // consistency check, independently
                // of partition retirement policy.

                if (context.retire_by_pcr) {

                    const auto& pcr =
                        result.barcode_at("PCR");

                    if (
                        !pcr.metadata
                        || pcr.matching_sequence
                            != identifier
                    ) {

                        throw std::runtime_error(
                            "Partition PCR metadata disagrees "
                            "with physical input identity"
                        );
                    }
                }

                if (!persistent_assays)
                    (persistent_mode_qc ? persistent_mode_qc->at(mode_index) : local.qc).observe_emission(result);

                ++local.emitted;

                ++slice.counter_ranges[
                    prepared.counter_key
                ].remaining;

                slice.outputs.push_back(
                    SliceOutput{
                        mode_index,
                        std::move(prepared)
                    }
                );
            }
        }

        return slice;
    };


    if (relaxed_order && !p08_enabled) {

        RelaxedBatchPipelineOptions options;

        options.workers =
            total_threads - 1 - codec_workers;

        // Initial conservative allocation.
        // Automatic resource planning follows.

        options.active_groups =
            std::max<std::size_t>(
                1,
                std::min<std::size_t>(
                    manifest.groups.size(),
                    std::max<std::size_t>(
                        1,
                        total_threads / 4
                    )
                )
            );

        options.batch_capacity =
            std::max<std::size_t>(
                4096,
                std::min<std::size_t>(
                    32768,
                    batch_size
                )
            );

        options.molecular_slice_size =
            std::max<std::size_t>(
                256,
                std::min<std::size_t>(
                    2048,
                    options.batch_capacity
                        / std::max<std::size_t>(
                            1,
                            total_threads
                        )
                )
            );

        // M4K reduced CPU use on the qualified 64-thread, multiple-input,
        // partitioned CRAM workload. Leave other processing geometry intact;
        // this scoped policy must be reconciled with P09/preflight allocation.
        if (partitioned_cram && manifest.groups.size() > 1
            && total_threads == 64 && options.batch_capacity >= 4096) {
            options.molecular_slice_size = 4096;
        }

        if (limit) {

            options.active_groups = 1;
        }

        options.max_records = limit;

        options.max_records_per_group =
            max_records_per_group;

        options.reader_options = reader_options;

        options.reader_options.fastq.backend =
            FastqBackend::Automatic;


        auto relaxed_processor =
            [&](const SequencingBatch& source, std::size_t begin,
                std::size_t end) -> ProcessedSlice {
                return process_chunk(source, begin, end, nullptr, nullptr, nullptr);
            };

        relaxed_pipeline =
            std::make_unique<
                RelaxedBatchPipeline<ProcessedSlice>
            >(
                manifest,
                options,
                relaxed_processor
            );
    }

    std::unique_ptr<OrderedPipeline<Batch>> pipeline;

    if (!relaxed_order && total_threads > 1) {
        peak_assay_threads = worker_divisor;

        pipeline =
            std::make_unique<OrderedPipeline<Batch>>(
                assay_workers,
                queue_capacity,
                produce_batch,
                process_batch
            );
    }

    auto refill_batch = [&]()
    {
        batch.clear();

        batch_cursor = 0;        if (pipeline) {
            if (!pipeline->next(batch)) {

                return false;
            }

        } else {

            // Original serial behavior.

            const auto read_start = Clock::now();

            EvaluatedBundle item;

            const bool available =
                reader.next(item.input);

            reading_seconds += elapsed(read_start);

            if (!available) {

                reader_eof = true;

                return false;
            }

            batch.push_back(std::move(item));
        }

        ++batches_processed;

        peak_batch_bundles = std::max(
            peak_batch_bundles,
            batch.size()
        );

        return true;
    };

    // Optional Slack lifecycle notifications.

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
        + "\nModes: " + mode_names
        + "\nInput groups: "
        + std::to_string(manifest.groups.size())
        + "\nThreads: "
        + std::to_string(total_threads)
        + "\nOutput: "
        + manifest.output_directory.string()
    );

    auto last_progress = Clock::now();



    if (p08_enabled) {

        const auto p08j_setup_start = Clock::now();

        // A whole chunk stays on one processing worker from recognition
        // through QC, counter reservation, formatting and compression.
        // Independent input teams read all streams concurrently.

        if (p11_explicit) {

            const auto maximum_writers =
                partition_options.maximum_open_files > 1
                ? partition_options.maximum_open_files - 1
                : 0;

            AllocationWorkload workload;

            if (manifest.format == "fastq")
                workload.input_format =
                    PlannerInputFormat::Fastq;
            else if (manifest.format == "cram")
                workload.input_format =
                    PlannerInputFormat::Cram;
            else if (manifest.format == "bam")
                workload.input_format =
                    PlannerInputFormat::Bam;

            workload.input_groups = p08_groups.size();
            workload.streams_per_group = p08_streams;
            workload.shared_cram_codec_workers = codec_workers;
            workload.maximum_writer_threads = maximum_writers;

            // Preserve the P11E FASTQ allocation eligibility.
            // Physical BGZF availability will be resolved by
            // the calibration workload inspection.
            workload.bgzf_input_available =
                manifest.format == "fastq";

            ExecutionAllocation allocation;

            if (execution_allocation) {

                allocation = *execution_allocation;

            } else {

                allocation.reader_teams =
                    p11_explicit_allocation_value(
                        "UNIDEX_P11_READER_TEAMS",
                        1,
                        std::min<std::size_t>(
                            p08_groups.size(),
                            total_threads
                        )
                    );

                allocation.bgzf_input_codec_workers =
                    p11_explicit_allocation_value(
                        "UNIDEX_P11_INPUT_CODEC_WORKERS",
                        0,
                        total_threads
                    );

                allocation.application_workers =
                    p11_explicit_allocation_value(
                        "UNIDEX_P11_APPLICATION_WORKERS",
                        1,
                        total_threads
                    );

                allocation.writer_threads =
                    p11_explicit_allocation_value(
                        "UNIDEX_P11_WRITER_THREADS",
                        1,
                        std::min<std::size_t>(
                            maximum_writers,
                            total_threads
                        )
                    );
            }

            // The executor uses its resolved execution ceiling.
            // Host and scheduler resource discovery will be
            // applied by the automatic-calibration orchestrator.
            ResourceBudget budget;

            budget.requested_threads = total_threads;
            budget.affinity_threads = total_threads;

            if (const auto error = validate_allocation(
                    budget, workload, allocation
                ))
                throw std::runtime_error(
                    "Invalid execution allocation: " + *error
                );

            p08_options.reader_teams =
                allocation.reader_teams;

            p08_bgzf_codec_workers =
                allocation.bgzf_input_codec_workers;

            p08_options.processing_workers =
                allocation.application_workers;

            p08_writer_threads =
                allocation.writer_threads;

            const auto planner_reserved =
                allocation.reserved_threads(workload);

            const auto readers =
                p08_options.reader_teams * p08_streams;

            p08_bgzf_io_reserve =
                p08_bgzf_codec_workers ? readers : 0;

            const auto allocated =
                readers
                + p08_bgzf_io_reserve
                + p08_bgzf_codec_workers
                + p08_options.processing_workers
                + p08_writer_threads
                + codec_workers
                + 1;

            if (allocated != planner_reserved)
                throw std::logic_error(
                    "Planner and executor resource accounting disagree"
                );

            if (allocated > total_threads)
                throw std::runtime_error(
                    "P11 explicit allocation exceeds thread budget: "
                    + std::to_string(allocated)
                    + " > "
                    + std::to_string(total_threads)
                );

            std::cerr
                << "UniDex P11 explicit allocation: "
                << allocated << "/" << total_threads
                << " threads reserved; "
                << total_threads - allocated
                << " unallocated\n";

        } else {

            const auto available = total_threads - 1 - codec_workers;
            p08_options.reader_teams = std::min<std::size_t>(
                p08_groups.size(),
                std::max<std::size_t>(1, available / (3 * p08_streams))
            );
            // P08J08: bounded single-stream CRAM scheduling.
            // Preserve the legacy scheduler for controlled comparisons.

            const char* legacy_scheduler_env =
                std::getenv("UNIDEX_P08_CRAM_LEGACY_SCHEDULER");

            const bool legacy_scheduler =
                legacy_scheduler_env
                && std::string(legacy_scheduler_env) == "1";

            // Apply the balanced scheduler only when the legacy
            // policy would allocate excessive CRAM reader concurrency.
            const auto balanced_reader_cap =
                std::max<std::size_t>(1, total_threads / 8);

            const bool p08j_balanced_cram =
                manifest.format == "cram"
                && p08_streams == 1
                && !legacy_scheduler
                && p08_options.reader_teams > balanced_reader_cap;

            if (p08j_balanced_cram) {

                p08_options.reader_teams =
                    std::min<std::size_t>(
                        p08_options.reader_teams,
                        std::max<std::size_t>(
                            1, total_threads / 8
                        )
                    );
            }

            // Bound FASTQ fan-in to leave capacity for
            // shared block-parallel decompression.
            if (manifest.format == "fastq") {
                p08_options.reader_teams =
                    std::min<std::size_t>(
                        p08_options.reader_teams,
                        std::max<std::size_t>(
                            1, total_threads / (8 * p08_streams)
                        )
                    );
            }

            p08_options.reader_teams =
                p08j_reduced_allocation(
                    "UNIDEX_P08_READER_TEAMS",
                    p08_options.reader_teams
                );

            const auto readers =
                p08_options.reader_teams * p08_streams;
            // Dedicated physical writers, not extra application threads.
            const auto remaining = available - readers;
            p08_writer_threads = std::min({std::size_t{8}, total_threads/8,
                (partition_options.maximum_open_files>1 ? partition_options.maximum_open_files-1 : 0), remaining-1});
            if (p08j_balanced_cram) {

                p08_writer_threads =
                    std::min<std::size_t>(
                        p08_writer_threads,
                        std::max<std::size_t>(
                            1, total_threads / 16
                        )
                    );
            }

            p08_writer_threads = p08j_reduced_allocation(
                "UNIDEX_P08_WRITER_THREADS",
                p08_writer_threads
            );

            // Low physical fan-in benefits from block-parallel BGZF inflation.
            // HTSlib BGZF may create one I/O helper per attached handle; reserve
            // that capacity even if a stream falls back to ordinary gzip.
            if (manifest.format == "fastq"
                && remaining > p08_writer_threads + readers + 4) {

                // Input-only benchmarks favor a small codec pool
                // for one group and a larger shared pool for
                // multiple concurrent groups.
                const auto target_codecs =
                    p08_options.reader_teams == 1
                        ? std::min<std::size_t>(4, total_threads/8)
                        : std::min<std::size_t>(16, total_threads/4);

                p08_bgzf_codec_workers = std::min(
                    target_codecs,
                    remaining-p08_writer_threads-readers-2
                );

                if (p08_bgzf_codec_workers)
                    p08_bgzf_io_reserve = readers;
            }
            p08_options.processing_workers = remaining-p08_writer_threads
                -p08_bgzf_codec_workers-p08_bgzf_io_reserve;
        }
        p08_options.chunk_size = 32768;
        p08_options.input_pool_batches =
            2 * p08_options.processing_workers + 2 * p08_options.reader_teams;
        if (max_records_per_group) {
            const auto chunks_per_group = 1 + (max_records_per_group - 1) / p08_options.chunk_size;
            if (chunks_per_group < p08_options.input_pool_batches / p08_groups.size())
                p08_options.input_pool_batches = std::max<std::size_t>(
                    p08_options.reader_teams,
                    static_cast<std::size_t>(chunks_per_group) * p08_groups.size());
        }
        p08_options.result_queue_batches = p08_options.processing_workers;
        p08_options.per_group_limit = max_records_per_group;
        p08_options.readers = reader_options;
        p08_options.readers.fastq.backend = FastqBackend::Automatic;
        p08_options.defer_fastq_decode = std::all_of(p08_groups.front().begin(),p08_groups.front().end(),
            [](const auto& stream){return stream.format==InputRecordFormat::Fastq;});
        if (p08_bgzf_codec_workers) {
            auto* pool = hts_tpool_init(static_cast<int>(p08_bgzf_codec_workers));
            if (!pool) throw std::runtime_error("Cannot allocate P08 BGZF pool");
            p08_options.readers.fastq.codec_pool = std::shared_ptr<hts_tpool>(pool,hts_tpool_destroy);
            p08_options.readers.fastq.codec_queue_size=16;
        }
        std::unique_ptr<P08BatchWriter> batch_writer;
        if (p08_writer_threads) {
            partitions.begin_parallel_fragment_output(p08_writer_threads);
            const auto budget=std::max<std::size_t>(4ULL<<20,
                std::min<std::size_t>(2ULL<<30,partition_options.buffer_memory_bytes/2));
            batch_writer=std::make_unique<P08BatchWriter>(p08_writer_threads,budget,4ULL<<20);
        }

        struct P08Buffer {
            PartitionDestination destination;
            std::map<std::string, std::string> partition_values;
            std::string first, second;
            std::uint64_t bundles = 0;
        };
        struct P08WorkerCounts {
            P08CellCounts cell_counts;
            std::map<std::string, std::uint64_t> sample_counts;
            std::map<std::string, std::map<std::string, std::uint64_t>> tier_counts;
            std::map<ModeContext::LabelPair, std::map<ModeContext::LabelPair, std::uint64_t>> tier_pair_counts;
            std::uint64_t records = 0, bases = 0;
        };
        struct P08Worker {
            RunInputQc input_qc;
            std::vector<ModeQc> mode_qc;
            std::vector<P08WorkerCounts> counts;
            std::vector<std::map<PartitionIdentity, P08Buffer>> buffers;
            std::vector<std::unique_ptr<FastqFragmentEncoder>> encoders;
            std::vector<SliceOutput> prepared_scratch;
            std::vector<P08CompactOutput> compact_scratch;
            std::vector<AssayWorkspace> assay_workspaces;
            p08memo::Stats memo_stats;
            double molecular_cpu = 0, output_cpu = 0, encoding_cpu = 0;
            P08Worker(const RunInputQc& input, const std::vector<ModeQc>& modes)
                : input_qc(input), mode_qc(modes), counts(modes.size()),
                  buffers(modes.size()), encoders(modes.size()),
                  assay_workspaces(modes.size()) {}
            P08Worker(P08Worker&&) noexcept = default;
            P08Worker(const P08Worker&) = delete;
        };
        struct P08Fragment {
            PartitionDestination destination;
            std::size_t mode_index;
            EncodedFastqBundle data;
        };
        struct P08Result {
            ProcessedSlice slice;
            std::vector<P08Fragment> fragments;
            std::uint64_t bundles = 0, records = 0, bases = 0;
            std::uint64_t counter_keys = 0, counters = 0;
        };

        std::vector<P08Worker> states;
        states.reserve(p08_options.processing_workers);
        for (std::size_t i=0; i<p08_options.processing_workers; ++i)
            states.emplace_back(empty_input_qc, empty_mode_qc);
        P08CounterBank bank;
        const auto cache_budget = std::max<std::size_t>(
            16ULL * 1024 * 1024,
            partition_options.buffer_memory_bytes / p08_options.processing_workers
        );

        // A tile is not a scheduler task. Complete preparation, counter
        // assignment and formatting before touching the next tile, while
        // keeping the original chunk-level compression and physical I/O.
        // High-cardinality counter scopes retain whole-chunk coalescing.
        bool combination_counter=false;
        for (std::size_t mi=0;mi<contexts.size();++mi)
            if (!p08_plans[mi] && contexts[mi]->assembler.counter_scope()==CounterScope::BarcodeCombination)
                combination_counter=true;
        const auto tile_capacity = combination_counter
            ? p08_options.chunk_size : std::min<std::size_t>(2048, p08_options.chunk_size);
        p08_tile_capacity = tile_capacity;
        auto process = [&](std::size_t worker, const SequencingBatch& source) {
            auto& state = states.at(worker);
            // P08H prefix caching was beneficial; adapter caching was not.
            p08memo::adapter_enabled=false;
            P08Result result;
            auto& total = result.slice;
            total.group_index=source.position().input_group_index;
            for (const auto& empty : empty_mode_qc) total.modes.emplace_back(empty);
            total.overlap.assign(contexts.size(), std::vector<std::uint64_t>(contexts.size(),0));
            for (std::size_t begin=0; begin<source.size();) {
            const auto end=begin+std::min(tile_capacity,source.size()-begin);
            auto cpu_start = p08_thread_cpu_seconds();
            auto slice = process_chunk(source, begin, end,
                &state.input_qc, &state.mode_qc, &state.prepared_scratch,
                &state.assay_workspaces, &state.compact_scratch);
            state.molecular_cpu += p08_thread_cpu_seconds() - cpu_start;
            cpu_start = p08_thread_cpu_seconds();
            total.physical += slice.physical;
            total.assigned += slice.assigned;
            total.matched_none += slice.matched_none;
            total.matched_one += slice.matched_one;
            total.matched_multiple += slice.matched_multiple;
            total.policy_rejected += slice.policy_rejected;
            for (const auto& [key,value] : slice.outcomes) total.outcomes[key]+=value;
            for (std::size_t mi=0;mi<contexts.size();++mi) {
                total.modes[mi].matched+=slice.modes[mi].matched;
                total.modes[mi].emitted+=slice.modes[mi].emitted;
                for (const auto& [key,value]:slice.modes[mi].outcomes)
                    total.modes[mi].outcomes[key]+=value;
                for (std::size_t j=0;j<contexts.size();++j)
                    total.overlap[mi][j]+=slice.overlap[mi][j];
            }
            for (auto& [key, range] : slice.counter_ranges) {
                range.next = bank.reserve(key, range.remaining);
                ++result.counter_keys;
                result.counters += range.remaining;
            }
            for (auto& output : slice.outputs) {
                const auto mi = output.mode_index;
                const auto& context = *contexts.at(mi);
                auto& local = state.counts.at(mi);
                auto& range = slice.counter_ranges.at(output.prepared.counter_key);
                if (!range.remaining || !range.next)
                    throw std::logic_error("Output counter range exhausted");
                const auto counter = range.next;
                if (--range.remaining) ++range.next;
                auto assembled = context.assembler.finalize(std::move(output.prepared), counter);

                ++result.bundles;
                const std::uint64_t nrecords = assembled.bundle.second ? 2 : 1;
                const auto nbases = assembled.bundle.first.sequence.size()
                    + (assembled.bundle.second ? assembled.bundle.second->sequence.size() : 0);
                result.records += nrecords;
                result.bases += nbases;
                local.records += nrecords;
                local.bases += nbases;
                local.cell_counts.increment(assembled.barcode_identity);
                if (context.sample_counts_enabled)
                    ++local.sample_counts[assembled.sample];
                if (context.tier_counts_enabled) {
                    for (auto first=assembled.tier_samples.begin();
                         first!=assembled.tier_samples.end(); ++first) {
                        ++local.tier_counts[first->first][first->second];
                        for (auto second=std::next(first); second!=assembled.tier_samples.end(); ++second)
                            ++local.tier_pair_counts[{first->first, second->first}]
                                [{first->second, second->second}];
                    }
                }

                // Cache routing by the complete corrected partition key.
                // Display values may differ even for the same key; re-run
                // routing in that case and reject inconsistent file paths.
                // The transactional manager still checks global collisions.
                auto& buffers = state.buffers.at(mi);
                auto [it, inserted] = buffers.try_emplace(assembled.partition_key);
                auto& buffer = it->second;
                if (inserted) {
                    buffer.destination = context.router.route(assembled);
                    buffer.partition_values = assembled.partition_values;
                } else if (buffer.partition_values != assembled.partition_values) {
                    const auto observed = context.router.route(assembled);
                    if (observed.identity != buffer.destination.identity
                        || observed.files != buffer.destination.files
                        || observed.layout != buffer.destination.layout
                        || observed.format != buffer.destination.format
                        || observed.mode != buffer.destination.mode)
                        throw std::runtime_error("Inconsistent cached output destination");
                }
                if (buffer.destination.format != OutputFormat::Fastq
                    || (buffer.destination.layout == OutputLayout::PairedEnd)
                        != assembled.bundle.second.has_value())
                    throw std::logic_error("Persistent FASTQ layout mismatch");
                append_fastq_record(buffer.first, assembled.bundle.first,
                    context.writer_options.fastq.missing_quality_fill);
                if (assembled.bundle.second)
                    append_fastq_record(buffer.second, *assembled.bundle.second,
                        context.writer_options.fastq.missing_quality_fill);
                ++buffer.bundles;
            }
            for (auto& output:slice.compact_outputs) {
                const auto mi=output.mode_index;
                const auto& context=*contexts.at(mi);
                auto& local=state.counts.at(mi);
                auto& plan=*output.plan;
                const auto& assembled=plan.metadata.assembled;
                // The numeric cell count is also the one-based counter for
                // barcode-combination scope. Run/mode counters use the same
                // original reservation bank as any generic-mode emissions.
                const auto emitted_in_cell=p08_increment_emissions(plan.emissions);
                auto counter=emitted_in_cell;
                if (plan.combination_counter) {
                    ++result.counter_keys;++result.counters;
                } else {
                    auto& range=slice.counter_ranges.at(plan.metadata.counter_key);
                    if (!range.remaining || !range.next) throw std::logic_error("Compact output counter range exhausted");
                    counter=range.next;if (--range.remaining) ++range.next;
                }
                auto& buffers=state.buffers.at(mi);
                auto [it,inserted]=buffers.try_emplace(assembled.partition_key);
                auto& buffer=it->second;
                if (inserted) {
                    buffer.destination=context.router.route(assembled);
                    buffer.partition_values=assembled.partition_values;
                } else if (buffer.partition_values!=assembled.partition_values) {
                    const auto observed=context.router.route(assembled);
                    if (observed.identity!=buffer.destination.identity
                        || observed.files!=buffer.destination.files
                        || observed.layout!=buffer.destination.layout
                        || observed.format!=buffer.destination.format
                        || observed.mode!=buffer.destination.mode)
                        throw std::runtime_error("Inconsistent cached compact output destination");
                }
                if (buffer.destination.format!=OutputFormat::Fastq
                    || (buffer.destination.layout==OutputLayout::PairedEnd)!=output.second.has_value())
                    throw std::logic_error("Compact FASTQ layout mismatch");
                auto name=context.assembler.render_output_name(plan.metadata,counter,output.original_name);
                const std::uint64_t nrecords=output.second?2:1;
                const auto nbases=output.first.sequence.size()+(output.second?output.second->sequence.size():0);
                auto append=[&](std::string& dest,const P08ReadPayload& payload) {
                    append_fastq_payload(
                        dest,
                        name,
                        payload.sequence,
                        payload.qualities,
                        context.writer_options.fastq.missing_quality_fill
                    );
                };
                append(buffer.first,output.first);
                if (output.second) append(buffer.second,*output.second);
                ++buffer.bundles;++result.bundles;
                result.records+=nrecords;result.bases+=nbases;
                local.records+=nrecords;local.bases+=nbases;
            }
            for (const auto& [key, range] : slice.counter_ranges) {
                (void)key;
                if (range.remaining)
                    throw std::logic_error("Unused persistent output counters");
            }
            if (result.counters != result.bundles)
                throw std::logic_error("Persistent output counter count mismatch");

            // Destroy intermediate molecular output objects before encoding;
            // only byte buffers and accounting are carried beyond this point.
            slice.outputs.clear();
            slice.outputs.swap(state.prepared_scratch);
            slice.compact_outputs.clear();
            slice.compact_outputs.swap(state.compact_scratch);
            slice.counter_ranges.clear();
            state.output_cpu += p08_thread_cpu_seconds()-cpu_start;
            begin=end;
            }
            const auto cpu_start = p08_thread_cpu_seconds();

            std::size_t retained_capacity = 0, retained_destinations = 0;
            for (std::size_t mi=0; mi<contexts.size(); ++mi) {
                const auto& options = contexts[mi]->writer_options;
                auto& buffers = state.buffers[mi];
                auto& encoder = state.encoders[mi];
                for (auto& [key, buffer] : buffers) {
                    (void)key;
                    if (buffer.bundles) {
                        if (!encoder)
                            encoder = std::make_unique<FastqFragmentEncoder>(options.fastq);
                        EncodedFastqBundle encoded;
                        encoded.first = encoder->encode(buffer.first, buffer.bundles);
                        if (options.layout == OutputLayout::PairedEnd)
                            encoded.second = encoder->encode(buffer.second, buffer.bundles);
                        validate_fastq_fragment_bundle(encoded, options);
                        result.fragments.push_back(P08Fragment{
                            buffer.destination, mi, std::move(encoded)});
                        buffer.first.clear();
                        buffer.second.clear();
                        buffer.bundles = 0;
                    }
                    retained_capacity += buffer.first.capacity() + buffer.second.capacity();
                    ++retained_destinations;
                }
            }
            // Keep useful byte-buffer allocations; do not allow a long run
            // with a changing high-cardinality partition population to
            // retain every historical destination in every worker.
            if (retained_capacity > cache_budget || retained_destinations > 4096)
                for (auto& buffers : state.buffers) buffers.clear();

            state.encoding_cpu += p08_thread_cpu_seconds()-cpu_start;
            state.memo_stats=p08memo::statistics;
            return result;
        };

        auto consume = [&](P08Result result) {
            auto& slice = result.slice;
            const auto reduce_start = Clock::now();
            ++batches_processed;

            peak_batch_bundles =
                std::max<std::size_t>(
                    peak_batch_bundles,
                    slice.physical
                );

            physical += slice.physical;

            assigned += slice.assigned;

            matched_none += slice.matched_none;

            matched_one += slice.matched_one;

            matched_multiple += slice.matched_multiple;

            policy_rejected += slice.policy_rejected;

            auto& stats =
                group_statistics.at(
                    slice.group_index
                );

            auto add_count =
                [](Json& doc,
                    const std::string& key,
                    std::uint64_t value) {

                    doc[key] =
                        doc.value(
                            key,
                            std::uint64_t{0}
                        ) + value;
                };

            add_count(
                stats,
                "physical_records",
                slice.physical
            );

            add_count(
                stats,
                "assigned",
                slice.assigned
            );

            for (const auto& [status, count] :
                slice.outcomes) {

                outcomes[status] += count;

                add_count(
                    stats["outcomes"],
                    status,
                    count
                );
            }

            for (
                std::size_t i = 0;
                i < contexts.size();
                ++i
            ) {

                auto& context =
                    *contexts[i];

                const auto& local =
                    slice.modes[i];

                context.matched += local.matched;

                context.emitted += local.emitted;

                for (const auto& [status, count] :
                    local.outcomes) {

                    context.outcomes[status] += count;
                }

                for (
                    std::size_t j = 0;
                    j < contexts.size();
                    ++j
                ) {

                    overlap[i][j] +=
                        slice.overlap[i][j];
                }
            }



            relaxed_reserved_counters += result.counters;
            relaxed_counter_reservations += result.counter_keys;
            relaxed_output_reduction_seconds += elapsed(reduce_start);

            const auto write_start = Clock::now();
            std::uint64_t routed = 0, records = 0;
            for (auto& fragment : result.fragments) {
                const auto& context = *contexts.at(fragment.mode_index);
                if (context.retire_by_pcr) {
                    const auto identifier = expected_rg(manifest.groups.at(slice.group_index));
                    const auto [it, inserted] = pcr_by_partition.emplace(
                        fragment.destination.identity, identifier);
                    if (!inserted && it->second != identifier)
                        throw std::runtime_error("Multiple PCR identities map to one partition");
                }
                routed += fragment.data.bundles();
                records += fragment.data.records();
                ++p08_fragments;
                p08_fragment_bytes += fragment.data.bytes();
                p08_fragment_text_bytes += fragment.data.first.uncompressed_bytes
                    + (fragment.data.second ? fragment.data.second->uncompressed_bytes : 0);
                if (batch_writer) {
                    auto range=partitions.reserve_fastq_fragment(fragment.destination,fragment.data);
                    batch_writer->append(std::move(range),std::move(fragment.data));
                } else partitions.write_fastq_fragment(fragment.destination,fragment.data);
            }
            if (routed != result.bundles || records != result.records)
                throw std::logic_error("Persistent fragment output accounting mismatch");
            writing_seconds += elapsed(write_start);
            emitted += routed;
            written_records_total += records;
            retained_bases += result.bases;
            if (routed) add_count(stats, "emitted_bundles", routed);
            add_count(stats, "retained_bases", result.bases);

            if(progress) progress->update(physical,assigned,emitted,written_records_total,false,progress_eof_groups.load(std::memory_order_relaxed));
            if (notify_progress && Clock::now()-last_progress >= progress_interval) {
                unidex::notify_slack(resolved.installation_root, config, "progress",
                    "*UniDex progress: " + resolved.name + "*"
                    + "\nProcessed molecules: " + std::to_string(physical)
                    + "\nAssigned molecules: " + std::to_string(assigned)
                    + "\nEmitted molecules: " + std::to_string(emitted));
                last_progress = Clock::now();
            }
        };

        std::cerr << "UniDex: P08 persistent chunk execution: "
                  << p08_options.reader_teams*p08_streams << " reader threads, "
                  << p08_options.processing_workers << " processing workers, "
                  << codec_workers << " codec workers, one coordinator; "
                  << p08_options.chunk_size << " bundles/chunk\n";
        p08j_pipeline_setup_seconds =
            elapsed(p08j_setup_start);

        const auto p08j_pipeline_start = Clock::now();

        p08_stats = run_p08_chunks<P08Result>(
            p08_groups, p08_options, process, consume
        );

        p08j_pipeline_seconds =
            elapsed(p08j_pipeline_start);

        p08j_timing["pipeline_setup_seconds"] =
            p08j_pipeline_setup_seconds;

        p08j_timing["persistent_pipeline_seconds"] =
            p08j_pipeline_seconds;

        p08j_timing["processing_elapsed_at_pipeline_exit_seconds"] =
            elapsed(processing_start);
        // Readers are joined. Release the BGZF pool before later validation.
        p08_options.readers.fastq.codec_pool.reset();
        if (batch_writer) {
            const auto drain_start=Clock::now();
            p08_writer_stats=batch_writer->finish();
            p08_writer_drain_seconds=elapsed(drain_start);
            writing_seconds+=p08_writer_drain_seconds;
            if (p08_writer_stats.fragments!=p08_fragments || p08_writer_stats.bytes!=p08_fragment_bytes)
                throw std::logic_error("Parallel output write completion mismatch");
        }

        // No processing worker remains alive. Merge complete worker-local
        // QC and cell counts exactly once, with original mode scoping.
        const auto reduction_start = Clock::now();
        const auto reduction_cpu = p08_thread_cpu_seconds();
        for (const auto& state : states) {
            input_qc.merge(state.input_qc);
            p08_molecular_cpu += state.molecular_cpu;
            p08_memo_stats += state.memo_stats;
            p08_output_cpu += state.output_cpu;
            p08_encoding_cpu += state.encoding_cpu;
            for (std::size_t mi=0; mi<contexts.size(); ++mi) {
                auto& context = *contexts[mi];
                context.qc.merge(state.mode_qc[mi]);
                const auto& local = state.counts[mi];
                for (const auto& [sample, count] : local.sample_counts)
                    context.sample_counts[sample] += count;
                for (const auto& [role, counts] : local.tier_counts)
                    for (const auto& [sample, count] : counts)
                        context.tier_counts.at(role).at(sample) += count;
                for (const auto& [roles, counts] : local.tier_pair_counts)
                    for (const auto& [samples, count] : counts)
                        context.tier_pair_counts.at(roles)[samples] += count;
                context.written_records += local.records;
                context.retained_bases += local.bases;
            }
        }
        // All input, molecular and physical writer workers have joined.
        // Reuse the released thread budget for exact cell-count reduction.
        const auto cell_reduce_start=Clock::now();
        for (std::size_t mi=0;mi<contexts.size();++mi) {
            auto& context=*contexts[mi];
            if (p08_plans[mi]) {
                std::uint64_t total=0;
                p08_plans[mi]->visit([&](std::size_t, const P08CellPlan& plan) {
                    ++p08_plans_created;
                    const auto count=plan.emissions.load(std::memory_order_relaxed);
                    if (!count) return;
                    const auto& metadata=plan.metadata.assembled;
                    // Mixed-radix identities are ordered by the complete
                    // original identity. Ordered insertion preserves the
                    // original deterministic cell count serialization.
                    context.cell_counts.emplace_hint(context.cell_counts.end(),metadata.barcode_identity,count);
                    total+=count;
                    if (context.sample_counts_enabled) context.sample_counts[metadata.sample]+=count;
                    if (context.tier_counts_enabled) {
                        for (auto first=metadata.tier_samples.begin();first!=metadata.tier_samples.end();++first) {
                            context.tier_counts.at(first->first).at(first->second)+=count;
                            for (auto second=std::next(first);second!=metadata.tier_samples.end();++second)
                                context.tier_pair_counts.at({first->first,second->first})[{first->second,second->second}]+=count;
                        }
                    }
                });
                if (total!=context.emitted) throw std::logic_error("Compact plan emission accounting mismatch");
                p08_compact_bundles+=total;
            } else {
                std::vector<const P08CellCounts*> inputs;
                for (const auto& state:states) inputs.push_back(&state.counts[mi].cell_counts);
                context.cell_counts=p08_reduce_cells(inputs,std::min<std::size_t>(32,total_threads-codec_workers));
            }
            if (!multimode) cell_counts=context.cell_counts;
            else for (const auto& [identity,count]:context.cell_counts) {
                auto scoped=identity; scoped.insert(scoped.begin(),context.name);
                cell_counts[scoped]+=count;
            }
        }
        p08_cell_reduction_wall_seconds=elapsed(cell_reduce_start);
        // This clock measures the coordinator only; full reduction wall time
        // and process-wide CPU remain separately reported.
        p08_final_reduction_cpu = p08_thread_cpu_seconds()-reduction_cpu;
        relaxed_output_reduction_seconds += elapsed(reduction_start);
        if (relaxed_reserved_counters != emitted)
            throw std::logic_error("Persistent reserved counter and output count mismatch");
        std::uint64_t physical_check = 0;
        for (std::size_t i=0; i<p08_stats.group_bundles.size(); ++i) {
            const auto n = p08_stats.group_bundles[i];
            if (n != group_statistics[i].at("physical_records").get<std::uint64_t>())
                throw std::logic_error("Persistent physical group count mismatch");
            physical_check += n;
        }
        if (physical_check != physical)
            throw std::logic_error("Persistent physical record count mismatch");
        p08_capped_groups = std::count(p08_stats.completion.begin(),
            p08_stats.completion.end(), "limit_reached");
        reading_seconds = p08_stats.input_cpu_seconds;
        assay_seconds = p08_molecular_cpu;
        assembly_seconds = p08_output_cpu;
        peak_pending_batches = p08_stats.peak_input_leases;
        peak_assay_threads = p08_options.processing_workers;
        reached_eof = true;

    } else if (relaxed_pipeline) {


        // Finalization depends only on immutable mode
        // configuration and privately owned task data.
        //
        // In particular, do not access live QC,
        // counter managers or global count maps.

        auto finalize_slice =
            [&contexts](
                std::size_t group_index,
                std::vector<SliceOutput> outputs,
                SliceCounterRanges ranges
            ) -> FinalizedSlice
        {
            const auto start = Clock::now();

            FinalizedSlice finished;

            finished.group_index = group_index;

            finished.modes.resize(
                contexts.size()
            );

            for (auto& output : outputs) {

                const auto& context =
                    *contexts.at(output.mode_index);

                auto& local =
                    finished.modes.at(
                        output.mode_index
                    );

                auto& range = ranges.at(
                    output.prepared.counter_key
                );

                if (!range.remaining || !range.next) {

                    throw std::logic_error(
                        "Output counter range exhausted"
                    );
                }

                const auto counter = range.next;

                --range.remaining;

                // Avoid overflowing the final legal
                // uint64 counter value.

                if (range.remaining) {

                    ++range.next;
                }

                auto assembled =
                    context.assembler.finalize(
                        std::move(output.prepared),
                        counter
                    );

                auto destination =
                    context.router.route(assembled);

                ++local.bundles;

                local.records +=
                    assembled.bundle.second
                    ? std::uint64_t{2}
                    : std::uint64_t{1};

                local.bases +=
                    assembled.bundle.first.sequence.size()
                    + (
                        assembled.bundle.second
                        ? assembled.bundle.second
                            ->sequence.size()
                        : 0
                    );

                ++local.cell_counts[
                    assembled.barcode_identity
                ];

                if (context.sample_counts_enabled) {

                    ++local.sample_counts[
                        assembled.sample
                    ];
                }

                if (context.tier_counts_enabled) {

                    for (
                        auto first =
                            assembled.tier_samples.begin();
                        first !=
                            assembled.tier_samples.end();
                        ++first
                    ) {

                        ++local.tier_counts[
                            first->first
                        ][
                            first->second
                        ];

                        for (
                            auto second = std::next(first);
                            second !=
                                assembled.tier_samples.end();
                            ++second
                        ) {

                            ++local.tier_pair_counts[{
                                first->first,
                                second->first
                            }][{
                                first->second,
                                second->second
                            }];
                        }
                    }
                }

                auto [it, inserted] =
                    finished.destinations.try_emplace(
                        destination.identity
                    );

                auto& batch = it->second;

                if (inserted) {

                    batch.destination =
                        std::move(destination);

                    batch.mode_index =
                        output.mode_index;

                } else {

                    const auto& existing =
                        batch.destination;

                    if (
                        batch.mode_index
                            != output.mode_index
                        || existing.mode
                            != destination.mode
                        || existing.format
                            != destination.format
                        || existing.layout
                            != destination.layout
                        || existing.files
                            != destination.files
                    ) {

                        throw std::runtime_error(
                            "Inconsistent destination "
                            "identity during output finalization"
                        );
                    }
                }

                batch.bundles.push_back(
                    std::move(assembled.bundle)
                );
            }

            // Every reserved counter must have been
            // consumed exactly once.

            for (const auto& [key, range] : ranges) {

                (void)key;

                if (range.remaining) {

                    throw std::logic_error(
                        "Unused reserved output counters"
                    );
                }
            }

            // Estimate entire FASTQ destination batches
            // before transferring them to the coordinator.

            for (
                auto& [identity, batch]
                : finished.destinations
            ) {

                (void)identity;

                if (
                    batch.destination.format
                    == OutputFormat::Fastq
                ) {

                    batch.fastq_estimate =
                        ParallelFastqEmitter<
                            RelaxedBatchPipeline<ProcessedSlice>
                        >::estimate_batch(
                            batch.bundles,
                            batch.destination.layout
                        );
                }
            }

            finished.worker_seconds =
                elapsed(start);

            return finished;
        };


        // Only the coordinator accesses global counts
        // and the transactional partition manager.

        relaxed_fastq_memory_budget =
            partition_options.buffer_memory_bytes;

        relaxed_fastq_target_bytes =
            std::min<std::size_t>(
                4ULL * 1024ULL * 1024ULL,
                std::max<std::size_t>(
                    1,
                    relaxed_fastq_memory_budget / 8
                )
            );

        relaxed_fastq_pending_limit =
            std::max<std::size_t>(
                1,
                total_threads
            );

        ParallelFastqEmitter<
            RelaxedBatchPipeline<ProcessedSlice>
        > fastq_emitter(
            *relaxed_pipeline,
            partitions,
            relaxed_fastq_target_bytes,
            relaxed_fastq_memory_budget,
            relaxed_fastq_pending_limit
        );


        auto consume_finalized =
            [&](FinalizedSlice finished)
        {
            relaxed_finalization_worker_seconds +=
                finished.worker_seconds;

            const auto reduction_start =
                Clock::now();

            std::uint64_t slice_bundles = 0;

            std::uint64_t slice_records = 0;

            std::uint64_t slice_bases = 0;

            for (
                std::size_t i = 0;
                i < contexts.size();
                ++i
            ) {

                auto& context = *contexts[i];

                const auto& local =
                    finished.modes.at(i);

                for (
                    const auto& [identity, count]
                    : local.cell_counts
                ) {

                    context.cell_counts[identity]
                        += count;

                    if (multimode) {

                        auto scoped = identity;

                        scoped.insert(
                            scoped.begin(),
                            context.name
                        );

                        cell_counts[scoped] += count;

                    } else {

                        cell_counts[identity] += count;
                    }
                }

                for (
                    const auto& [sample, count]
                    : local.sample_counts
                ) {

                    context.sample_counts[sample]
                        += count;
                }

                for (
                    const auto& [role, counts]
                    : local.tier_counts
                ) {

                    auto& target =
                        context.tier_counts.at(role);

                    for (
                        const auto& [sample, count]
                        : counts
                    ) {

                        target.at(sample) += count;
                    }
                }

                for (
                    const auto& [roles, counts]
                    : local.tier_pair_counts
                ) {

                    auto& target =
                        context.tier_pair_counts.at(
                            roles
                        );

                    for (
                        const auto& [samples, count]
                        : counts
                    ) {

                        target[samples] += count;
                    }
                }

                // context.emitted was already counted
                // during molecular QC reduction.
                // Do not count it twice.

                context.written_records +=
                    local.records;

                context.retained_bases +=
                    local.bases;

                slice_bundles += local.bundles;

                slice_records += local.records;

                slice_bases += local.bases;
            }

            const auto identifier =
                ultima
                ? expected_rg(
                    manifest.groups.at(
                        finished.group_index
                    )
                )
                : std::string{};

            std::uint64_t routed_bundles = 0;

            std::uint64_t routed_records = 0;

            for (
                const auto& [identity, batch]
                : finished.destinations
            ) {

                const auto& context =
                    *contexts.at(batch.mode_index);

                if (context.retire_by_pcr) {

                    const auto [it, inserted] =
                        pcr_by_partition.emplace(
                            identity,
                            identifier
                        );

                    if (
                        !inserted
                        && it->second != identifier
                    ) {

                        throw std::runtime_error(
                            "Multiple PCR identities map "
                            "to one partition"
                        );
                    }
                }

                routed_bundles +=
                    batch.bundles.size();

                routed_records +=
                    batch.bundles.size()
                    * (
                        batch.destination.layout
                            == OutputLayout::PairedEnd
                        ? std::uint64_t{2}
                        : std::uint64_t{1}
                    );
            }

            if (
                routed_bundles != slice_bundles
                || routed_records != slice_records
            ) {

                throw std::runtime_error(
                    "Finalized slice output count mismatch"
                );
            }

            relaxed_output_reduction_seconds +=
                elapsed(reduction_start);

            const auto write_start =
                Clock::now();

            // P07B4 retains the existing physical
            // writer. P07B5 will replace this loop
            // with partition-local fragment tasks.

            for (
                auto& [identity, batch]
                : finished.destinations
            ) {

                (void)identity;

                const auto& options =
                    contexts.at(
                        batch.mode_index
                    )->writer_options;

                if (
                    batch.destination.format
                    == OutputFormat::Fastq
                ) {

                    fastq_emitter.append_batch(
                        batch.destination,
                        options,
                        std::move(batch.bundles),
                        batch.fastq_estimate
                    );

                } else {

                    const auto alignment_start =
                        Clock::now();

                    for (const auto& bundle : batch.bundles) {

                        partitions.write(
                            batch.destination,
                            bundle
                        );
                    }

                    relaxed_alignment_submit_seconds +=
                        elapsed(alignment_start);
                }
            }

            fastq_emitter.drain_ready();

            writing_seconds +=
                elapsed(write_start);

            emitted += slice_bundles;

            written_records_total += slice_records;

            retained_bases += slice_bases;

            auto& stats =
                group_statistics.at(
                    finished.group_index
                );

            if (slice_bundles) {

                stats["emitted_bundles"] =
                    stats.value(
                        "emitted_bundles",
                        std::uint64_t{0}
                    ) + slice_bundles;
            }

            stats["retained_bases"] =
                stats.value(
                    "retained_bases",
                    std::uint64_t{0}
                ) + slice_bases;
        };


        // Include completed-but-uncollected output
        // results in the outstanding task limit.

        std::deque<
            std::future<FinalizedSlice>
        > pending_output;

        relaxed_output_pending_limit =
            std::max<std::size_t>(
                2,
                2 * total_threads
            );

        // Completion order, not submission order.
        //
        // This also handles the zero-worker pipeline:
        // coordinator_progress executes queued work.

        auto collect_output =
            [&](bool wait) -> bool
        {
            while (true) {

                for (
                    auto it = pending_output.begin();
                    it != pending_output.end();
                    ++it
                ) {

                    if (
                        it->wait_for(
                            std::chrono::milliseconds(0)
                        )
                        != std::future_status::ready
                    ) {

                        continue;
                    }

                    auto finished = it->get();

                    pending_output.erase(it);

                    consume_finalized(
                        std::move(finished)
                    );

                    return true;
                }

                if (!wait || pending_output.empty()) {

                    return false;
                }

                relaxed_pipeline
                    ->coordinator_progress();
            }
        };


        ProcessedSlice slice;

        while (relaxed_pipeline->next(slice)) {



            ++batches_processed;

            peak_batch_bundles =
                std::max<std::size_t>(
                    peak_batch_bundles,
                    slice.physical
                );

            physical += slice.physical;

            assigned += slice.assigned;

            matched_none += slice.matched_none;

            matched_one += slice.matched_one;

            matched_multiple += slice.matched_multiple;

            policy_rejected += slice.policy_rejected;

            input_qc.merge(*slice.input_qc);

            auto& stats =
                group_statistics.at(
                    slice.group_index
                );

            auto add_count =
                [](Json& doc,
                    const std::string& key,
                    std::uint64_t value) {

                    doc[key] =
                        doc.value(
                            key,
                            std::uint64_t{0}
                        ) + value;
                };

            add_count(
                stats,
                "physical_records",
                slice.physical
            );

            add_count(
                stats,
                "assigned",
                slice.assigned
            );

            for (const auto& [status, count] :
                slice.outcomes) {

                outcomes[status] += count;

                add_count(
                    stats["outcomes"],
                    status,
                    count
                );
            }

            for (
                std::size_t i = 0;
                i < contexts.size();
                ++i
            ) {

                auto& context =
                    *contexts[i];

                const auto& local =
                    slice.modes[i];

                context.qc.merge(local.qc);

                context.matched += local.matched;

                context.emitted += local.emitted;

                for (const auto& [status, count] :
                    local.outcomes) {

                    context.outcomes[status] += count;
                }

                for (
                    std::size_t j = 0;
                    j < contexts.size();
                    ++j
                ) {

                    overlap[i][j] +=
                        slice.overlap[i][j];
                }
            }


            // Reduce global counter operations from
            // one per molecule to one per distinct
            // counter key in the molecular slice.

            const auto reservation_start =
                Clock::now();

            for (
                auto& [key, range]
                : slice.counter_ranges
            ) {

                range.next = counters.reserve(
                    key,
                    range.remaining
                );

                ++relaxed_counter_reservations;

                relaxed_reserved_counters +=
                    range.remaining;
            }

            relaxed_output_reduction_seconds +=
                elapsed(reservation_start);

            if (!slice.outputs.empty()) {

                while (
                    pending_output.size()
                    >= relaxed_output_pending_limit
                ) {

                    collect_output(true);
                }

                // Capture all task-owned molecular data
                // by value. The finalizer itself refers
                // only to immutable mode components.
                //
                // A failed task aborts the unpublished
                // run; counter reservations are never
                // rolled back or reused.

                auto task =
                    [
                        finalize_slice,
                        group_index = slice.group_index,
                        outputs = std::move(slice.outputs),
                        ranges = std::move(
                            slice.counter_ranges
                        )
                    ]() mutable
                {
                    return finalize_slice(
                        group_index,
                        std::move(outputs),
                        std::move(ranges)
                    );
                };

                pending_output.push_back(
                    relaxed_pipeline->submit_downstream(
                        std::move(task)
                    )
                );

                ++relaxed_output_tasks;

                relaxed_peak_pending_output_tasks =
                    std::max(
                        relaxed_peak_pending_output_tasks,
                        pending_output.size()
                    );

            } else if (!slice.counter_ranges.empty()) {

                throw std::logic_error(
                    "Counter demand without prepared outputs"
                );
            }

            while (collect_output(false)) {
            }

            if(progress) progress->update(physical,assigned,emitted,written_records_total,false,relaxed_pipeline->exhausted_groups());

            // Preserve lifecycle progress reporting
            // without a per-record coordinator check.

            if (
                notify_progress
                && Clock::now() - last_progress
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
                    + "\nProcessed molecules: "
                    + std::to_string(physical)
                    + "\nAssigned molecules: "
                    + std::to_string(assigned)
                    + "\nAssignment percentage: "
                    + std::to_string(rate)
                    + "\nEmitted molecules: "
                    + std::to_string(emitted)
                );

                last_progress = Clock::now();
            }
        }

        while (!pending_output.empty()) {

            collect_output(true);
        }

        const auto fastq_finish_start =
            Clock::now();

        fastq_emitter.finish();

        writing_seconds +=
            elapsed(fastq_finish_start);

        relaxed_fastq_statistics =
            fastq_emitter.statistics();

        if (
            relaxed_fastq_statistics.bundles_written
                != relaxed_fastq_statistics.bundles_accepted
        ) {

            throw std::runtime_error(
                "Parallel FASTQ output accounting mismatch"
            );
        }


        if (relaxed_reserved_counters != emitted) {

            throw std::runtime_error(
                "Reserved counter and output count mismatch"
            );
        }

        assembly_seconds =
            relaxed_finalization_worker_seconds
            + relaxed_output_reduction_seconds;

    } else {

    while (!limit || physical < limit) {


        if (batch_cursor == batch.size()) {
            if(progress) progress->update(physical,assigned,emitted,written_records_total,false,reader.exhausted_groups());

            if (!refill_batch()) {

                if (pipeline) {

                    pipeline->join();

                    pipeline->check_error();
                }

                reached_eof = reader_eof;

                break;
            }
        }

        auto& evaluated =
            batch.at(batch_cursor++);

        input = std::move(evaluated.input);

        retire_completed_groups(
            input.input_group_index
        );

        if (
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
                    + "\nProcessed molecules: "
                    + std::to_string(physical)
                    + "\nAssigned molecules: "
                    + std::to_string(assigned)
                    + "\nAssignment percentage: "
                    + std::to_string(rate)
                    + "\nEmitted molecules: "
                    + std::to_string(emitted)
                );

                last_progress = Clock::now();
            }
        }

        ++physical;

        input_qc.observe(input.bundle);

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

        if (alignment_input) {

            const auto& record =
                input.bundle.streams.at(
                    manifest.required_streams.front()
                );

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

            if (ultima) {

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

        auto results =
            std::move(evaluated.results);

        std::vector<std::size_t> matching;        if (total_threads == 1 && !relaxed_order) {
            results.reserve(contexts.size());

            for (const auto& context : contexts) {

                results.push_back(
                    context->assay.process(
                        input.bundle
                    )
                );
            }

            assay_seconds += elapsed(assay_start);
        }

        if (results.size() != contexts.size()) {

            throw std::runtime_error(
                "Missing parallel assay results for "
                + input.input_group_id
            );
        }

        for (
            std::size_t i = 0;
            i < contexts.size();
            ++i
        ) {

            auto& context = *contexts[i];

            const auto& result = results.at(i);

            ++context.outcomes[
                assay_status_name(result.status)
            ];

            context.qc.observe_evaluation(result);

            if (result.assigned()) {

                ++context.matched;

                matching.push_back(i);
            }
        }

        for (const auto i : matching) {

            for (const auto j : matching) {

                ++overlap[i][j];
            }
        }

        if (matching.empty()) {

            ++matched_none;

            count_outcome(
                multimode
                ? "no_matching_mode"
                : assay_status_name(
                    results.front().status
                )
            );

            continue;
        }

        if (matching.size() == 1) {

            ++matched_one;

        } else {

            ++matched_multiple;
        }

        if (
            assignment_policy == "unique"
            && matching.size() > 1
        ) {

            ++policy_rejected;

            count_outcome("ambiguous_mode");

            continue;
        }

        if (assignment_policy == "first") {

            matching.resize(1);
        }

        count_outcome("assigned");

        ++assigned;

        increment(stats, "assigned");

        for (const auto i : matching) {

        auto& context = *contexts[i];

        const auto& result = results[i];

        const auto& assembler = context.assembler;

        const auto& router = context.router;

        const auto& writer_options =
            context.writer_options;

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
            context.retire_by_pcr
            && writer_options.format != OutputFormat::Fastq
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

        if (context.retire_by_pcr) {

            // Verify the assay's PCR assignment against
            // the physical input's validated RG.

            const auto& pcr =
                result.barcode_at("PCR");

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

        ++context.cell_counts[
            assembled.barcode_identity
        ];

        auto cell_identity =
            assembled.barcode_identity;

        if (multimode) {

            cell_identity.insert(
                cell_identity.begin(),
                context.name
            );
        }

        ++cell_counts[cell_identity];

        assembly_seconds +=
            elapsed(assembly_start);

        const auto write_start = Clock::now();

        partitions.write(
            destination,
            assembled.bundle
        );

        writing_seconds +=
            elapsed(write_start);

        ++emitted;

        ++context.emitted;

        context.qc.observe_emission(result);

        if (context.sample_counts_enabled) {

            ++context.sample_counts[assembled.sample];
        }
        if (context.tier_counts_enabled) {
            for (auto first = assembled.tier_samples.begin(); first != assembled.tier_samples.end(); ++first) {
                ++context.tier_counts.at(first->first).at(first->second);
                for (auto second = std::next(first); second != assembled.tier_samples.end(); ++second) {
                    ++context.tier_pair_counts.at({first->first, second->first})[{first->second, second->second}];
                }
            }
        }

        const auto records =
            assembled.bundle.second
            ? std::uint64_t{2}
            : std::uint64_t{1};

        written_records_total += records;

        context.written_records += records;

        const auto bases =
            assembled.bundle.first.sequence.size()
            + (
                assembled.bundle.second
                ? assembled.bundle.second->sequence.size()
                : 0
            );

        retained_bases += bases;

        context.retained_bases += bases;

        increment(stats, "emitted_bundles");

        stats["retained_bases"] =
            stats["retained_bases"]
                .get<std::uint64_t>() + bases;

        } // selected mode outputs

        if (physical % 1000000 == 0) {

            std::cerr
                << "UniDex: "
                << physical
                << " physical records; "
                << assigned
                << " assigned\n";
        }
    }

    } // ordered execution

    // When all manifest groups have been traversed,
    // the remaining partitions can be retired.
    //
    // A global record limit may stop inside a group;
    // such remaining writers are closed by finalize().

    if (pipeline) {

        pipeline->join();

        pipeline->check_error();

        peak_pending_batches =
            pipeline->peak_pending_batches();

        assay_seconds =
            assay_worker_seconds.load(
                std::memory_order_relaxed
            );
    }

    if (p08_enabled) {
        // Persistent statistics already collected after all threads joined.
    } else if (relaxed_pipeline) {

        const auto stats =
            relaxed_pipeline->statistics();

        reading_seconds =
            stats.reading_seconds;

        assay_seconds =
            stats.processing_seconds;

        peak_pending_batches =
            stats.peak_outstanding_batches;

        peak_assay_threads =
            std::max<std::size_t>(
                1,
                stats.peak_active_tasks
            );

        reached_eof =
            relaxed_pipeline->traversed_all_groups();

    } else {

        retire_completed_groups(
            reader.completed_groups()
        );
    }

    // Distinguish complete physical inputs from
    // inputs intentionally truncated for development.

    for (
        std::size_t i = 0;
        i < group_statistics.size();
        ++i
    ) {

        auto& stats = group_statistics.at(i);

        auto completion =
            p08_enabled ? p08_stats.completion.at(i)
            : relaxed_pipeline
            ? relaxed_pipeline->group_completion().at(i)
            : reader.group_completion().at(i);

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

    if(progress) {
        size_t completed=0;
        for(const auto& g:group_statistics) if(g.value("completion",std::string{})=="eof") ++completed;
        progress->update(physical,assigned,emitted,written_records_total,true,completed);
        progress->phase("finalizing");
    }
    const auto close_start = Clock::now();
    partitions.finalize();

    const double partition_finalize_seconds =
        elapsed(close_start);

    writing_seconds += partition_finalize_seconds;

    const double processing_seconds =
        elapsed(processing_start);

    const auto p08j_accounting_start = Clock::now();

    if (p08_enabled) {
        p08j_timing["post_pipeline_processing_seconds"] =
            processing_seconds
            - p08j_timing.at(
                "processing_elapsed_at_pipeline_exit_seconds"
              ).get<double>();
    }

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
        written_records_total;

    if (
        output_summary.at("bundles_written") != emitted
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

    if (cell_total != emitted) {

        throw std::runtime_error(
            "Cell read-count accounting mismatch"
        );
    }

    if (!calibration_sample)
        std::cerr << "UniDex: validating staged outputs\n";

    p08j_timing["accounting_and_cells_seconds"] =
        elapsed(p08j_accounting_start);

    const auto validation_start = Clock::now();

    // P08 direct fragment output uses independent positional rereads of
    // every staged member. The CRAM codec pool still exists until run exit.
    const auto p08_validation_workers = p08_enabled && p08_writer_threads
        ? std::min<std::size_t>({32, total_threads-codec_workers, partition_options.maximum_open_files}) : 1;
    if (!calibration_sample)
        partitions.validate_outputs(p08_validation_workers);

    validation_seconds =
        elapsed(validation_start);

    p08j_timing["output_validation_seconds"] =
        validation_seconds;

    const auto p08j_report_start = Clock::now();

    Json report = {

        {"schema_version", 1},

        {"status", "validated"},

        {"run", resolved.name},

        {"mode", mode.name},

        {"execution_engine",
            relaxed_order
            ? "relaxed_batch_pipeline"
            : (
                total_threads == 1
                ? "serial"
                : "parallel_async"
            )},

        {"publication_backend",
            partitions.publication_backend_name()},

        {"threads", total_threads},

        {"parallel_execution", {

            {"strategy",
                relaxed_order
                ? "relaxed_batch_pipeline"
                : (
                    total_threads == 1
                    ? "serial"
                    : "ordered_pipeline"
                )},

            {"configured_batch_size",
                batch_size},

            {"batches_processed",
                batches_processed},

            {"peak_batch_bundles",
                peak_batch_bundles},

            {"peak_assay_threads",
                peak_assay_threads},

            {"pipeline_chunk_size",
                total_threads > 1
                ? chunk_size : std::size_t{1}},

            {"queue_capacity_batches",
                total_threads > 1
                ? queue_capacity : std::size_t{0}},

            {"peak_pending_batches",
                peak_pending_batches},

            {"persistent_assay_workers",
                total_threads > 1
                ? assay_workers : std::size_t{0}},

            {"preserve_read_order", !relaxed_order}
        }},

        {"max_reads", limit},

        {"max_records_per_group",
            max_records_per_group},

        {"development_record_limit",
            limit > 0 || max_records_per_group > 0},

        {"reached_input_eof",
            reached_eof
            && (
                p08_enabled ? p08_capped_groups == 0
                : relaxed_pipeline
                ? relaxed_pipeline->capped_groups() == 0
                : reader.capped_groups() == 0
            )
            && (!limit || physical < limit)},

        {"traversed_all_input_groups", reached_eof},

        // Legacy fields count input/output molecular
        // bundles and remain available for compatibility.

        {"physical_records", physical},

        {"assigned", assigned},

        {"written", emitted},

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

        {"written_bundles", emitted},

        {"written_records", written_records},

        {"retained_bases", retained_bases},

        {"unique_barcode_combinations",
            cell_counts.size()},

        {"outcomes", outcomes},

        {"input_groups", group_statistics},

        {"completed_input_groups",
            p08_enabled ? p08_groups.size() - p08_capped_groups
            : relaxed_pipeline
            ? relaxed_pipeline->exhausted_groups()
            : reader.exhausted_groups()},

        {"capped_input_groups",
            p08_enabled ? p08_capped_groups
            : relaxed_pipeline
            ? relaxed_pipeline->capped_groups()
            : reader.capped_groups()},

        {"traversed_input_groups",
            p08_enabled ? p08_groups.size()
            : relaxed_pipeline
            ? (
                relaxed_pipeline->exhausted_groups()
                + relaxed_pipeline->capped_groups()
            )
            : reader.completed_groups()},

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

            {"stage_timing_semantics",
                total_threads > 1
                ? "overlapping_stages; assay_seconds_is_sum_of_worker_elapsed_time"
                : "sequential_stages"},

            {"assembly_seconds", assembly_seconds},

            {"writing_seconds", writing_seconds},
            {"partition_finalize_seconds",
                partition_finalize_seconds},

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

    const auto p08j_cell_write_start = Clock::now();

    write_json(
        partitions.staging_directory()
            / "_unidex_cell_counts.json",
        cells
    );

    p08j_timing["cell_json_write_seconds"] =
        elapsed(p08j_cell_write_start);

    if (multimode) {

        report["schema_version"] = 2;

        report["mode"] = nullptr;

        report["output_format"] = "per_mode";

        report["output_layout"] = "per_mode";

        report["partition_roles"] = nullptr;

        report["mode_assignment"] =
            assignment_policy;

        report["mode_count"] = contexts.size();

        report["mode_order"] = Json::array();

        report["modes"] = Json::object();

        std::uint64_t emitted_check = 0;

        std::uint64_t record_check = 0;

        std::uint64_t base_check = 0;

        for (const auto& context : contexts) {

            report["mode_order"].push_back(
                context->name
            );

            emitted_check += context->emitted;

            record_check +=
                context->written_records;

            base_check += context->retained_bases;

            report["modes"][context->name] = {

                {"matched_bundles",
                    context->matched},

                {"emitted_bundles",
                    context->emitted},

                {"written_records",
                    context->written_records},

                {"retained_bases",
                    context->retained_bases},

                {"unique_barcode_combinations",
                    context->cell_counts.size()},

                {"outcomes",
                    context->outcomes},

                {"partition_roles",
                    context->assembler.partition_roles()},

                {"retirement_policy",
                    context->retire_by_pcr
                    ? "manifest_pcr"
                    : "finalize_only"}
            };
        }

        if (
            emitted_check != emitted
            || record_check != written_records
            || base_check != retained_bases
        ) {

            throw std::runtime_error(
                "Multimode output accounting mismatch"
            );
        }

        report["mode_matching"] = {

            {"zero_matches", matched_none},

            {"one_match", matched_one},

            {"multiple_matches", matched_multiple},

            {"policy_rejected", policy_rejected},

            {"not_evaluated",
                physical
                - matched_none
                - matched_one
                - matched_multiple},

            {"pairwise_overlap", overlap}
        };

        report["cell_identity_scope"] = "mode";

        report["partition_retirement_policy"] =
            "per_mode";
    }


    if (relaxed_pipeline) {

        const auto scheduler =
            relaxed_pipeline->statistics();

        const auto task_stats =
            relaxed_pipeline->task_statistics();

        const auto& options =
            relaxed_pipeline->options();

        auto& parallel =
            report["parallel_execution"];

        parallel["worker_model"] =
            "shared_application_pool";

        parallel["application_workers"] =
            options.workers;

        parallel["coordinator_threads"] = 1;

        parallel["codec_workers"] =
            codec_workers;

        parallel["allocated_execution_threads"] =
            options.workers
            + codec_workers
            + 1;

        parallel["codec_queue_size_per_handle"] =
            codec_workers
            ? shared_codec_queue_size
            : 0;
        parallel["cram_finalize_worker_limit"] =
            partition_options.cram_finalize_workers;

        parallel["shared_cram_input_codecs"] =
            shared_cram_input
            && static_cast<bool>(shared_codec_pool);

        parallel["shared_cram_output_codecs"] =
            shared_cram_output
            && static_cast<bool>(shared_codec_pool);

        parallel["codec_allocation_policy"] =
            "provisional_cram_quarter_budget_destination_cap8_or16";

        if (
            options.workers
                + codec_workers + 1
            != total_threads
        ) {

            throw std::logic_error(
                "Execution thread budget mismatch"
            );
        }

        parallel["physical_batch_capacity"] =
            options.batch_capacity;

        parallel["molecular_slice_size"] =
            options.molecular_slice_size;

        parallel["peak_active_input_groups"] =
            scheduler.peak_active_groups;

        parallel["maximum_active_input_groups"] =
            options.active_groups;

        parallel["peak_active_application_tasks"] =
            task_stats.peak_active;

        parallel["task_queue_capacity"] =
            task_stats.capacity;

        parallel["peak_task_queue"] =
            task_stats.peak_queued;

        parallel["tasks_submitted"] =
            task_stats.submitted;

        parallel["tasks_completed"] =
            task_stats.completed;

        parallel["tasks_cancelled"] =
            task_stats.cancelled;

        parallel["task_submission_rejections"] =
            task_stats.rejected;

        parallel["molecular_slices_collected"] =
            scheduler.batches_processed;

        parallel["peak_pending_molecular_slices"] =
            scheduler.peak_outstanding_batches;

        parallel["output_tasks_submitted"] =
            relaxed_output_tasks;

        parallel["output_pending_task_limit"] =
            relaxed_output_pending_limit;

        parallel["peak_pending_output_tasks"] =
            relaxed_peak_pending_output_tasks;

        parallel["counter_range_reservations"] =
            relaxed_counter_reservations;

        parallel["reserved_output_counters"] =
            relaxed_reserved_counters;

        parallel["mean_counter_reservation_size"] =
            relaxed_counter_reservations
            ? (
                static_cast<double>(
                    relaxed_reserved_counters
                )
                / relaxed_counter_reservations
            )
            : 0.0;

        // Retain selected legacy report fields for
        // compatibility, with explicit semantics.

        parallel["persistent_assay_workers"] =
            options.workers;

        parallel["pipeline_chunk_size"] =
            options.molecular_slice_size;

        parallel["peak_assay_threads"] =
            task_stats.peak_active;

        parallel["legacy_worker_field_semantics"] =
            "shared application workers, not dedicated assay workers";

        report["partition_retirement_policy"] =
            "finalize_only";

        if (multimode) {

            for (const auto& context : contexts) {

                report["modes"][context->name]
                    ["retirement_policy"] =
                        "finalize_only";
            }
        }


        const auto& fastq =
            relaxed_fastq_statistics;

        report["fastq_emission"] = {

            {"strategy",
                "destination_accumulated_fragments"},

            {"target_uncompressed_bytes",
                relaxed_fastq_target_bytes},

            {"estimated_memory_budget_bytes",
                relaxed_fastq_memory_budget},

            {"memory_budget_semantics",
                "estimated_soft_output_buffer_bound"},

            {"pending_fragment_limit",
                relaxed_fastq_pending_limit},

            {"bundles_accepted",
                fastq.bundles_accepted},

            {"destination_batches_accepted",
                fastq.destination_batches_accepted},

            {"maximum_destination_batch_bundles",
                fastq.maximum_destination_batch_bundles},

            {"mean_destination_batch_bundles",
                fastq.destination_batches_accepted
                ? (
                    static_cast<double>(
                        fastq.bundles_accepted
                    )
                    / fastq.destination_batches_accepted
                )
                : 0.0},

            {"bundles_written",
                fastq.bundles_written},

            {"records_written",
                fastq.records_written},

            {"fragments_submitted",
                fastq.fragments_submitted},

            {"fragments_written",
                fastq.fragments_written},

            {"compressed_bytes",
                fastq.compressed_bytes},

            {"uncompressed_bytes",
                fastq.uncompressed_bytes},

            {"target_flushes",
                fastq.target_flushes},

            {"pressure_flushes",
                fastq.pressure_flushes},

            {"final_flushes",
                fastq.final_flushes},

            {"peak_buffered_destinations",
                fastq.peak_buffered_destinations},

            {"peak_pending_fragments",
                fastq.peak_pending_fragments},

            {"peak_estimated_bytes",
                fastq.peak_estimated_bytes}
        };

        report["timing"]
            ["alignment_submit_seconds"] =
                relaxed_alignment_submit_seconds;

        report["timing"]
            ["fastq_encoding_worker_seconds"] =
                fastq.encoding_worker_seconds;

        report["timing"]
            ["fastq_physical_write_seconds"] =
                fastq.physical_write_seconds;

        report["timing"]
            ["output_finalization_worker_seconds"] =
                relaxed_finalization_worker_seconds;

        report["timing"]
            ["output_coordinator_reduction_seconds"] =
                relaxed_output_reduction_seconds;

        report["timing"]
            ["stage_timing_semantics"] =
                "overlapping stages; molecular and finalization "
                "worker times are summed elapsed times; "
                "reading includes scheduling latency";
    }


    if (p08_enabled) {
        report["execution_engine"] = "persistent_chunk_pipeline_P08";
        auto& parallel = report["parallel_execution"];
        parallel["strategy"] = "persistent_chunk_pipeline_P08";
        parallel["worker_model"] = "dedicated_readers_fused_processing_workers";
        parallel["reader_threads"] = p08_stats.reader_threads;
        parallel["application_workers"] = p08_stats.processing_workers;
        parallel["codec_workers"] = codec_workers;
        parallel["coordinator_threads"] = 1;
        parallel["writer_threads"] = p08_writer_threads;
        parallel["bgzf_codec_workers"] = p08_bgzf_codec_workers;
        parallel["bgzf_io_helper_thread_reservation"] = p08_bgzf_io_reserve;
        parallel["validation_workers"] = p08_validation_workers;
        parallel["allocated_execution_threads"] = p08_stats.reader_threads
            + p08_stats.processing_workers + codec_workers + p08_writer_threads
            + p08_bgzf_codec_workers + p08_bgzf_io_reserve + 1;

        const auto p11_allocated =
            parallel["allocated_execution_threads"].get<std::size_t>();

        if (p11_allocated > total_threads
            || (!p11_explicit && p11_allocated != total_threads))
            throw std::logic_error(
                "Persistent execution thread budget mismatch"
            );

        if (p11_explicit) {

            parallel["allocation_policy"] =
                execution_allocation
                    ? "P11_typed_allocation"
                    : "P11_explicit_development";

            parallel["unallocated_execution_threads"] =
                total_threads - p11_allocated;
        }
        parallel["physical_batch_capacity"] = p08_options.chunk_size;
        parallel["molecular_slice_size"] = p08_options.chunk_size;
        parallel["pipeline_chunk_size"] = p08_options.chunk_size;
        parallel["persistent_assay_workers"] = p08_stats.processing_workers;
        parallel["peak_active_input_groups"] = p08_stats.peak_active_groups;
        parallel["maximum_active_input_groups"] = p08_options.reader_teams;
        parallel["peak_input_queue"] = p08_stats.peak_input_queue;
        parallel["peak_result_queue"] = p08_stats.peak_result_queue;
        parallel["peak_input_leases"] = p08_stats.peak_input_leases;
        parallel["input_pool_batches"] = p08_options.input_pool_batches;
        parallel["result_queue_batches"] = p08_options.result_queue_batches;
        parallel["queue_capacity_batches"] = p08_options.input_pool_batches;
        parallel["chunks_read"] = p08_stats.chunks_read;
        parallel["chunks_processed"] = p08_stats.chunks_processed;
        parallel["chunks_written"] = p08_stats.chunks_written;
        // Compatibility fields describe whole chunks, not scheduled futures.
        parallel["tasks_submitted"] = p08_stats.chunks_read;
        parallel["tasks_completed"] = p08_stats.chunks_written;
        parallel["tasks_cancelled"] = 0;
        parallel["task_accounting_semantics"] = "completed_whole_chunks";
        parallel["counter_range_reservations"] = relaxed_counter_reservations;
        parallel["reserved_output_counters"] = relaxed_reserved_counters;
        parallel["shared_cram_input_codecs"] = shared_cram_input && bool(shared_codec_pool);
        parallel["shared_cram_output_codecs"] = false;
        parallel["fastq_input_backend"] = "automatic_BGZF_or_zlib";
        parallel["deferred_fastq_decoding"] = p08_options.defer_fastq_decode;
        parallel["worker_preparation_tile_bundles"] = p08_tile_capacity;
        parallel["compact_plan_modes"] = p08_plan_modes;
        parallel["compact_plan_slots"] = p08_plan_slots;
        parallel["compact_plans_created"] = p08_plans_created;
        parallel["compact_plan_emitted_bundles"] = p08_compact_bundles;
        parallel["adapter_memoization_enabled"] = false;
        parallel["counter_reservation_semantics"] = "range_for_generic_or_run_mode;atomic_cell_increment_for_compact_combination";
        parallel["recycled_assay_workspace"] = true;
        parallel["memoized_prefix_hits"] = p08_memo_stats.prefix_hits;
        parallel["memoized_prefix_misses"] = p08_memo_stats.prefix_misses;
        parallel["memoized_adapter_hits"] = p08_memo_stats.adapter_hits;
        parallel["memoized_adapter_misses"] = p08_memo_stats.adapter_misses;
        parallel["move_retained_output_reads"] = true;
        parallel["cell_reduction_workers"] = std::min<std::size_t>(32,total_threads-codec_workers);
        report["partition_retirement_policy"] = "finalize_only";
        if (multimode)
            for (const auto& context : contexts)
                report["modes"][context->name]["retirement_policy"] = "finalize_only";
        report["fastq_emission"] = {
            {"strategy", p08_writer_threads ? "parallel_positional_batched_fragments" : "worker_local_chunk_fragments"},
            {"physical_write_batches", p08_writer_stats.batches},
            {"peak_buffered_encoded_bytes", p08_writer_stats.peak_buffered_bytes},
            {"peak_write_queue_batches", p08_writer_stats.peak_queue},
            {"bundles_accepted", emitted},
            {"bundles_written", emitted},
            {"records_written", written_records_total},
            {"fragments_submitted", p08_fragments},
            {"fragments_written", p08_fragments},
            {"compressed_bytes", p08_fragment_bytes},
            {"uncompressed_bytes", p08_fragment_text_bytes},
            {"memory_budget_semantics", "bounded_chunk_pool_and_result_queue; reusable_worker_buffers"}
        };
        auto& timing = report["timing"];
        timing["stage_timing_semantics"] =
            "P08: reading/assay/assembly are summed thread CPU seconds; "
            "writing/reduction/validation are elapsed wall seconds";
        timing["p08_input_cpu_seconds"] = p08_stats.input_cpu_seconds;
        timing["p08_fastq_decode_cpu_seconds"] = p08_stats.fastq_decode_cpu_seconds;
        timing["p08_worker_input_wait_seconds_sum"] = p08_stats.worker_input_wait_seconds;
        timing["p08_worker_output_wait_seconds_sum"] = p08_stats.worker_output_wait_seconds;
        timing["p08_reader_queue_wait_seconds_sum"] = p08_stats.reader_queue_wait_seconds;
        timing["p08_reader_fill_wall_seconds_by_thread"] = p08_stats.reader_fill_wall_seconds;
        timing["p08_fused_worker_cpu_seconds"] = p08_stats.worker_cpu_seconds;
        timing["p08_coordinator_cpu_seconds"] = p08_stats.consumer_cpu_seconds;
        timing["p08_molecular_and_qc_cpu_seconds"] = p08_molecular_cpu;
        timing["p08_counter_formatting_cpu_seconds"] = p08_output_cpu;
        timing["p08_encoding_cpu_seconds"] = p08_encoding_cpu;
        timing["p08_final_reduction_coordinator_cpu_seconds"] = p08_final_reduction_cpu;
        timing["p08_cell_reduction_wall_seconds"] = p08_cell_reduction_wall_seconds;
        timing["p08_writer_cpu_seconds"] = p08_writer_stats.worker_cpu;
        timing["p08_writer_drain_seconds"] = p08_writer_drain_seconds;
        timing["output_coordinator_reduction_seconds"] = relaxed_output_reduction_seconds;
    }

    p08j_timing["execution_report_seconds"] =
        elapsed(p08j_report_start)
        - p08j_timing.at(
            "cell_json_write_seconds"
          ).get<double>();

    // Archive universal molecular QC.

    const auto p08j_qc_build_start = Clock::now();

    Json molecular_qc = {

        {"schema_version", 1},

        {"run", resolved.name},

        {"input", input_qc.summary()},

        {"modes", Json::object()}
    };

    for (const auto& context : contexts) {

        auto detail = context->qc.summary();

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

        if (context->tier_counts_enabled) {
            Json tiers = Json::object();
            Json pairs = Json::array();
            for (const auto& [role, counts] : context->tier_counts) {
                std::uint64_t total = 0;
                for (const auto& [sample, count] : counts) { (void)sample; total += count; }
                if (total != context->emitted)
                    throw std::runtime_error("Tier sample count accounting mismatch: " + role);
                tiers[role] = {
                    {"sample_counts", counts}, {"total", total},
                    {"unassigned", counts.at("unassigned")},
                    {"assigned_to_sample", total - counts.at("unassigned")}
                };
            }
            for (const auto& [roles, counts] : context->tier_pair_counts) {
                std::uint64_t total = 0;
                Json cells = Json::array();
                for (const auto& [labels, count] : counts) {
                    total += count;
                    cells.push_back({{"first_sample", labels.first}, {"second_sample", labels.second}, {"bundles", count}});
                }
                if (total != context->emitted)
                    throw std::runtime_error("Cross-tier sample count accounting mismatch");
                pairs.push_back({{"first_role", roles.first}, {"second_role", roles.second}, {"total", total}, {"counts", cells}});
            }
            detail["tier_sample_statistics"] = {
                {"enabled", true}, {"population", "emitted_molecular_bundles"},
                {"total", context->emitted}, {"tiers", tiers}, {"pairwise", pairs}
            };
        }
        molecular_qc["modes"][context->name] =
            std::move(detail);
    }

    p08j_timing["molecular_qc_build_seconds"] =
        elapsed(p08j_qc_build_start);

    const auto p08j_qc_write_start = Clock::now();

    write_json(
        partitions.staging_directory()
            / "_unidex_qc.json",
        molecular_qc
    );

    p08j_timing["molecular_qc_write_seconds"] =
        elapsed(p08j_qc_write_start);

    report["qc_file"] = "_unidex_qc.json";

    report["architecture_file"] =
        "_unidex_architecture.json";

    if (calibration_sample) {
        report["status"] = "calibration_sample_complete";
        report["published"] = false;
        return report; // private staging directory is removed by calibration owner
    }
    if (!calibration_report.is_null())
        report["calibration"] = calibration_report;
    report["status"] = "complete";

    report["published"] = true;

    report["publication_condition"] =
        "Complete only with a validated, published output manifest";

    const auto p08j_execution_write_start = Clock::now();

    write_json(
        partitions.staging_directory()
            / "_unidex_execution_summary.json",
        report
    );

    p08j_timing["execution_json_write_seconds"] =
        elapsed(p08j_execution_write_start);

    std::cerr
        << "UniDex: publishing validated output\n";

    try {

        const auto p08j_publication_start = Clock::now();

        partitions.publish();

        p08j_timing["publication_seconds"] =
            elapsed(p08j_publication_start);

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

    if (p08_enabled) {

        p08j_timing["function_seconds"] =
            elapsed(start);

        p08j_timing["processing_seconds"] =
            processing_seconds;

        p08j_timing["reader_teams"] =
            p08_options.reader_teams;

        p08j_timing["reader_threads"] =
            p08_stats.reader_threads;

        p08j_timing["processing_workers"] =
            p08_options.processing_workers;

        p08j_timing["writer_threads"] =
            p08_writer_threads;

        std::cerr << "P08J_TIMING_JSON="
                  << p08j_timing.dump()
                  << '\n';
    }

    return report;
}

} // namespace unidex
