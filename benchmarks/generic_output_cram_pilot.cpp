#include "unidex/output_assembler.hpp"
#include "unidex/alignment_reader.hpp"
#include "unidex/alignment_writer.hpp"
#include "unidex/assay_compiler.hpp"
#include "unidex/configuration.hpp"
#include "unidex/configuration_validation.hpp"
#include "unidex/output_record.hpp"

#include <chrono>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace fs = std::filesystem;

using namespace unidex;
using Json = nlohmann::json;
using Clock = std::chrono::steady_clock;


int main(int argc, char** argv)
{
    if (argc != 7) {

        std::cerr
            << "Usage: generic_output_cram_pilot "
            << "ROOT RUN.json INPUT.cram "
            << "OUTPUT.cram MAX_READS RG\n";

        return 1;
    }

    try {

        const auto root = fs::absolute(argv[1]);
        const auto run_file = fs::absolute(argv[2]);
        const auto input_path = fs::absolute(argv[3]);
        const auto output_path = fs::absolute(argv[4]);

        const auto limit = std::stoull(argv[5]);

        const std::string rg = argv[6];

        if (!limit || rg.empty()) {

            throw std::invalid_argument(
                "Positive read limit and RG required"
            );
        }

        if (fs::exists(output_path)) {

            throw std::runtime_error(
                "Output already exists"
            );
        }

        ConfigurationPaths paths;

        paths.installation_root = root;
        paths.global_config = root / "unidex.json";
        paths.modes_directory = root / "modes";

        ConfigurationResolver resolver(paths);

        const auto merged = resolver.merge_run(run_file);
        const auto resolved = resolve_configuration(merged);

        const auto validation =
            validate_configuration(resolved);

        if (!validation.passed()) {

            throw std::runtime_error(
                validation.summary().dump(2)
            );
        }

        if (resolved.modes.size() != 1) {

            throw std::runtime_error(
                "Pilot requires exactly one mode"
            );
        }

        const auto& mode = resolved.modes.front();

        if (mode.name != "sciMET_ultima_UG100") {

            throw std::runtime_error(
                "Pilot supports sciMET_ultima_UG100 only"
            );
        }

        const auto& config = mode.configuration;
        const auto& input = config.at("input");
        const auto& output = config.at("output");
        const auto& names = config.at("read_names");

        // Explicitly restrict this pilot to the
        // naming and output policies implemented here.

        if (
            input.at("format") != "cram"
            || input.at("layout") != "single_end"
            || input.at("required_streams")
                != Json::array({"R1"})
            || output.at("format") != "cram"
            || !output.at("cram").at("reference_free")
                .get<bool>()
            || output.at("partition_by")
                != Json::array({"PCR"})
            || !output.at("write_assigned").get<bool>()
            || output.value("write_failed", false)
            || output.value("write_unassigned", false)
            || output.value("write_singletons", false)
            || names.at("barcode_order")
                != Json::array({"PCR", "LIG", "TN5"})
            || names.at("barcode_separator") != "-"
            || names.at("template")
                != "{barcodes}:{counter}"
            || names.at("counter_scope")
                != "barcode_combination"
            || names.value("preserve_original_name", false)
        ) {

            throw std::runtime_error(
                "Unsupported pilot configuration"
            );
        }

        for (const auto& role : {"LIG", "TN5"}) {

            if (
                mode.barcodes.at(role)
                    .configuration.at("output_representation")
                    != "sequence"
            ) {

                throw std::runtime_error(
                    "Pilot requires corrected sequence output"
                );
            }
        }

        const auto& tags = output.at("alignment_tags");

        for (
            const auto& [tag, role]
            : std::map<std::string, std::string>{
                {"RG", "PCR"},
                {"ba", "LIG"},
                {"bb", "TN5"}
            }
        ) {

            const auto& binding = tags.at(tag);

            if (
                binding.at("source") != "barcode"
                || binding.at("id") != role
                || binding.at("representation")
                    != (tag == "RG" ? "id" : "sequence")
            ) {

                throw std::runtime_error(
                    "Unsupported pilot alignment tag binding"
                );
            }
        }

        if (tags.size() != 3) {

            throw std::runtime_error(
                "Unexpected additional alignment tags"
            );
        }

        AssayCompilerOptions compiler_options;

        compiler_options.allowed_read_groups.insert(rg);

        ExecutableAssay assay(
            compile_assay(mode, compiler_options)
        );

        AlignmentReaderOptions reader_options;

        reader_options.threads = 1;

        AlignmentReader reader(
            input_path,
            reader_options
        );

        AlignmentWriterOptions writer_options;

        writer_options.format =
            AlignmentOutputFormat::Cram;

        writer_options.compression_level =
            output.at("cram")
                .at("compression_level")
                .get<int>();

        writer_options.threads = 1;

        // Pilot uses the PCR identifier as both
        // the read group ID and sample label.

        writer_options.read_groups.emplace(rg, rg);

        AlignmentWriter writer(
            output_path,
            writer_options
        );

        OutputAssembler assembler(
            resolved.name,
            mode
        );

        OutputCounterManager counters;

        std::map<std::string, std::uint64_t>
            cell_counts;

        double assembly_seconds = 0;

        std::map<std::string, std::uint64_t>
            outcomes;

        std::uint64_t physical = 0;
        std::uint64_t assigned = 0;
        std::uint64_t retained_bases = 0;

        double read_seconds = 0;
        double assay_seconds = 0;
        double write_seconds = 0;

        const auto start = Clock::now();

        SequencingRecord record;

        while (physical < limit) {

            const auto read_start = Clock::now();

            const bool available = reader.next(record);

            read_seconds +=
                std::chrono::duration<double>(
                    Clock::now() - read_start
                ).count();

            if (!available) {
                break;
            }

            ++physical;

            const auto flags = record.alignment_flags;

            if (flags & (0x100 | 0x800)) {

                ++outcomes["excluded_alignment"];
                continue;
            }

            if (
                !(flags & 0x4)
                || (flags & 0x1)
                || (flags & 0x10)
            ) {

                throw std::runtime_error(
                    "Unsupported physical alignment flags"
                );
            }

            if (record.sequence.empty()) {

                ++outcomes["empty_sequence"];
                continue;
            }

            if (!record.qualities) {

                ++outcomes["missing_qualities"];
                continue;
            }

            SequencingBundle bundle;

            bundle.ordinal = physical;
            bundle.identity = record.name;

            bundle.streams.emplace("R1", record);

            const auto assay_start = Clock::now();

            const auto result = assay.process(bundle);

            assay_seconds +=
                std::chrono::duration<double>(
                    Clock::now() - assay_start
                ).count();

            ++outcomes[assay_status_name(result.status)];

            if (!result.assigned()) {
                continue;
            }

            const auto assembly_start =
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

            const auto write_start = Clock::now();

            writer.write(out);

            write_seconds +=
                std::chrono::duration<double>(
                    Clock::now() - write_start
                ).count();

            ++assigned;

            retained_bases += out.sequence.size();
        }

        const auto close_start = Clock::now();

        writer.close();

        write_seconds +=
            std::chrono::duration<double>(
                Clock::now() - close_start
            ).count();

        const double seconds =
            std::chrono::duration<double>(
                Clock::now() - start
            ).count();

        if (writer.records_written() != assigned) {

            throw std::runtime_error(
                "Written record count mismatch"
            );
        }

        Json report = {

            {"status", "complete"},

            {"mode", mode.name},

            {"physical_records", physical},

            {"assigned", assigned},

            {"written", writer.records_written()},

            {"retained_bases", retained_bases},

            {"unique_barcode_combinations", cell_counts.size()},

            {"outcomes", outcomes},

            {"cell_read_counts", cell_counts},

            {"output", output_path.string()},

            {"timing", {

                {"total_seconds", seconds},

                {"reading_seconds", read_seconds},

                {"assay_seconds", assay_seconds},

                {"assembly_seconds", assembly_seconds},


                {"writing_seconds", write_seconds},

                {"physical_reads_per_second",
                    physical / seconds}
            }}
        };

        std::cout << report.dump(4) << std::endl;

        return 0;

    } catch (const std::exception& error) {

        std::cerr
            << "ERROR: " << error.what()
            << std::endl;

        return 1;
    }
}
