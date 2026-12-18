#include <CLI/CLI.hpp>
#include "unidex/cli_help.hpp"
#include "unidex/index_registry.hpp"
#include "unidex/configuration.hpp"
#include "unidex/resolved_configuration.hpp"
#include "unidex/configuration_validation.hpp"
#include "unidex/read_architecture.hpp"
#include "unidex/input_inspection.hpp"
#include "unidex/input_discovery.hpp"
#include "unidex/input_preflight.hpp"
#include "unidex/serial_execution.hpp"
#include "unidex/automatic_calibration.hpp"
#include "unidex/run_paths.hpp"
#include "unidex/assay_compiler.hpp"
#include "unidex/molecular_qualification.hpp"
#include "unidex/output_compiler.hpp"
#include "unidex/partition_router.hpp"
#include <chrono>

#include <filesystem>
#include <stdexcept>
#include <nlohmann/json.hpp>

#include <htslib/hts.h>
#include <libdeflate.h>
#include <zlib.h>

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include <thread>

#include <cerrno>
#include <spawn.h>
#include "unidex/notifications.hpp"
#include <sys/wait.h>

extern char** environ;

#ifndef UNIDEX_VERSION
#define UNIDEX_VERSION "unknown"
#endif


namespace {

int execute_helper_process(
    std::vector<std::string> arguments
)
{
    const auto executable = arguments.front();

    std::vector<char*> argv;

    for (auto& argument : arguments) {

        argv.push_back(argument.data());
    }

    argv.push_back(nullptr);

    pid_t child = 0;

    posix_spawn_file_actions_t actions;

    const auto initialized =
        posix_spawn_file_actions_init(&actions);

    if (initialized) {

        return initialized;
    }

    // Reporting must not write to the execution
    // summary's machine-readable stdout.

    const auto redirected =
        posix_spawn_file_actions_adddup2(
            &actions, 2, 1
        );

    if (redirected) {

        posix_spawn_file_actions_destroy(
            &actions
        );

        return redirected;
    }

    const auto spawned = posix_spawnp(
        &child,
        executable.c_str(),
        &actions,
        nullptr,
        argv.data(),
        environ
    );

    posix_spawn_file_actions_destroy(
        &actions
    );

    if (spawned) {

        return spawned;
    }

    int status = 0;

    while (waitpid(child, &status, 0) < 0) {

        if (errno != EINTR) {

            return -1;
        }
    }

    if (WIFEXITED(status)) {

        return WEXITSTATUS(status);
    }

    return -1;
}

int execute_reporting_process(
    const std::string& executable,
    const std::string& script,
    const std::string& directory
)
{
    return execute_helper_process({
        executable, script, directory
    });
}

std::string python_executable()
{
    const char* value =
        std::getenv("UNIDEX_PYTHON");

    return value && *value
        ? value
        : "python3";
}

} // anonymous namespace


int main(int argc, char** argv)
{
    if (const int status = unidex::cli_help::dispatch(argc, argv); status >= 0) return status;

    CLI::App app{
        "UniDex: high-performance universal sequencing demultiplexer"
    };

    app.set_version_flag(
        "--version",
        std::string("UniDex ") + UNIDEX_VERSION
    );

    bool build_info = false;

    app.add_flag(
        "--build-info",
        build_info,
        "Display build and dependency information"
    );

    bool list_indexes = false;
    bool json_output = false;

    std::string index_info;
    std::string index_directory;

    std::vector<std::string> index_ids;

    auto* list_option = app.add_flag(
        "--list-indexes",
        list_indexes,
        "List standard barcode index sets"
    );

    auto* info_option = app.add_option(
        "--index-info",
        index_info,
        "Inspect a named index set or custom index file"
    );

    app.add_option(
        "--index-dir",
        index_directory,
        "Override the standard index registry directory"
    );

    app.add_flag(
        "--json",
        json_output,
        "Display inspection results as JSON"
    );

    app.add_option(
        "--index-ids",
        index_ids,
        "Inspect only the specified barcode identifiers"
    )->needs(info_option)->expected(1, -1);

    list_option->excludes(info_option);

    bool list_modes = false;
    bool show_config = false;
    bool resolve_config = false;
    bool validate_config = false;
    bool show_architecture = false;
    bool discover_input = false;
    bool preflight_input = false;

    bool execute = false;

    std::uint64_t max_records_per_group = 0;
    bool skip_calibration = false, calibration_only = false;
    std::string manual_allocation;

    std::uint64_t preflight_records = 1000;
    std::size_t preflight_workers = 4;
    std::size_t preflight_max_groups = 0;
    bool include_index_sequences = false;

    std::string mode_info;
    std::string run_config;

    std::vector<std::string> run_configs;

    std::string qualify_mode;
    std::string generate_config;
    std::string convert_config;
    std::string workbook_output;
    bool generate_mode_designer = false;
    std::string build_mode;
    std::string export_mode;
    std::string designer_platform;

    std::string qualification_output;

    std::string combined_run_name;

    int qualification_samples = 20000;

    bool compile_mode = false;

    std::size_t synthetic_molecules = 0;
    std::string global_config;
    std::string modes_directory;

    int thread_override = 0;

    auto* list_modes_option = app.add_flag(
        "--list-modes",
        list_modes,
        "List available JSON assay modes"
    );

    auto* mode_info_option = app.add_option(
        "--mode-info",
        mode_info,
        "Display an assay mode definition"
    );

    auto* run_config_option = app.add_option(
        "--run-config",
        run_configs,
        "One or more run configuration JSON or XLSX files"
    )->expected(1, -1);

    auto* generate_config_option = app.add_option(
        "--generate-config", generate_config,
        "Generate a macro-free Excel run configuration for an assay mode"
    );
    auto* convert_config_option = app.add_option(
        "--convert-config", convert_config,
        "Convert between a JSON run configuration and Excel"
    );
    auto* build_mode_option = app.add_option(
        "--build-mode", build_mode, "Build an assay mode JSON from Excel");
    auto* export_mode_option = app.add_option(
        "--export-mode", export_mode, "Export an assay mode to Excel");
    app.add_option("--platform", designer_platform,
        "Platform for a blank mode designer: illumina or ultima")
        ->needs(export_mode_option)->check(CLI::IsMember(std::vector<std::string>{"illumina", "ultima"}, CLI::ignore_case));
    app.add_option(
        "--output", workbook_output,
        "Output filename for configuration generation or conversion"
    );

    auto* qualification_option = app.add_option(
        "--qualify-mode",
        qualify_mode,
        "Qualify an assay mode or mode JSON path"
    );

    app.add_option(
        "--qualification-output",
        qualification_output,
        "Qualification output directory"
    )->needs(qualification_option);

    app.add_option(
        "--qualification-samples",
        qualification_samples,
        "Simulations per barcode error model"
    )->check(CLI::PositiveNumber)
      ->needs(qualification_option);

    app.add_option(
        "--combined-run-name",
        combined_run_name,
        "Override aggregated run name"
    )->needs(run_config_option);

    auto* compile_option = app.add_flag(
        "--compile-mode",
        compile_mode,
        "Compile assay without opening sequencing input"
    )->needs(run_config_option);

    app.add_option(
        "--synthetic-molecules",
        synthetic_molecules,
        "Synthetic molecular tests per scenario"
    )->check(CLI::PositiveNumber)
      ->needs(compile_option);



    auto* show_config_option = app.add_flag(
        "--show-config",
        show_config,
        "Display merged configuration without executing"
    )->needs(run_config_option);

    auto* resolve_config_option = app.add_flag(
        "--resolve-config",
        resolve_config,
        "Materialize defaults and resolve barcode whitelists"
    )->needs(run_config_option);

    resolve_config_option->excludes(show_config_option);

    auto* validate_config_option = app.add_flag(
        "--validate",
        validate_config,
        "Resolve configuration and perform semantic checks"
    )->needs(run_config_option);

    validate_config_option->excludes(show_config_option);
    validate_config_option->excludes(resolve_config_option);

    auto* architecture_option = app.add_flag(
        "--show-architecture",
        show_architecture,
        "Display machine-readable read architecture"
    )->needs(run_config_option);

    architecture_option->excludes(show_config_option);
    architecture_option->excludes(validate_config_option);

    auto* discovery_option = app.add_flag(
        "--discover-input",
        discover_input,
        "Discover sequencing files and construct input manifest"
    )->needs(run_config_option);

    discovery_option->excludes(show_config_option);
    discovery_option->excludes(resolve_config_option);
    discovery_option->excludes(validate_config_option);
    discovery_option->excludes(architecture_option);

    auto* preflight_option = app.add_flag(
        "--preflight-input",
        preflight_input,
        "Inspect discovered sequencing input groups"
    )->needs(run_config_option);

    preflight_option->excludes(discovery_option);
    preflight_option->excludes(show_config_option);
    preflight_option->excludes(resolve_config_option);
    preflight_option->excludes(validate_config_option);
    preflight_option->excludes(architecture_option);

    auto* execute_option = app.add_flag(
        "--execute",
        execute,
        "Execute demultiplexing and configured reporting"
    )->needs(run_config_option);

    auto* skip_option = app.add_flag("--skip-calibration", skip_calibration,
        "Use deterministic allocation without empirical calibration")->needs(execute_option);
    auto* calibration_option = app.add_flag("--calibration-only", calibration_only,
        "Evaluate allocations without producing sequencing outputs")->needs(execute_option);
    auto* allocation_option = app.add_option("--allocation", manual_allocation,
        "Reader teams,BGZF input codecs,application workers,writers")->needs(execute_option);
    skip_option->excludes(calibration_option)->excludes(allocation_option);
    calibration_option->excludes(allocation_option);
    execute_option->excludes(show_config_option);
    execute_option->excludes(resolve_config_option);
    execute_option->excludes(validate_config_option);
    execute_option->excludes(architecture_option);
    execute_option->excludes(discovery_option);
    execute_option->excludes(preflight_option);

    compile_option->excludes(execute_option);
    compile_option->excludes(show_config_option);
    compile_option->excludes(resolve_config_option);
    compile_option->excludes(validate_config_option);
    compile_option->excludes(architecture_option);
    compile_option->excludes(discovery_option);
    compile_option->excludes(preflight_option);

    app.add_option(
        "--max-reads-per-group",
        max_records_per_group,
        "Development only: limit records per physical input group"
    )->check(CLI::PositiveNumber)->needs(execute_option);

    app.add_option(
        "--preflight-records",
        preflight_records,
        "Maximum sampled bundles per input group"
    )->check(CLI::PositiveNumber)->needs(preflight_option);

    app.add_option(
        "--preflight-workers",
        preflight_workers,
        "Concurrent physical input inspection workers"
    )->check(CLI::PositiveNumber)->needs(preflight_option);

    app.add_option(
        "--preflight-max-groups",
        preflight_max_groups,
        "Maximum groups to inspect; zero means all"
    )->needs(preflight_option);

    app.add_flag(
        "--include-index-sequences",
        include_index_sequences,
        "Include complete whitelist sequences in resolved JSON"
    )->needs(resolve_config_option);

    app.add_option(
        "--global-config",
        global_config,
        "Override the global configuration file"
    );

    app.add_option(
        "--modes-dir",
        modes_directory,
        "Add a JSON mode search directory"
    );

    app.add_option(
        "--threads",
        thread_override,
        "Override total thread budget"
    )->check(CLI::PositiveNumber)->needs(run_config_option);

    std::string inspect_alignment_path;
    std::string inspect_reference;

    std::uint64_t inspect_records = 10000;

    int inspect_threads = 1;

    auto* inspect_option = app.add_option(
        "--inspect-alignment",
        inspect_alignment_path,
        "Inspect records from a BAM or CRAM input"
    );

    app.add_option(
        "--inspect-records",
        inspect_records,
        "Maximum records to inspect"
    )->check(CLI::PositiveNumber)->needs(inspect_option);

    app.add_option(
        "--inspect-threads",
        inspect_threads,
        "Alignment inspection reader threads"
    )->check(CLI::PositiveNumber)->needs(inspect_option);

    app.add_option(
        "--inspect-reference",
        inspect_reference,
        "Optional reference for CRAM decoding"
    )->needs(inspect_option);

    std::vector<std::string> inspect_fastq_specs;

    std::uint64_t fastq_record_limit = 10000;

    auto* inspect_fastq_option = app.add_option(
        "--inspect-fastq",
        inspect_fastq_specs,
        "Inspect synchronized FASTQ streams: R1=FILE I1=FILE ..."
    )->expected(1, -1);

    app.add_option(
        "--fastq-records",
        fastq_record_limit,
        "Maximum FASTQ bundles to inspect"
    )->check(CLI::PositiveNumber)
     ->needs(inspect_fastq_option);

    std::string progress_path;
    bool progress_watch=false;
    unsigned progress_refresh=60;
    auto* progress_option=app.add_option("--progress",progress_path,"Read live execution progress");
    auto* watch_option=app.add_flag("--watch",progress_watch,"Continuously monitor progress")->needs(progress_option);
    app.add_option("--interval",progress_refresh,"Monitor refresh seconds")->check(CLI::PositiveNumber)->needs(watch_option);
    std::vector<CLI::Option*> actions = {
        progress_option,
        inspect_fastq_option,
        inspect_option,
        list_option,
        info_option,
        list_modes_option,
        mode_info_option,
        qualification_option,
        generate_config_option,
        convert_config_option,
        build_mode_option, export_mode_option,
        run_config_option
    };

    for (std::size_t i = 0; i < actions.size(); ++i) {

        for (std::size_t j = i + 1; j < actions.size(); ++j) {

            actions[i]->excludes(actions[j]);
        }
    }

    // Normalize an omitted optional export argument before CLI11 validation.
    // The empty-value marker cannot be a valid mode name or JSON path.
    std::vector<std::string> normalized;
    normalized.reserve(static_cast<std::size_t>(argc) * 2);
    normalized.emplace_back(argv[0]);
    bool end_options = false;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        normalized.push_back(arg);
        if (arg == "--") end_options = true;
        if (!end_options && arg == "--export-mode" &&
            (i + 1 == argc || std::string(argv[i+1]).starts_with("--"))) {
            normalized.emplace_back("/:");
        }
    }
    std::vector<char*> normalized_argv;
    for (auto& value : normalized) normalized_argv.push_back(value.data());
    normalized_argv.push_back(nullptr);
    CLI11_PARSE(app, static_cast<int>(normalized.size()), normalized_argv.data());
    if(!progress_path.empty()) return unidex::monitor_progress(progress_path,progress_watch,progress_refresh);
    if (allocation_option->count() && manual_allocation.empty()) {
        std::cerr << "ERROR: --allocation requires four integers\n";
        return EXIT_FAILURE;
    }
    if (export_mode == "/:") {
        generate_mode_designer = true;
        export_mode.clear();
    }

    if (generate_mode_designer && designer_platform.empty()) {
        std::cerr << "ERROR: Blank --export-mode requires --platform illumina or ultima\n";
        return EXIT_FAILURE;
    }
    if (!designer_platform.empty() && !generate_mode_designer) {
        std::cerr << "ERROR: --platform is only for blank --export-mode; existing modes determine their own platform\n";
        return EXIT_FAILURE;
    }
    if (!workbook_output.empty() && generate_config.empty() && convert_config.empty()
        && !generate_mode_designer && build_mode.empty() && export_mode.empty()) {
        std::cerr << "ERROR: --output requires a configuration or mode designer action\n";
        return EXIT_FAILURE;
    }
    if (!run_configs.empty()) {

        run_config = run_configs.front();
    }

    if (!inspect_fastq_specs.empty()) {

        try {

            std::vector<
                unidex::InputStreamSpec
            > streams;

            for (
                const auto& spec
                : inspect_fastq_specs
            ) {

                const auto split =
                    spec.find('=');

                if (
                    split == std::string::npos
                    || split == 0
                    || split + 1 == spec.size()
                ) {

                    throw std::runtime_error(
                        "Expected STREAM=FILE: " + spec
                    );
                }

                streams.push_back({

                    spec.substr(0, split),

                    spec.substr(split + 1),

                    unidex::InputRecordFormat::Fastq
                });
            }

            const auto result =
                unidex::inspect_fastq_streams(
                    streams,
                    fastq_record_limit
                );

            std::cout
                << result.dump(4)
                << '\n';

            return EXIT_SUCCESS;

        } catch (const std::exception& error) {

            std::cerr
                << "ERROR: "
                << error.what()
                << '\n';

            return EXIT_FAILURE;
        }
    }

    if (!inspect_alignment_path.empty()) {

        try {

            unidex::AlignmentReaderOptions options;

            options.reference =
                inspect_reference;

            options.threads =
                inspect_threads;

            const auto result =
                unidex::inspect_alignment(
                    inspect_alignment_path,
                    inspect_records,
                    options
                );

            std::cout
                << result.dump(4)
                << '\n';

            return EXIT_SUCCESS;

        } catch (const std::exception& error) {

            std::cerr
                << "ERROR: "
                << error.what()
                << '\n';

            return EXIT_FAILURE;
        }
    }

    if (
        list_modes
        || !mode_info.empty()
        || !run_config.empty()
        || !qualify_mode.empty()
        || !generate_config.empty()
        || !convert_config.empty()
        || generate_mode_designer || !build_mode.empty() || !export_mode.empty()
    ) {

        try {

            namespace fs = std::filesystem;

            const char* root =
                std::getenv("UNIDEX_ROOT");

            unidex::ConfigurationPaths paths;

            paths.installation_root =
                root && *root
                ? fs::path(root)
                : fs::canonical("/proc/self/exe")
                    .parent_path()
                    .parent_path();

            paths.global_config = global_config;

            paths.modes_directory = modes_directory;

            unidex::ConfigurationResolver resolver(
                paths
            );

            if (generate_mode_designer || !build_mode.empty() || !export_mode.empty()) {
                std::vector<std::string> args = {
                    python_executable(),
                    (paths.installation_root / "configuration" / "mode_designer.py").string(),
                    "--unidex", fs::canonical("/proc/self/exe").string(),
                    "--global-config", resolver.paths().global_config.string()
                };
                if (!modes_directory.empty()) args.insert(args.end(), {"--modes-dir", modes_directory});
                if (!index_directory.empty()) args.insert(args.end(), {"--index-dir", index_directory});
                if (!workbook_output.empty()) args.insert(args.end(), {"--output", workbook_output});
                if (generate_mode_designer) args.insert(args.end(), {"--generate", "--platform", designer_platform});
                else if (!build_mode.empty()) args.insert(args.end(), {"--build", build_mode});
                else {
                    const auto path = fs::path(export_mode);
                    const bool explicit_path = path.extension() == ".json";
                    args.insert(args.end(), {"--export", resolver.mode_path(
                        explicit_path ? path.stem().string() : export_mode,
                        explicit_path ? path : fs::path{}).string()});
                }
                return execute_helper_process(args) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
            }

            if (!generate_config.empty() || !convert_config.empty()) {
                std::vector<std::string> args = {
                    python_executable(),
                    (paths.installation_root / "configuration" / "excel_config.py").string(),
                    generate_config.empty() ? "--convert" : "--generate",
                    generate_config.empty() ? convert_config : generate_config,
                    "--unidex", fs::canonical("/proc/self/exe").string(),
                    "--modes-dir", resolver.paths().modes_directory.string(),
                    "--global-config", resolver.paths().global_config.string()
                };
                if (!index_directory.empty()) {
                    args.insert(args.end(), {"--index-dir", index_directory});
                }
                if (!workbook_output.empty()) {
                    args.insert(args.end(), {"--output", workbook_output});
                }
                return execute_helper_process(args) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
            }

            if (!qualify_mode.empty()) {

                const auto script =
                    paths.installation_root
                    / "qualification"
                    / "qualify_mode.py";

                std::vector<std::string> args = {

                    python_executable(),
                    script.string(),
                    resolver.mode_path(
                        fs::path(qualify_mode).extension() == ".json"
                            ? fs::path(qualify_mode).stem().string() : qualify_mode,
                        fs::path(qualify_mode).extension() == ".json"
                            ? fs::path(qualify_mode) : fs::path{}
                    ).string(),
                    "--unidex",
                    fs::canonical("/proc/self/exe").string(),
                    "--modes-dir",
                    resolver.paths().modes_directory.string(),
                    "--global-config",
                    resolver.paths().global_config.string(),
                    "--samples",
                    std::to_string(qualification_samples)
                };

                if (!qualification_output.empty()) {

                    args.push_back("--output");
                    args.push_back(qualification_output);
                }

                return execute_helper_process(args) == 0
                    ? EXIT_SUCCESS
                    : EXIT_FAILURE;
            }

            auto is_workbook = [](const std::string& path) {
                const auto ext = fs::path(path).extension().string();
                return ext == ".xlsx" || ext == ".XLSX";
            };
            bool prepare_config =
                run_configs.size() > 1 || is_workbook(run_config);

            if (run_configs.size() == 1 && !is_workbook(run_config)) {

                const auto original =
                    unidex::load_json_file(run_config);

                const auto annotations =
                    original.value(
                        "annotations",
                        nlohmann::json::object()
                    );

                prepare_config =
                    original.contains("sample_id")
                    || (
                        annotations.value("enabled", false)
                        && (
                            annotations.contains("samples")
                            || (
                                annotations.contains("file")
                                && !annotations.at("file").is_null()
                                && !annotations.contains(
                                    "legacy_assignments"
                                )
                            )
                        )
                    );
            }

            if (prepare_config) {

                const auto stamp =
                    std::chrono::system_clock::now()
                        .time_since_epoch().count();

                const auto generated =
                    fs::absolute(run_config)
                        .parent_path()
                    / (
                        fs::path(run_config).stem().string()
                        + ".combined."
                        + std::to_string(stamp)
                        + ".json"
                    );

                std::vector<std::string> args = {

                    python_executable(),

                    (
                        paths.installation_root
                        / "configuration"
                        / "aggregate_runs.py"
                    ).string()
                };

                for (const auto& config : run_configs) {

                    args.push_back(
                        fs::absolute(config).string()
                    );
                }

                args.insert(args.end(), {

                    "--output", generated.string(),

                    "--unidex",
                    fs::canonical("/proc/self/exe").string(),

                    "--modes-dir",
                    resolver.paths().modes_directory.string(),

                    "--global-config",
                    resolver.paths().global_config.string()
                });

                if (!index_directory.empty()) {
                    args.insert(args.end(), {"--index-dir", index_directory});
                }
                if (!combined_run_name.empty()) {

                    args.push_back("--run-name");
                    args.push_back(combined_run_name);
                }

                if (execute_helper_process(args) != 0) {

                    throw std::runtime_error(
                        "Run configuration aggregation failed"
                    );
                }

                run_config = generated.string();

                std::cerr
                    << "UniDex: Using generated configuration: "
                    << run_config << '\n';
            }

            if (list_modes) {

                const auto names =
                    resolver.list_modes();

                if (json_output) {

                    std::vector<std::string> directories;
                    for (const auto& directory : resolver.mode_directories())
                        directories.push_back(directory.string());
                    nlohmann::json output = {

                        {"directory",
                            resolver.paths()
                                .modes_directory.string()},

                        {"directories", directories},
                        {"count", names.size()},

                        {"modes", names}
                    };

                    std::cout
                        << output.dump(4)
                        << '\n';

                } else {

                    for (const auto& name : names) {

                        std::cout
                            << name
                            << '\n';
                    }
                }

                return EXIT_SUCCESS;
            }

            if (!mode_info.empty()) {

                std::cout
                    << resolver.load_mode(
                        fs::path(mode_info).extension() == ".json"
                            ? fs::path(mode_info).stem().string() : mode_info,
                        fs::path(mode_info).extension() == ".json"
                            ? fs::path(mode_info) : fs::path{}
                    )
                        .dump(4)
                    << '\n';

                return EXIT_SUCCESS;
            }

            if (
                !show_config
                && !resolve_config
                && !validate_config
                && !show_architecture
                && !discover_input
                && !preflight_input
                && !execute
                && !compile_mode
            ) {

                throw std::runtime_error(
                    "Use --execute to run demultiplexing "
                    "or --show-config to inspect configuration."
                );
            }

            nlohmann::json overrides =
                nlohmann::json::object();

            if (thread_override > 0) {

                overrides["processing"]["threads"] =
                    thread_override;
            }

            const auto merged =
                resolver.merge_run(
                    run_config,
                    overrides
                );

            if (compile_mode) {

                const auto resolved =
                    unidex::resolve_configuration(
                        merged, index_directory
                    );

                const auto validation =
                    unidex::validate_configuration(
                        resolved
                    );

                if (!validation.passed()) {

                    throw std::runtime_error(
                        validation.summary().dump(2)
                    );
                }

                nlohmann::json modes =
                    nlohmann::json::array();

                for (const auto& mode : resolved.modes) {

                    unidex::AssayCompilerOptions compiler;

                    if (synthetic_molecules) {

                        compiler.allowed_read_groups.insert(
                            "QUALIFICATION_RG"
                        );
                    }

                    const auto assay =
                        unidex::compile_assay(mode, compiler);

                    unidex::OutputAssembler assembler(
                        resolved.name, mode
                    );

                    unidex::PartitionRouter router(
                        resolved.name, mode
                    );

                    auto detail =
                        unidex::describe_compiled_assay(
                            assay
                        );

                    if (synthetic_molecules) {

                        detail["molecular_qualification"] =
                            unidex::qualify_molecules(
                                mode,
                                synthetic_molecules
                            );
                    }

                    modes.push_back(std::move(detail));
                }

                std::cout << nlohmann::json({
                    {"passed", true},
                    {"scope", "assay_assembler_router_compilation"},
                    {"modes", modes}
                }).dump(4) << '\n';

                return EXIT_SUCCESS;
            }

            if (execute) {

                if (!index_directory.empty()) {

                    throw std::runtime_error(
                        "For execution, configure the index "
                        "directory in the run JSON"
                    );
                }

                nlohmann::json report;

                using P08JCliClock =
                    std::chrono::steady_clock;

                const auto p08j_cli_execute_start =
                    P08JCliClock::now();

                auto p08j_cli_elapsed =
                    [](const auto& start) {
                        return std::chrono::duration<double>(
                            P08JCliClock::now() - start
                        ).count();
                    };

                unidex::ProgressReporter progress;
                if(!calibration_only && !merged.modes.empty()) {
                    const auto& cfg=merged.modes.front().configuration;
                    const auto paths=unidex::resolve_run_paths(cfg,merged.name,merged.installation_root);
                    progress.initialize(std::filesystem::weakly_canonical(paths.output_directory),merged.name,cfg.value("progress",nlohmann::json::object()));
                }
                try {

                    report =
                        unidex::execute_with_calibration(
                            merged, max_records_per_group,
                            skip_calibration, calibration_only, manual_allocation, progress.enabled()? &progress : nullptr
                        );
                    if (calibration_only) {
                        std::cout << report.dump(4) << '\n';
                        return EXIT_SUCCESS;
                    }

                    progress.finish(true);
                } catch (...) {
                    try { throw; } catch(const std::exception& e) { progress.finish(false,e.what()); }
                    catch(...) { progress.finish(false,"unknown execution error"); }

                    if (!calibration_only && !merged.modes.empty()) {

                        unidex::notify_slack(
                            merged.installation_root,
                            merged.modes.front().configuration,
                            "failure",
                            "*UniDex failed: "
                            + merged.name + "*"
                            + "\nSee the execution log "
                              "for failure details."
                        );
                    }

                    throw;
                }

                const double p08j_cli_execute_seconds =
                    p08j_cli_elapsed(p08j_cli_execute_start);

                const auto p08j_cli_reporting_start =
                    P08JCliClock::now();

                // Run post-publication reporting.

                try {

                    const char* configured_python =
                        std::getenv("UNIDEX_PYTHON");

                    const std::string python =
                        configured_python
                        && *configured_python
                        ? configured_python
                        : "python3";

                    const auto script =
                        paths.installation_root
                        / "reporting"
                        / "post_execution.py";

                    const int status =
                        execute_reporting_process(
                            python,
                            script.string(),
                            report.at(
                                "output_directory"
                            ).get<std::string>()
                        );

                    report["post_execution"] = {

                        {"exit_status", status},

                        {"status",
                            status == 0
                            ? "finished"
                            : "warning"}
                    };

                    if (status != 0) {

                        std::cerr
                            << "WARNING: UniDex reporting "
                            << "did not complete successfully; "
                            << "molecular outputs remain valid"
                            << '\n';
                    }

                } catch (
                    const std::exception& error
                ) {

                    std::cerr
                        << "WARNING: Reporting failure: "
                        << error.what()
                        << '\n';

                    report["post_execution"] = {

                        {"status", "warning"}
                    };
                }

                const double p08j_cli_reporting_seconds =
                    p08j_cli_elapsed(p08j_cli_reporting_start);

                const auto p08j_cli_report_write_start =
                    P08JCliClock::now();

                std::cout
                    << report.dump(4)
                    << '\n';

                std::cout.flush();

                const double p08j_cli_report_write_seconds =
                    p08j_cli_elapsed(
                        p08j_cli_report_write_start
                    );

                nlohmann::json p08j_cli_timing = {
                    {
                        "execute_serial_seconds",
                        p08j_cli_execute_seconds
                    },
                    {
                        "post_execution_reporting_seconds",
                        p08j_cli_reporting_seconds
                    },
                    {
                        "final_report_write_seconds",
                        p08j_cli_report_write_seconds
                    },
                    {
                        "cli_execute_block_seconds",
                        p08j_cli_elapsed(
                            p08j_cli_execute_start
                        )
                    }
                };

                std::cerr
                    << "P08J_CLI_TIMING_JSON="
                    << p08j_cli_timing.dump()
                    << '\n';

                return EXIT_SUCCESS;
            }

            if (preflight_input) {

                const auto manifest =
                    unidex::discover_input(merged);

                unidex::InputPreflightOptions options;

                options.records_per_group =
                    preflight_records;

                options.workers =
                    preflight_workers;

                options.max_groups =
                    preflight_max_groups;

                const auto report =
                    unidex::preflight_input(
                        merged,
                        manifest,
                        options
                    );

                std::cout
                    << report.dump(4)
                    << '\n';

                return report.at("passed").get<bool>()
                    ? EXIT_SUCCESS
                    : EXIT_FAILURE;

            } else if (discover_input) {

                const auto manifest =
                    unidex::discover_input(merged);

                std::cout
                    << manifest.summary().dump(4)
                    << '\n';

                return EXIT_SUCCESS;

            } else if (show_architecture) {

                if (resolve_config) {

                    const auto resolved =
                        unidex::resolve_configuration(
                            merged,
                            index_directory
                        );

                    std::cout
                        << unidex::describe_architecture(
                            resolved
                        ).dump(4)
                        << '\n';

                } else {

                    std::cout
                        << unidex::describe_architecture(
                            merged
                        ).dump(4)
                        << '\n';
                }

                return EXIT_SUCCESS;

            } else if (validate_config) {

                const auto resolved =
                    unidex::resolve_configuration(
                        merged,
                        index_directory
                    );

                const auto report =
                    unidex::validate_configuration(
                        resolved
                    );

                auto output = report.summary();

                output["run"] = resolved.name;

                output["mode_count"] =
                    resolved.modes.size();

                std::cout
                    << output.dump(4)
                    << '\n';

                return report.passed()
                    ? EXIT_SUCCESS
                    : EXIT_FAILURE;

            } else if (resolve_config) {

                const auto resolved =
                    unidex::resolve_configuration(
                        merged,
                        index_directory
                    );

                std::cout
                    << resolved.summary(
                        include_index_sequences
                    ).dump(4)
                    << '\n';

            } else {

                std::cout
                    << merged.summary().dump(4)
                    << '\n';
            }

            return EXIT_SUCCESS;

        } catch (const std::exception& error) {

            std::cerr
                << "ERROR: "
                << error.what()
                << '\n';

            return EXIT_FAILURE;
        }
    }

    if (list_indexes || !index_info.empty()) {

        try {

            namespace fs = std::filesystem;

            if (index_directory.empty()) {

                const char* root =
                    std::getenv("UNIDEX_ROOT");

                fs::path installation;

                if (root && *root) {

                    installation = root;

                } else {

                    installation =
                        fs::canonical("/proc/self/exe")
                          .parent_path()
                          .parent_path();
                }

                index_directory =
                    (installation / "indexes").string();
            }

            unidex::IndexRegistry registry(
                index_directory
            );

            if (list_indexes) {

                const auto names =
                    registry.list_indexes();

                if (json_output) {

                    nlohmann::json result = {
                        {"directory",
                            registry.directory().string()},
                        {"index_sets", names},
                        {"count", names.size()}
                    };

                    std::cout << result.dump(4)
                              << '\n';

                } else {

                    for (const auto& name : names) {

                        std::cout << name
                                  << '\n';
                    }
                }

                return EXIT_SUCCESS;
            }

            unidex::IndexLoadOptions options;

            if (index_ids.empty()) {

                options.indexes = {index_info};

            } else {

                options.indexes = {
                    unidex::IndexSelection(
                        index_info,
                        index_ids
                    )
                };
            }

            const auto indexes =
                registry.load(options);

            const auto summary =
                indexes.summary();

            if (json_output) {

                std::cout << summary.dump(4)
                          << '\n';

            } else {

                std::cout
                    << "Index set: "
                    << index_info
                    << '\n';

                std::cout
                    << "Unique sequences: "
                    << indexes.entries.size()
                    << '\n';

                std::cout
                    << "Duplicate entries: "
                    << indexes.duplicate_entries
                    << '\n';

                std::cout << "Barcode lengths:\n";

                for (
                    const auto& [length, count]
                    : indexes.length_counts
                ) {

                    std::cout
                        << "  "
                        << length
                        << " bp: "
                        << count
                        << '\n';
                }

                std::cout
                    << "Complete identifiers: "
                    << (indexes.has_complete_ids()
                        ? "yes" : "no")
                    << '\n';

                std::cout
                    << "Unique local identifiers: "
                    << (indexes.has_unique_local_ids()
                        ? "yes" : "no")
                    << '\n';

                std::cout
                    << "GC fraction: "
                    << summary.at("gc_fraction")
                    << '\n';
            }

            return EXIT_SUCCESS;

        } catch (const std::exception& error) {

            std::cerr
                << "ERROR: "
                << error.what()
                << '\n';

            return EXIT_FAILURE;
        }
    }

    if (build_info) {

        auto* compressor = libdeflate_alloc_compressor(2);

        const bool libdeflate_available =
            compressor != nullptr;

        if (compressor != nullptr) {
            libdeflate_free_compressor(compressor);
        }

        const char* root = std::getenv("UNIDEX_ROOT");

        nlohmann::json info = {
            {"program", "UniDex"},
            {"version", UNIDEX_VERSION},
            {"development_phase", "parallel_execution"},
            {"demultiplexing_implemented", true},
            {"execution_engine", "serial_and_parallel_async"},
            {"parallel_execution_implemented", true},
            {"compiler", __VERSION__},
            {"cpp_standard", __cplusplus},
            {"htslib_version", hts_version()},
            {"zlib_version", zlibVersion()},
            {"libdeflate_available", libdeflate_available},
            {"hardware_concurrency",
                std::thread::hardware_concurrency()},
            {"installation_root", root ? root : ""}
        };

        std::cout << info.dump(4) << '\n';

        return libdeflate_available
            ? EXIT_SUCCESS
            : EXIT_FAILURE;
    }

    std::cout << unidex::cli_help::overview;

    return EXIT_SUCCESS;
}
