#include <CLI/CLI.hpp>
#include "unidex/index_registry.hpp"
#include "unidex/configuration.hpp"
#include "unidex/resolved_configuration.hpp"
#include "unidex/configuration_validation.hpp"
#include "unidex/read_architecture.hpp"
#include "unidex/input_inspection.hpp"
#include "unidex/input_discovery.hpp"
#include "unidex/input_preflight.hpp"
#include "unidex/serial_execution.hpp"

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

int execute_reporting_process(
    const std::string& executable,
    const std::string& script,
    const std::string& directory
)
{
    std::vector<std::string> arguments = {
        executable,
        script,
        directory
    };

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

} // anonymous namespace


int main(int argc, char** argv)
{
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

    std::uint64_t preflight_records = 1000;
    std::size_t preflight_workers = 4;
    std::size_t preflight_max_groups = 0;
    bool include_index_sequences = false;

    std::string mode_info;
    std::string run_config;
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
        run_config,
        "Run configuration JSON"
    );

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

    execute_option->excludes(show_config_option);
    execute_option->excludes(resolve_config_option);
    execute_option->excludes(validate_config_option);
    execute_option->excludes(architecture_option);
    execute_option->excludes(discovery_option);
    execute_option->excludes(preflight_option);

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
        "Override the JSON mode directory"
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

    std::vector<CLI::Option*> actions = {
        inspect_fastq_option,
        inspect_option,
        list_option,
        info_option,
        list_modes_option,
        mode_info_option,
        run_config_option
    };

    for (std::size_t i = 0; i < actions.size(); ++i) {

        for (std::size_t j = i + 1; j < actions.size(); ++j) {

            actions[i]->excludes(actions[j]);
        }
    }

    CLI11_PARSE(app, argc, argv);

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

            if (list_modes) {

                const auto names =
                    resolver.list_modes();

                if (json_output) {

                    nlohmann::json output = {

                        {"directory",
                            resolver.paths()
                                .modes_directory.string()},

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
                    << resolver.load_mode(mode_info)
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

            if (execute) {

                if (!index_directory.empty()) {

                    throw std::runtime_error(
                        "For execution, configure the index "
                        "directory in the run JSON"
                    );
                }

                nlohmann::json report;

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
                            + "\nSee the execution log "
                              "for failure details."
                        );
                    }

                    throw;
                }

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

                std::cout
                    << report.dump(4)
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

    std::cout << app.help();

    return EXIT_SUCCESS;
}
