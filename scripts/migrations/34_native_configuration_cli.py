from pathlib import Path

path = Path("src/main.cpp")
text = path.read_text()


def replace(old, new):

    global text

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    text = text.replace(old, new, 1)


replace(
    '#include "unidex/serial_execution.hpp"',
    '''#include "unidex/serial_execution.hpp"
#include "unidex/assay_compiler.hpp"
#include "unidex/output_compiler.hpp"
#include "unidex/partition_router.hpp"
#include <chrono>'''
)

replace(
    '''int execute_reporting_process(
    const std::string& executable,
    const std::string& script,
    const std::string& directory
)
{
    std::vector<std::string> arguments = {
        executable,
        script,
        directory
    };''',
    '''int execute_helper_process(
    std::vector<std::string> arguments
)
{
    const auto executable = arguments.front();'''
)

replace(
    '''} // anonymous namespace


int main''',
    '''int execute_reporting_process(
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


int main'''
)

replace(
    "    std::string run_config;",
    '''    std::string run_config;

    std::vector<std::string> run_configs;

    std::string qualify_mode;

    std::string qualification_output;

    std::string combined_run_name;

    int qualification_samples = 20000;

    bool compile_mode = false;'''
)

replace(
    '''        run_config,
        "Run configuration JSON"
    );''',
    '''        run_configs,
        "One or more run configuration JSON files"
    )->expected(1, -1);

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

    execute_option_unused:
    ;
'''
)

# Remove the placeholder label; exclusion settings
# are added after the existing options are declared.

text = text.replace(
    "    execute_option_unused:\n    ;\n",
    ""
)

replace(
    '''    execute_option->excludes(preflight_option);''',
    '''    execute_option->excludes(preflight_option);

    compile_option->excludes(execute_option);
    compile_option->excludes(show_config_option);
    compile_option->excludes(resolve_config_option);
    compile_option->excludes(validate_config_option);
    compile_option->excludes(architecture_option);
    compile_option->excludes(discovery_option);
    compile_option->excludes(preflight_option);'''
)

replace(
    '''        mode_info_option,
        run_config_option''',
    '''        mode_info_option,
        qualification_option,
        run_config_option'''
)

replace(
    '''    CLI11_PARSE(app, argc, argv);''',
    '''    CLI11_PARSE(app, argc, argv);

    if (!run_configs.empty()) {

        run_config = run_configs.front();
    }'''
)

replace(
    '''        || !run_config.empty()
    ) {''',
    '''        || !run_config.empty()
        || !qualify_mode.empty()
    ) {'''
)

replace(
    '''            if (list_modes) {''',
    '''            if (!qualify_mode.empty()) {

                const auto script =
                    paths.installation_root
                    / "qualification"
                    / "qualify_mode.py";

                std::vector<std::string> args = {

                    python_executable(),
                    script.string(),
                    qualify_mode,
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

            bool prepare_config =
                run_configs.size() > 1;

            if (run_configs.size() == 1) {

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
                    << run_config << '\\\\n';
            }

            if (list_modes) {'''
)

replace(
    '''                && !execute
            ) {''',
    '''                && !execute
                && !compile_mode
            ) {'''
)

replace(
    '''            if (execute) {''',
    '''            if (compile_mode) {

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

                    const auto assay =
                        unidex::compile_assay(mode);

                    unidex::OutputAssembler assembler(
                        resolved.name, mode
                    );

                    unidex::PartitionRouter router(
                        resolved.name, mode
                    );

                    modes.push_back(
                        unidex::describe_compiled_assay(
                            assay
                        )
                    );
                }

                std::cout << nlohmann::json({
                    {"passed", true},
                    {"scope", "assay_assembler_router_compilation"},
                    {"modes", modes}
                }).dump(4) << '\\\\n';

                return EXIT_SUCCESS;
            }

            if (execute) {'''
)

path.write_text(text)

print("NATIVE_CONFIGURATION_CLI=PASS")
