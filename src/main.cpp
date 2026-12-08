#include <CLI/CLI.hpp>
#include "unidex/index_registry.hpp"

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

#ifndef UNIDEX_VERSION
#define UNIDEX_VERSION "unknown"
#endif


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

    CLI11_PARSE(app, argc, argv);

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
            {"development_phase", "initial_framework"},
            {"demultiplexing_implemented", false},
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
