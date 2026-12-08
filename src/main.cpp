#include <CLI/CLI.hpp>
#include <nlohmann/json.hpp>

#include <htslib/hts.h>
#include <libdeflate.h>
#include <zlib.h>

#include <cstdlib>
#include <iostream>
#include <string>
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

    CLI11_PARSE(app, argc, argv);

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
