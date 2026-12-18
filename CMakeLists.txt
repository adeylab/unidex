cmake_minimum_required(VERSION 3.20)

project(
    unidex
    VERSION 2.0.0
    DESCRIPTION "High-performance universal sequencing demultiplexer"
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Dependencies
find_package(Threads REQUIRED)
find_package(PkgConfig REQUIRED)
find_package(nlohmann_json CONFIG REQUIRED)
find_package(CLI11 CONFIG REQUIRED)

pkg_check_modules(
    HTSLIB REQUIRED IMPORTED_TARGET htslib
)

pkg_check_modules(
    LIBDEFLATE REQUIRED IMPORTED_TARGET libdeflate
)

pkg_check_modules(
    ZLIB REQUIRED IMPORTED_TARGET zlib
)

# Shared dependency definitions
add_library(unidex_dependencies INTERFACE)

target_link_libraries(
    unidex_dependencies
    INTERFACE
        Threads::Threads
        nlohmann_json::nlohmann_json
        CLI11::CLI11
        PkgConfig::HTSLIB
        PkgConfig::LIBDEFLATE
        PkgConfig::ZLIB
)

# Core UniDex library

add_library(
    unidex_core STATIC
    src/index_registry.cpp
    src/configuration.cpp
    src/resolved_configuration.cpp
    src/run_paths.cpp
    src/configuration_validation.cpp
    src/read_architecture.cpp
    src/alignment_reader.cpp
    src/input_inspection.cpp
    src/fastq_reader.cpp
    src/sequencing_bundle.cpp
    src/sequencing_batch.cpp
    src/sequencing_batch_pool.cpp
    src/physical_group_batch_reader.cpp
    src/input_discovery.cpp
    src/ultima_discovery.cpp
    src/input_preflight.cpp
    src/serial_execution.cpp
    src/resource_planner.cpp
    src/qc_collector.cpp
    src/output_record.cpp
    src/bundle_codec.cpp
    src/molecular_spool.cpp
    src/barcode_representation.cpp
    src/output_assembler.cpp
    src/partition_router.cpp
    src/partition_writer.cpp
    src/partition_manager.cpp
    src/output_compiler.cpp
    src/output_validation.cpp
    src/fastq_writer.cpp
    src/fastq_format.cpp
    src/fastq_fragment.cpp
    src/alignment_writer.cpp
    src/unified_output_writer.cpp
    src/nucleotide_encoding.cpp
    src/barcode_distance.cpp
    src/barcode_matcher.cpp
    src/barcode_neighborhood.cpp
    src/precomputed_barcode_matcher.cpp
    src/adaptive_barcode_matcher.cpp
    src/adapter_matcher.cpp
    src/adapter_matcher_optimized.cpp
    src/joint_read_parser.cpp
    src/joint_read_parser_fast.cpp
    src/read_trimmer.cpp
    src/executable_assay.cpp
    src/assay_compiler.cpp
)

target_include_directories(
    unidex_core
    PUBLIC
        ${PROJECT_SOURCE_DIR}/include
)

target_link_libraries(
    unidex_core
    PUBLIC
        unidex_dependencies
)

target_compile_options(
    unidex_core
    PRIVATE
        -Wall
        -Wextra
        -Wpedantic
)

# Main executable
add_executable(
    unidex
    src/main.cpp
)

target_include_directories(
    unidex
    PRIVATE
        ${PROJECT_SOURCE_DIR}/include
)

target_link_libraries(
    unidex
    PRIVATE
        unidex_core
)

target_compile_definitions(
    unidex
    PRIVATE
        UNIDEX_VERSION="${PROJECT_VERSION}-rc4"
)

target_compile_options(
    unidex
    PRIVATE
        -Wall
        -Wextra
        -Wpedantic
)

install(
    TARGETS unidex
    RUNTIME DESTINATION bin
)

# Testing
include(CTest)

if(BUILD_TESTING)

    find_package(Catch2 3 CONFIG REQUIRED)

    add_executable(
        unidex_tests
        tests/unit/test_dependencies.cpp
        tests/unit/test_resource_planner.cpp
        tests/unit/test_index_registry.cpp
        tests/unit/test_configuration.cpp
        tests/unit/test_resolved_configuration.cpp
        tests/unit/test_alignment_reader.cpp
        tests/unit/test_fastq_reader.cpp
        tests/unit/test_sequencing_batch.cpp
        tests/unit/test_sequencing_batch_pool.cpp
        tests/unit/test_physical_group_batch_reader.cpp
        tests/unit/test_output_writers.cpp
        tests/unit/test_fastq_fragment.cpp
        tests/unit/test_shared_alignment_writer.cpp
        tests/unit/test_fragment_partition_manager.cpp
        tests/unit/test_execution_task_pool.cpp
        tests/unit/test_barcode_representation.cpp
        tests/unit/test_output_assembler.cpp
        tests/unit/test_output_counter_reservation.cpp
        tests/unit/test_partition_router.cpp
        tests/unit/test_partition_manager.cpp
    tests/unit/test_bundle_codec.cpp
    tests/unit/test_molecular_spool.cpp
    tests/unit/test_parallel_batch.cpp
    tests/unit/test_ordered_pipeline.cpp
        tests/unit/test_output_compiler.cpp
        tests/unit/test_barcode_matcher.cpp
        tests/unit/test_precomputed_barcode_matcher.cpp
        tests/unit/test_adaptive_barcode_matcher.cpp
        tests/unit/test_adapter_matcher.cpp
        tests/unit/test_adapter_search_candidates.cpp
        tests/unit/test_optimized_adapter_matcher.cpp
        tests/unit/test_bit_edit_distance.cpp
        tests/unit/test_joint_read_parser.cpp
        tests/unit/test_exact_architecture.cpp
        tests/unit/test_read_trimmer.cpp
        tests/unit/test_exact_internal_search.cpp
        tests/unit/test_executable_assay.cpp
    )

    target_link_libraries(
        unidex_tests
        PRIVATE
            unidex_core
            Catch2::Catch2WithMain
    )

    add_test(
        NAME dependency_tests
        COMMAND unidex_tests
    )

    add_test(
        NAME cli_version
        COMMAND unidex --version
    )

    add_test(
        NAME cli_help
        COMMAND unidex --help
    )

    add_test(
        NAME cli_build_info
        COMMAND unidex --build-info
    )

endif()

# Bounded parallel input preflight.
find_package(Threads REQUIRED)
target_link_libraries(unidex_core PUBLIC Threads::Threads)

# Development-only output writer benchmark.

add_executable(
    unidex_output_benchmark
    benchmarks/output_benchmark.cpp
)

target_link_libraries(
    unidex_output_benchmark
    PRIVATE unidex_core
)

add_executable(
    unidex_barcode_matcher_benchmark
    benchmarks/barcode_matcher_benchmark.cpp
)

target_link_libraries(
    unidex_barcode_matcher_benchmark
    PRIVATE unidex_core
)

add_executable(
    unidex_barcode_parallel_benchmark
    benchmarks/barcode_parallel_benchmark.cpp
)

target_link_libraries(
    unidex_barcode_parallel_benchmark
    PRIVATE unidex_core
)


add_executable(
    unidex_inspect_compiled_assay
    benchmarks/inspect_compiled_assay.cpp
)

target_link_libraries(
    unidex_inspect_compiled_assay
    PRIVATE unidex_core
)


add_executable(
    unidex_demultiplex_cram_pilot
    benchmarks/demultiplex_cram_pilot.cpp
)

target_link_libraries(
    unidex_demultiplex_cram_pilot
    PRIVATE unidex_core
)


# Optional application-level profiling.

option(UNIDEX_ENABLE_PROFILING
    "Enable thread-local application profiling"
    OFF
)

if(UNIDEX_ENABLE_PROFILING)

    target_compile_definitions(
        unidex_core
        PUBLIC UNIDEX_ENABLE_PROFILING=1
    )

endif()


add_executable(unidex_generic_output_cram_pilot
    benchmarks/generic_output_cram_pilot.cpp
)

target_link_libraries(
    unidex_generic_output_cram_pilot
    PRIVATE unidex_core
)


# Development-only molecular spool codec benchmark.

add_executable(
    unidex_bundle_codec_benchmark
    benchmarks/bundle_codec_benchmark.cpp
)

target_link_libraries(
    unidex_bundle_codec_benchmark
    PRIVATE unidex_core
)


# P10 development-only output replay benchmark.
add_executable(unidex_p10_output_replay
    benchmarks/p10_output_replay.cpp
)

target_link_libraries(
    unidex_p10_output_replay
    PRIVATE unidex_core
)


add_executable(unidex_p10_output_scaling
    benchmarks/p10_output_scaling.cpp
)

target_link_libraries(
    unidex_p10_output_scaling
    PRIVATE unidex_core
)


# P11F03 development calibration driver
add_executable(
    unidex_p11_calibration_driver
    benchmarks/P11_calibration_driver.cpp
)

target_link_libraries(
    unidex_p11_calibration_driver
    PRIVATE unidex_core
)
