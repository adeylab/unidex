#include "unidex/configuration.hpp"
#include "unidex/output_assembler.hpp"
#include "unidex/output_compiler.hpp"
#include "unidex/partition_router.hpp"
#include "unidex/partition_manager.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

using namespace unidex;
using Json = nlohmann::json;
using Clock = std::chrono::steady_clock;

static double elapsed(Clock::time_point start)
{
    return std::chrono::duration<double>(
        Clock::now() - start
    ).count();
}

static SequencingRecord decode_record(const Json& j)
{
    SequencingRecord r;

    r.ordinal = j.at("ordinal").get<std::uint64_t>();
    r.name = j.at("name").get<std::string>();

    r.header_comment =
        j.at("header_comment").get<std::string>();

    r.sequence =
        j.at("sequence").get<std::string>();

    r.alignment_flags =
        j.at("alignment_flags").get<std::uint16_t>();

    if (!j.at("read_group").is_null())
        r.read_group =
            j.at("read_group").get<std::string>();

    const auto& q = j.at("qualities");

    if (!q.is_null()) {
        const auto& bytes = q.get_binary();

        r.qualities = std::vector<std::uint8_t>(
            bytes.begin(), bytes.end()
        );

        if (r.qualities->size() != r.sequence.size())
            throw std::runtime_error(
                "Fixture sequence/quality mismatch"
            );
    }

    return r;
}

static AssignedBarcode decode_barcode(const Json& j)
{
    AssignedBarcode b;

    b.role = j.at("role").get<std::string>();
    b.stream = j.at("stream").get<std::string>();

    b.observed_sequence =
        j.at("observed_sequence").get<std::string>();

    b.matching_sequence =
        j.at("matching_sequence").get<std::string>();

    b.distance =
        j.at("distance").get<std::size_t>();

    b.metadata =
        j.at("metadata").get<bool>();

    if (!j.at("barcode_index").is_null())
        b.barcode_index =
            j.at("barcode_index").get<std::uint32_t>();

    return b;
}

struct ReplayEmission {

    std::size_t mode_index = 0;
    std::size_t input_group_index = 0;

    std::uint64_t group_ordinal = 0;

    AssayResult result;
};

static ReplayEmission decode_emission(const Json& j)
{
    if (j.at("schema_version") != 1)
        throw std::runtime_error(
            "Unsupported fixture schema"
        );

    ReplayEmission e;

    e.mode_index =
        j.at("mode_index").get<std::size_t>();

    e.input_group_index =
        j.at("input_group_index").get<std::size_t>();

    e.group_ordinal =
        j.at("group_ordinal").get<std::uint64_t>();

    e.result.status = static_cast<AssayStatus>(
        j.at("status").get<int>()
    );

    e.result.ordinal =
        j.at("ordinal").get<std::uint64_t>();

    e.result.identity =
        j.at("identity").get<std::string>();

    if (!e.result.assigned())
        throw std::runtime_error(
            "Unexpected unassigned emission"
        );

    for (const auto& [role, b] :
         j.at("barcodes").items()) {

        e.result.barcodes.emplace(
            role, decode_barcode(b)
        );
    }

    for (const auto& [role, r] :
         j.at("output_reads").items()) {

        e.result.output_reads.emplace(
            role, decode_record(r)
        );
    }

    return e;
}

static std::vector<ReplayEmission> load_fixture(
    const fs::path& path
)
{
    std::ifstream input(path, std::ios::binary);

    if (!input)
        throw std::runtime_error(
            "Cannot open fixture: " + path.string()
        );

    std::vector<ReplayEmission> emissions;

    std::vector<std::uint8_t> payload;

    for (;;) {

        unsigned char prefix[8];

        input.read(
            reinterpret_cast<char*>(prefix), 8
        );

        if (input.gcount() == 0 && input.eof())
            break;

        if (input.gcount() != 8)
            throw std::runtime_error(
                "Truncated fixture prefix"
            );

        std::uint64_t size = 0;

        for (unsigned i = 0; i < 8; ++i)
            size |= std::uint64_t(prefix[i]) << (8 * i);

        if (!size || size >= (64ULL << 20))
            throw std::runtime_error(
                "Invalid fixture record size"
            );

        payload.resize(size);

        input.read(
            reinterpret_cast<char*>(payload.data()),
            static_cast<std::streamsize>(size)
        );

        if (!input)
            throw std::runtime_error(
                "Truncated fixture payload"
            );

        emissions.push_back(
            decode_emission(Json::from_msgpack(payload))
        );
    }

    if (emissions.empty())
        throw std::runtime_error("Empty fixture");

    return emissions;
}

int main(int argc, char** argv)
{
    if (argc != 5) {
        std::cerr
            << "Usage: unidex_p10_output_replay "
            << "ROOT CONFIG.json FIXTURE.msgpack "
            << "WRITER_THREADS\n";

        return 1;
    }

    try {

        const auto root = fs::absolute(argv[1]);
        const auto config = fs::absolute(argv[2]);
        const auto fixture = fs::absolute(argv[3]);

        const int writer_threads = std::stoi(argv[4]);

        if (writer_threads < 1 || writer_threads > 64)
            throw std::runtime_error(
                "Invalid writer thread count"
            );

        const auto load_start = Clock::now();

        auto emissions = load_fixture(fixture);

        const double load_seconds =
            elapsed(load_start);

        const auto setup_start = Clock::now();

        ConfigurationPaths paths;

        paths.installation_root = root;
        paths.global_config = root / "unidex.json";
        paths.modes_directory = root / "modes";

        ConfigurationResolver resolver(paths);

        const auto merged = resolver.merge_run(config);
        const auto resolved = resolve_configuration(merged);

        if (resolved.modes.size() != 1)
            throw std::runtime_error(
                "Initial replay supports single-mode fixtures"
            );

        const auto& mode = resolved.modes.front();

        std::ifstream config_stream(config);

        const Json run_config =
            Json::parse(config_stream);

        const auto run =
            run_config.at("run").get<std::string>();

        const auto output_directory = fs::path(
            mode.configuration.at("output")
                .at("directory").get<std::string>()
        );

        if (fs::exists(output_directory))
            throw std::runtime_error(
                "Output already exists"
            );

        OutputCompilerOptions compiler_options;

        compiler_options.writer_threads =
            writer_threads;

        std::uint64_t expected_records = 0;
        std::uint64_t expected_bases = 0;

        for (const auto& emission : emissions) {

            if (emission.mode_index != 0)
                throw std::runtime_error(
                    "Unexpected fixture mode index"
                );

            for (const auto& [role, b] :
                 emission.result.barcodes) {

                if (b.metadata)
                    compiler_options.metadata_values[role]
                        .insert(b.matching_sequence);
            }

            for (const auto& [role, r] :
                 emission.result.output_reads) {

                ++expected_records;
                expected_bases += r.sequence.size();
            }
        }

        const auto options =
            compile_output_options(mode, compiler_options);

        OutputAssembler assembler(run, mode);
        PartitionRouter router(run, mode);
        OutputCounterManager counters;

        PartitionManagerOptions partition_options;

        partition_options.output_directory =
            output_directory;

        partition_options.maximum_open_files = 128;

        PartitionManager manager(partition_options);

        manager.register_mode(mode.name, options);

        const double setup_seconds =
            elapsed(setup_start);

        const auto replay_start = Clock::now();

        std::uint64_t emitted_records = 0;
        std::uint64_t emitted_bases = 0;

        std::map<
            BarcodeCombinationKey,
            std::uint64_t
        > combination_counts;

        double prepare_seconds = 0;
        double counter_seconds = 0;
        double naming_seconds = 0;
        double accounting_seconds = 0;
        double routing_seconds = 0;
        double writing_seconds = 0;

        for (auto& emission : emissions) {

            auto component_start = Clock::now();

            auto prepared = assembler.prepare_moving_reads(
                emission.result
            );

            prepare_seconds += elapsed(component_start);

            component_start = Clock::now();

            const auto counter = counters.next(
                prepared.counter_key
            );

            counter_seconds += elapsed(component_start);

            component_start = Clock::now();

            auto assembled = assembler.finalize(
                std::move(prepared),
                counter
            );

            naming_seconds += elapsed(component_start);

            component_start = Clock::now();

            ++combination_counts[
                assembled.barcode_identity
            ];

            accounting_seconds += elapsed(component_start);

            component_start = Clock::now();

            const auto destination =
                router.route(assembled);

            routing_seconds += elapsed(component_start);

            component_start = Clock::now();

            manager.write(
                destination,
                assembled.bundle
            );

            writing_seconds += elapsed(component_start);

            ++emitted_records;

            emitted_bases +=
                assembled.bundle.first.sequence.size();

            if (assembled.bundle.second) {

                ++emitted_records;

                emitted_bases +=
                    assembled.bundle.second
                        ->sequence.size();
            }
        }

        const double emission_seconds =
            elapsed(replay_start);

        const auto finalize_start = Clock::now();

        manager.finalize();

        const double finalize_seconds =
            elapsed(finalize_start);

        const auto validation_start = Clock::now();

        manager.validate_outputs(
            std::min(writer_threads, 32)
        );

        const double validation_seconds =
            elapsed(validation_start);

        const auto publication_start = Clock::now();

        manager.publish();

        const double publication_seconds =
            elapsed(publication_start);

        const double total_seconds =
            elapsed(replay_start);

        if (emitted_records != expected_records)
            throw std::runtime_error(
                "Output record count mismatch"
            );

        if (emitted_bases != expected_bases)
            throw std::runtime_error(
                "Output base count mismatch"
            );

        if (!manager.published())
            throw std::runtime_error(
                "Output publication failed"
            );

        Json report = {
            {"benchmark", "P10C04B02B"},
            {"pathway", "generic_sequential_reference"},
            {"fixture", fixture.string()},
            {"run", run},
            {"mode", mode.name},
            {"format", mode.configuration.at("output")
                .at("format")},
            {"writer_threads", writer_threads},
            {"emissions", emissions.size()},
            {"output_records", emitted_records},
            {"output_bases", emitted_bases},
            {"unique_barcode_combinations",
                combination_counts.size()},
            {"counter_keys", counters.key_count()},
            {"partitions", manager.partition_count()},
            {"load_seconds", load_seconds},
            {"setup_seconds", setup_seconds},
            {"emission_seconds", emission_seconds},
            {"prepare_seconds", prepare_seconds},
            {"counter_seconds", counter_seconds},
            {"naming_seconds", naming_seconds},
            {"accounting_seconds", accounting_seconds},
            {"routing_seconds", routing_seconds},
            {"writing_seconds", writing_seconds},
            {"component_seconds_sum",
                prepare_seconds +
                counter_seconds +
                naming_seconds +
                accounting_seconds +
                routing_seconds +
                writing_seconds},
            {"prepare_ns_per_emission",
                1e9 * prepare_seconds / emissions.size()},
            {"counter_ns_per_emission",
                1e9 * counter_seconds / emissions.size()},
            {"naming_ns_per_emission",
                1e9 * naming_seconds / emissions.size()},
            {"accounting_ns_per_emission",
                1e9 * accounting_seconds / emissions.size()},
            {"routing_ns_per_emission",
                1e9 * routing_seconds / emissions.size()},
            {"writing_ns_per_emission",
                1e9 * writing_seconds / emissions.size()},
            {"finalize_seconds", finalize_seconds},
            {"validation_seconds", validation_seconds},
            {"publication_seconds", publication_seconds},
            {"total_output_seconds", total_seconds},
            {"records_per_second",
                emitted_records / total_seconds},
            {"bases_per_second",
                emitted_bases / total_seconds},
            {"published", manager.published()}
        };

        std::ofstream report_file(
            output_directory / "_p10_replay.json"
        );

        report_file << report.dump(2) << '\n';
        report_file.close();

        std::cout << report.dump(2) << '\n';

        return 0;

    } catch (const std::exception& error) {

        std::cerr
            << "ERROR: " << error.what() << '\n';

        return 1;
    }
}
