#include "unidex/bundle_codec.hpp"

#include <nlohmann/json.hpp>

#include <chrono>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace unidex;
using Json = nlohmann::json;
using Clock = std::chrono::steady_clock;

struct Profile {

    std::string name;

    std::size_t length1;

    std::size_t length2;
};

double elapsed(Clock::time_point start)
{
    return std::chrono::duration<double>(
        Clock::now() - start
    ).count();
}

OutputRecord make_record(
    std::mt19937& random,
    const std::string& name,
    std::size_t length,
    OutputMate mate,
    bool paired
)
{
    OutputRecord record;

    record.name = name;

    record.mate = mate;

    record.sequence.reserve(length);

    record.qualities.emplace();

    record.qualities->reserve(length);

    for (std::size_t i = 0; i < length; ++i) {

        record.sequence.push_back(
            "ACGT"[random() % 4]
        );

        record.qualities->push_back(
            20 + random() % 21
        );
    }

    if (paired) {

        record.read_group =
            "ACGTACGTAC-TGCATGCATG";

        record.string_tags = {
            {"bb", "AACCGGTTAA"}
        };

    } else {

        record.read_group = "Z0018";

        record.string_tags = {
            {"ba", "ACGTACGTAC"},
            {"bb", "AACCGGTT"}
        };
    }

    return record;
}

OutputBundle make_bundle(
    std::mt19937& random,
    const Profile& profile,
    std::size_t ordinal
)
{
    const bool paired = profile.length2 > 0;

    const auto name =
        (
            paired
            ? std::string(
                "ACGTACGTAC-TGCATGCATG-AACCGGTTAA:"
            )
            : std::string(
                "Z0018-ACGTACGTAC-AACCGGTT:"
            )
        )
        + std::to_string(ordinal + 1);

    OutputBundle bundle;

    bundle.first = make_record(
        random,
        name,
        profile.length1,
        paired
        ? OutputMate::First
        : OutputMate::Single,
        paired
    );

    if (paired) {

        bundle.second = make_record(
            random,
            name,
            profile.length2,
            OutputMate::Second,
            paired
        );
    }

    return bundle;
}

bool equal_record(
    const OutputRecord& a,
    const OutputRecord& b
)
{
    return
        a.name == b.name
        && a.sequence == b.sequence
        && a.qualities == b.qualities
        && a.mate == b.mate
        && a.read_group == b.read_group
        && a.string_tags == b.string_tags;
}

bool equal_bundle(
    const OutputBundle& a,
    const OutputBundle& b
)
{
    if (!equal_record(a.first, b.first)) {
        return false;
    }

    if (
        a.second.has_value()
        != b.second.has_value()
    ) {
        return false;
    }

    return
        !a.second
        || equal_record(*a.second, *b.second);
}

Json benchmark(
    const Profile& profile,
    std::size_t total_bundles,
    std::size_t batch_size
)
{
    std::mt19937 random(261209);

    std::vector<OutputBundle> source;

    source.reserve(batch_size);

    for (
        std::size_t i = 0;
        i < batch_size;
        ++i
    ) {
        source.push_back(
            make_bundle(random, profile, i)
        );
    }

    double encoding_seconds = 0;

    double decoding_seconds = 0;

    std::uint64_t encoded_bytes = 0;

    std::uint64_t completed = 0;

    std::uint64_t verified = 0;

    // Time encoding and decoding separately.
    // Correctness verification is outside the timers.

    while (completed < total_bundles) {

        const auto count = std::min(
            batch_size,
            total_bundles - completed
        );

        std::vector<std::string> frames;

        frames.reserve(count);

        auto start = Clock::now();

        for (std::size_t i = 0; i < count; ++i) {

            frames.push_back(
                encode_bundle(source.at(i))
            );
        }

        encoding_seconds += elapsed(start);

        for (const auto& frame : frames) {

            encoded_bytes += frame.size();
        }

        std::vector<OutputBundle> decoded;

        decoded.reserve(count);

        start = Clock::now();

        for (const auto& frame : frames) {

            decoded.push_back(
                decode_bundle(frame)
            );
        }

        decoding_seconds += elapsed(start);

        for (std::size_t i = 0; i < count; ++i) {

            if (
                !equal_bundle(
                    source.at(i),
                    decoded.at(i)
                )
            ) {

                throw std::runtime_error(
                    "Benchmark molecular mismatch"
                );
            }

            ++verified;
        }

        completed += count;
    }

    const auto bases =
        profile.length1 + profile.length2;

    const auto bytes_per_bundle =
        static_cast<double>(encoded_bytes)
        / completed;

    return {

        {"profile", profile.name},

        {"layout",
            profile.length2
            ? "paired_end"
            : "single_end"},

        {"R1_length", profile.length1},

        {"R2_length", profile.length2},

        {"bases_per_bundle", bases},

        {"bundles", completed},

        {"verified_bundles", verified},

        {"encoded_bytes", encoded_bytes},

        {"bytes_per_bundle", bytes_per_bundle},

        {"bytes_per_retained_base",
            bytes_per_bundle / bases},

        {"encoding_seconds", encoding_seconds},

        {"decoding_seconds", decoding_seconds},

        {"encoding_bundles_per_second",
            completed / encoding_seconds},

        {"decoding_bundles_per_second",
            completed / decoding_seconds},

        {"encoding_MB_per_second",
            encoded_bytes / 1e6 / encoding_seconds},

        {"decoding_MB_per_second",
            encoded_bytes / 1e6 / decoding_seconds},

        {"status", "PASS"}
    };
}

} // anonymous namespace

int main(int argc, char** argv)
{
    try {

        const std::size_t total =
            argc > 1
            ? std::stoull(argv[1])
            : 1000000;

        const std::size_t batch =
            argc > 2
            ? std::stoull(argv[2])
            : 10000;

        if (!total || !batch) {

            throw std::invalid_argument(
                "Bundle and batch counts must be positive"
            );
        }

        const std::vector<Profile> profiles = {

            {"illumina_current", 49, 39},

            {"illumina_PE100", 100, 100},

            {"illumina_PE150", 150, 150},

            {"ultima_current", 140, 0},

            {"ultima_longer", 300, 0},

            {"long_read_1000", 1000, 0}
        };

        Json results = Json::array();

        for (const auto& profile : profiles) {

            std::cerr
                << "Benchmarking "
                << profile.name
                << '\n';

            results.push_back(
                benchmark(profile, total, batch)
            );
        }

        std::cout << results.dump(2) << '\n';

        return 0;

    } catch (const std::exception& error) {

        std::cerr
            << "ERROR: "
            << error.what()
            << '\n';

        return 1;
    }
}
