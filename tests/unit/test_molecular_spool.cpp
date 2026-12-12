#include "unidex/molecular_spool.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cstdlib>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <vector>

using namespace unidex;

namespace {

namespace fs = std::filesystem;

struct TempDirectory {

    fs::path path;

    TempDirectory()
    {
        auto pattern = (
            fs::temp_directory_path()
            / "unidex-spool-XXXXXX"
        ).string();

        std::vector<char> buffer(
            pattern.begin(),
            pattern.end()
        );

        buffer.push_back('\0');

        const auto* created =
            ::mkdtemp(buffer.data());

        REQUIRE(created != nullptr);

        path = created;
    }

    ~TempDirectory()
    {
        std::error_code error;

        fs::remove_all(path, error);
    }
};

OutputBundle make_bundle(
    std::size_t ordinal,
    bool paired = false,
    std::size_t length = 49
)
{
    OutputBundle bundle;

    bundle.first.name =
        "molecule:" + std::to_string(ordinal);

    bundle.first.sequence =
        std::string(length, 'A');

    bundle.first.qualities.emplace(
        length, 32
    );

    bundle.first.read_group = "Z0018";

    bundle.first.string_tags = {
        {"ba", "ACGT"},
        {"bb", "AGCT"}
    };

    if (paired) {

        bundle.first.mate = OutputMate::First;

        bundle.second = bundle.first;

        bundle.second->mate = OutputMate::Second;

        bundle.second->sequence =
            std::string(length, 'C');
    }

    return bundle;
}

} // anonymous namespace


TEST_CASE(
    "Molecular spool replays memory-only partitions",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    const auto path = temp.path / "spool";

    MolecularSpool spool({
        path, 65536, 16384
    });

    const PartitionIdentity identity = {"A"};

    std::vector<std::string> expected;

    for (unsigned i = 0; i < 10; ++i) {

        const auto bundle = make_bundle(i, true);

        expected.push_back(encode_bundle(bundle));

        spool.append(identity, bundle);
    }

    CHECK(spool.bundles(identity) == 10);

    CHECK(fs::is_empty(path));

    std::vector<std::string> observed;

    spool.replay(
        identity,
        [&](const OutputBundle& bundle) {

            observed.push_back(
                encode_bundle(bundle)
            );
        }
    );

    CHECK(observed == expected);

    CHECK(spool.summary().at(
        "disk_bytes_written"
    ) == 0);

    CHECK(spool.summary().at(
        "memory_only_partitions"
    ) == 1);

    spool.release(identity);

    CHECK(spool.buffered_bytes() == 0);

    spool.finish();

    CHECK_FALSE(fs::exists(path));
}


TEST_CASE(
    "Molecular spool preserves disk and memory order",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    MolecularSpool spool({
        temp.path / "spool",
        4096,
        1024
    });

    const PartitionIdentity identity = {"A"};

    std::vector<std::string> expected;

    for (unsigned i = 0; i < 100; ++i) {

        const auto bundle = make_bundle(i, true);

        expected.push_back(encode_bundle(bundle));

        spool.append(identity, bundle);
    }

    CHECK(
        spool.summary().at("flush_count")
            .get<unsigned>() > 0
    );

    CHECK(spool.peak_buffered_bytes() <= 4096);

    std::vector<std::string> observed;

    spool.replay(
        identity,
        [&](const OutputBundle& bundle) {

            observed.push_back(
                encode_bundle(bundle)
            );
        }
    );

    CHECK(observed == expected);

    CHECK(
        spool.summary().at("disk_bytes_written")
        == spool.summary().at("disk_bytes_read")
    );

    spool.release(identity);

    spool.finish();
}


TEST_CASE(
    "Molecular spool enforces global payload budget",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    MolecularSpool spool({
        temp.path / "spool",
        4096,
        2048
    });

    std::map<
        PartitionIdentity,
        std::vector<std::string>
    > expected;

    for (unsigned i = 0; i < 2000; ++i) {

        const PartitionIdentity identity = {

            "mode",

            std::to_string(i % 31)
        };

        const auto bundle = make_bundle(
            i, i % 2
        );

        expected[identity].push_back(
            encode_bundle(bundle)
        );

        spool.append(identity, bundle);

        REQUIRE(
            spool.buffered_bytes() <= 4096
        );
    }

    CHECK(spool.partition_count() == 31);

    CHECK(
        spool.summary().at(
            "pressure_flush_count"
        ).get<unsigned>() > 0
    );

    for (const auto& [identity, frames] : expected) {

        std::vector<std::string> observed;

        spool.replay(
            identity,
            [&](const OutputBundle& bundle) {

                observed.push_back(
                    encode_bundle(bundle)
                );
            }
        );

        CHECK(observed == frames);

        spool.release(identity);
    }

    CHECK(spool.buffered_bytes() == 0);

    CHECK(spool.peak_buffered_bytes() <= 4096);

    CHECK(
        spool.summary().at("current_disk_bytes")
        == 0
    );

    spool.finish();
}


TEST_CASE(
    "Molecular spool handles frames larger than buffer budget",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    MolecularSpool spool({
        temp.path / "spool",
        512,
        256
    });

    const PartitionIdentity identity = {"large"};

    const auto small = make_bundle(
        1, false, 10
    );

    const auto large = make_bundle(
        2, true, 1000
    );

    const auto last = make_bundle(
        3, false, 10
    );

    spool.append(identity, small);

    spool.append(identity, large);

    spool.append(identity, last);

    CHECK(spool.peak_buffered_bytes() <= 512);

    CHECK(
        spool.summary().at("oversized_frames")
        == 1
    );

    std::vector<std::string> observed;

    spool.replay(
        identity,
        [&](const OutputBundle& bundle) {

            observed.push_back(
                encode_bundle(bundle)
            );
        }
    );

    const std::vector<std::string> expected = {

        encode_bundle(small),

        encode_bundle(large),

        encode_bundle(last)
    };

    CHECK(observed == expected);

    spool.release(identity);

    spool.finish();
}


TEST_CASE(
    "Molecular spool supports early partition release",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    MolecularSpool spool({
        temp.path / "spool",
        4096,
        1024
    });

    const PartitionIdentity a = {"A"};

    const PartitionIdentity b = {"B"};

    for (unsigned i = 0; i < 30; ++i) {

        spool.append(a, make_bundle(i));

        spool.append(b, make_bundle(i));
    }

    unsigned count = 0;

    spool.replay(
        a,
        [&](const OutputBundle&) {
            ++count;
        }
    );

    CHECK(count == 30);

    spool.release(a);

    for (unsigned i = 30; i < 60; ++i) {

        spool.append(b, make_bundle(i));
    }

    count = 0;

    spool.replay(
        b,
        [&](const OutputBundle&) {
            ++count;
        }
    );

    CHECK(count == 60);

    spool.release(b);

    CHECK(
        spool.summary().at("released_partitions")
        == 2
    );

    spool.finish();
}


TEST_CASE(
    "Molecular spool rejects writes to replayed partitions",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    MolecularSpool spool({
        temp.path / "spool",
        4096,
        1024
    });

    const PartitionIdentity identity = {"A"};

    spool.append(identity, make_bundle(1));

    spool.replay(
        identity,
        [](const OutputBundle&) {}
    );

    CHECK_THROWS(
        spool.append(
            identity, make_bundle(2)
        )
    );

    CHECK(spool.failed());
}


TEST_CASE(
    "Molecular spool rejects premature release",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    MolecularSpool spool({
        temp.path / "spool",
        4096,
        1024
    });

    const PartitionIdentity identity = {"A"};

    spool.append(identity, make_bundle(1));

    CHECK_THROWS(spool.release(identity));

    CHECK(spool.failed());
}


TEST_CASE(
    "Molecular spool detects truncated disk data",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    const auto path = temp.path / "spool";

    MolecularSpool spool({
        path, 1024, 256
    });

    const PartitionIdentity identity = {"A"};

    for (unsigned i = 0; i < 10; ++i) {

        spool.append(
            identity,
            make_bundle(i, true)
        );
    }

    const auto file =
        path / "partition_1.spool";

    REQUIRE(fs::exists(file));

    const auto size = fs::file_size(file);

    REQUIRE(size > 1);

    fs::resize_file(file, size - 1);

    CHECK_THROWS(
        spool.replay(
            identity,
            [](const OutputBundle&) {}
        )
    );

    CHECK(spool.failed());

    CHECK(fs::exists(file));
}


TEST_CASE(
    "Molecular spool detects frame checksum corruption",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    const auto path = temp.path / "spool";

    MolecularSpool spool({
        path, 1024, 256
    });

    const PartitionIdentity identity = {"A"};

    spool.append(
        identity,
        make_bundle(1, true)
    );

    const auto file =
        path / "partition_1.spool";

    REQUIRE(fs::exists(file));

    {
        std::fstream stream(
            file,
            std::ios::binary
                | std::ios::in
                | std::ios::out
        );

        stream.seekg(
            bundle_frame_header_bytes + 5
        );

        char value = 0;

        stream.read(&value, 1);

        REQUIRE(stream.good());

        value ^= 1;

        stream.seekp(
            bundle_frame_header_bytes + 5
        );

        stream.write(&value, 1);
    }

    CHECK_THROWS(
        spool.replay(
            identity,
            [](const OutputBundle&) {}
        )
    );

    CHECK(spool.failed());
}


TEST_CASE(
    "Molecular spool retains disk data after consumer failure",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    const auto path = temp.path / "spool";

    MolecularSpool spool({
        path, 1024, 256
    });

    const PartitionIdentity identity = {"A"};

    spool.append(
        identity,
        make_bundle(1, true)
    );

    const auto file =
        path / "partition_1.spool";

    REQUIRE(fs::exists(file));

    CHECK_THROWS(
        spool.replay(
            identity,
            [](const OutputBundle&) {

                throw std::runtime_error(
                    "Simulated writer failure"
                );
            }
        )
    );

    CHECK(spool.failed());

    CHECK(fs::exists(file));

    CHECK_THROWS(spool.release(identity));

    CHECK_THROWS(spool.finish());
}


TEST_CASE(
    "Molecular spool never reuses existing directories",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    const auto path = temp.path / "spool";

    fs::create_directory(path);

    CHECK_THROWS(
        MolecularSpool({
            path, 1024, 256
        })
    );
}


TEST_CASE(
    "Empty molecular spool can finish",
    "[molecular_spool]"
)
{
    TempDirectory temp;

    const auto path = temp.path / "spool";

    MolecularSpool spool({
        path, 1024, 256
    });

    spool.finish();

    CHECK_FALSE(fs::exists(path));

    CHECK(spool.summary().at("finished") == true);
}
