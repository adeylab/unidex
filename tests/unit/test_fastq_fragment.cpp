#include "unidex/fastq_fragment.hpp"

#include <catch2/catch_test_macros.hpp>

#include <libdeflate.h>
#include <zlib.h>

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <future>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace unidex;

namespace {

OutputRecord make_record(
    std::size_t index,
    std::size_t length = 101
)
{
    OutputRecord record;

    record.name =
        "barcode:" + std::to_string(index);

    record.sequence.resize(length);

    record.qualities.emplace(length);

    constexpr char bases[] = "ACGTN";

    for (std::size_t i = 0; i < length; ++i) {

        record.sequence[i] =
            bases[(index + i) % 5];

        (*record.qualities)[i] =
            static_cast<std::uint8_t>(
                (index + i) % 42
            );
    }

    return record;
}


std::string decompress_member(
    const EncodedFastqFragment& fragment
)
{
    auto decoder =
        std::unique_ptr<
            libdeflate_decompressor,
            decltype(&libdeflate_free_decompressor)
        >(
            libdeflate_alloc_decompressor(),
            libdeflate_free_decompressor
        );

    if (!decoder) {

        throw std::runtime_error(
            "Cannot allocate gzip decoder"
        );
    }

    std::string output(
        fragment.uncompressed_bytes,
        '\0'
    );

    std::size_t actual = 0;

    const auto status =
        libdeflate_gzip_decompress(
            decoder.get(),
            fragment.bytes.data(),
            fragment.bytes.size(),
            output.data(),
            output.size(),
            &actual
        );

    if (
        status != LIBDEFLATE_SUCCESS
        || actual != output.size()
    ) {
        throw std::runtime_error(
            "Gzip fragment decoding failed"
        );
    }

    return output;
}


struct TemporaryDirectory {

    std::filesystem::path path;

    TemporaryDirectory()
    {
        auto pattern = (
            std::filesystem::temp_directory_path()
            / "unidex-fastq-fragments-XXXXXX"
        ).string();

        const auto directory =
            ::mkdtemp(pattern.data());

        if (!directory) {

            throw std::runtime_error(
                "Cannot create temporary directory"
            );
        }

        path = directory;
    }

    ~TemporaryDirectory()
    {
        std::error_code error;

        std::filesystem::remove_all(
            path, error
        );
    }
};


std::string read_gzip(
    const std::filesystem::path& path
)
{
    auto input = gzopen(
        path.c_str(), "rb"
    );

    if (!input) {

        throw std::runtime_error(
            "Cannot open gzip fixture"
        );
    }

    std::string output;

    char buffer[65536];

    while (true) {

        const auto n = gzread(
            input,
            buffer,
            sizeof(buffer)
        );

        if (n < 0) {

            gzclose(input);

            throw std::runtime_error(
                "Cannot read gzip fixture"
            );
        }

        if (!n)
            break;

        output.append(
            buffer,
            static_cast<std::size_t>(n)
        );
    }

    if (gzclose(input) != Z_OK) {

        throw std::runtime_error(
            "Cannot close gzip fixture"
        );
    }

    return output;
}

} // namespace


TEST_CASE(
    "Shared FASTQ formatting preserves exact record contents",
    "[output][fragment][fastq]"
)
{
    OutputRecord record;

    record.name = "ABC:1";

    record.sequence = "ACGTN";

    record.qualities =
        std::vector<std::uint8_t>{
            0, 1, 30, 40, 93
        };

    std::string output;

    append_fastq_record(output, record);

    REQUIRE(
        output
        == "@ABC:1\nACGTN\n+\n!\"?I~\n"
    );

    record.qualities.reset();

    REQUIRE_THROWS(
        append_fastq_record(output, record)
    );

    output.clear();

    append_fastq_record(
        output,
        record,
        30
    );

    REQUIRE(
        output
        == "@ABC:1\nACGTN\n+\n?????\n"
    );

    REQUIRE_THROWS(
        append_fastq_record(
            output,
            record,
            94
        )
    );
}


TEST_CASE(
    "FASTQ fragment buffers preserve validation and reuse storage",
    "[output][fragment][fastq]"
)
{
    FastqFragmentBuffer buffer({}, 1024);

    REQUIRE(buffer.empty());

    auto record = make_record(1);

    for (unsigned i = 0; i < 10; ++i)
        buffer.append(record);

    REQUIRE(buffer.ready());

    REQUIRE(buffer.records() == 10);

    const auto original =
        std::string(buffer.data());

    record.sequence = "INVALID";

    REQUIRE_THROWS(buffer.append(record));

    REQUIRE(buffer.records() == 10);

    REQUIRE(buffer.data() == original);

    const auto capacity =
        buffer.capacity();

    buffer.clear();

    REQUIRE(buffer.empty());

    REQUIRE(buffer.size() == 0);

    REQUIRE(buffer.capacity() == capacity);

    buffer.append(make_record(2));

    REQUIRE(buffer.records() == 1);
}


TEST_CASE(
    "FASTQ fragments support oversized individual records",
    "[output][fragment][fastq]"
)
{
    FastqFragmentBuffer buffer({}, 1024);

    buffer.append(
        make_record(1, 100000)
    );

    REQUIRE(buffer.ready());

    REQUIRE(buffer.records() == 1);

    REQUIRE(buffer.size() > 200000);

    FastqFragmentEncoder encoder;

    const auto encoded = encoder.encode(
        buffer.data(),
        buffer.records()
    );

    REQUIRE(encoded.records == 1);

    REQUIRE(
        decompress_member(encoded)
        == buffer.data()
    );
}


TEST_CASE(
    "Independent gzip members support configured compression levels",
    "[output][fragment][compression]"
)
{
    FastqFragmentBuffer buffer({}, 4096);

    for (unsigned i = 0; i < 100; ++i)
        buffer.append(make_record(i));

    for (int level = 0; level <= 9; ++level) {

        FastqWriterOptions options;

        options.compression_level = level;

        FastqFragmentEncoder encoder(options);

        EncodedFastqFragment destination;

        for (unsigned repeat = 0; repeat < 3; ++repeat) {

            encoder.encode_into(
                buffer.data(),
                buffer.records(),
                destination
            );

            REQUIRE(destination.compressed);

            REQUIRE(destination.records == 100);

            REQUIRE(
                destination.uncompressed_bytes
                == buffer.size()
            );

            REQUIRE(
                decompress_member(destination)
                == buffer.data()
            );
        }
    }
}


TEST_CASE(
    "FASTQ fragments support uncompressed output",
    "[output][fragment][fastq]"
)
{
    FastqWriterOptions options;

    options.compressed = false;

    FastqFragmentBuffer buffer(options);

    buffer.append(make_record(1));

    FastqFragmentEncoder encoder(options);

    const auto output = encoder.encode(
        buffer.data(),
        buffer.records()
    );

    REQUIRE_FALSE(output.compressed);

    REQUIRE(output.records == 1);

    REQUIRE(output.bytes == buffer.data());

    REQUIRE_THROWS(
        encoder.encode("", 1)
    );

    REQUIRE_THROWS(
        encoder.encode("unexpected", 0)
    );

    REQUIRE(encoder.encode("", 0).bytes.empty());
}


TEST_CASE(
    "Parallel gzip members reproduce conventional FASTQ output",
    "[output][fragment][concurrent]"
)
{
    TemporaryDirectory directory;

    const auto original_path =
        directory.path / "original.fastq.gz";

    const auto candidate_path =
        directory.path / "candidate.fastq.gz";

    FastqWriterOptions options;

    options.compression_level = 2;

    FastqWriter conventional(
        original_path,
        options
    );

    constexpr std::size_t count = 10000;

    constexpr std::size_t fragments = 8;

    std::vector<FastqFragmentBuffer> buffers;

    for (std::size_t i = 0; i < fragments; ++i) {

        buffers.emplace_back(
            options,
            1024 * 1024
        );
    }

    for (std::size_t i = 0; i < count; ++i) {

        auto record = make_record(
            i,
            50 + i % 150
        );

        conventional.write(record);

        buffers[
            i / (count / fragments)
        ].append(record);
    }

    conventional.close();

    std::vector<
        std::future<EncodedFastqFragment>
    > futures;

    // Submit in reverse order to demonstrate that
    // compression completion order is irrelevant.

    for (
        std::size_t i = fragments;
        i > 0;
        --i
    ) {

        const auto index = i - 1;

        futures.push_back(
            std::async(
                std::launch::async,
                [&, index]() {

                    FastqFragmentEncoder encoder(
                        options
                    );

                    return encoder.encode(
                        buffers[index].data(),
                        buffers[index].records()
                    );
                }
            )
        );
    }

    std::ofstream output(
        candidate_path,
        std::ios::binary
    );

    output.exceptions(
        std::ios::badbit
        | std::ios::failbit
    );

    std::uint64_t observed = 0;

    // Emit compressed fragments in original order.

    for (
        std::size_t i = fragments;
        i > 0;
        --i
    ) {

        const auto fragment =
            futures[i - 1].get();

        output.write(
            fragment.bytes.data(),
            static_cast<std::streamsize>(
                fragment.bytes.size()
            )
        );

        observed += fragment.records;
    }

    output.close();

    REQUIRE(observed == count);

    REQUIRE(
        conventional.records_written()
        == count
    );

    REQUIRE(
        read_gzip(original_path)
        == read_gzip(candidate_path)
    );
}
