#include <catch2/catch_test_macros.hpp>

#include <nlohmann/json.hpp>
#include <htslib/hts.h>
#include <libdeflate.h>
#include <zlib.h>

#include <string>
#include <vector>
#include <memory>

TEST_CASE("JSON parsing works", "[dependencies]")
{
    const auto cfg = nlohmann::json::parse(
        R"({"mode":"s3","threads":32})"
    );

    REQUIRE(cfg.at("mode") == "s3");
    REQUIRE(cfg.at("threads") == 32);
}

TEST_CASE("HTSlib is available", "[dependencies]")
{
    REQUIRE(hts_version() != nullptr);
    REQUIRE_FALSE(std::string(hts_version()).empty());
}

TEST_CASE("zlib is available", "[dependencies]")
{
    REQUIRE(zlibVersion() != nullptr);
}

TEST_CASE("Native gzip roundtrip works", "[dependencies]")
{
    const std::string sequence =
        "@TEST:1\n"
        "ACGTACGTACGTACGT\n"
        "+\n"
        "IIIIIIIIIIIIIIII\n";

    using Compressor = std::unique_ptr<
        libdeflate_compressor,
        decltype(&libdeflate_free_compressor)
    >;

    using Decompressor = std::unique_ptr<
        libdeflate_decompressor,
        decltype(&libdeflate_free_decompressor)
    >;

    Compressor compressor(
        libdeflate_alloc_compressor(2),
        libdeflate_free_compressor
    );

    REQUIRE(compressor != nullptr);

    const auto bound =
        libdeflate_gzip_compress_bound(
            compressor.get(),
            sequence.size()
        );

    std::vector<unsigned char> compressed(bound);

    const auto compressed_size =
        libdeflate_gzip_compress(
            compressor.get(),
            sequence.data(),
            sequence.size(),
            compressed.data(),
            compressed.size()
        );

    REQUIRE(compressed_size > 0);

    Decompressor decompressor(
        libdeflate_alloc_decompressor(),
        libdeflate_free_decompressor
    );

    REQUIRE(decompressor != nullptr);

    std::vector<char> recovered(sequence.size());

    size_t recovered_size = 0;

    const auto result =
        libdeflate_gzip_decompress(
            decompressor.get(),
            compressed.data(),
            compressed_size,
            recovered.data(),
            recovered.size(),
            &recovered_size
        );

    REQUIRE(result == LIBDEFLATE_SUCCESS);
    REQUIRE(recovered_size == sequence.size());

    REQUIRE(
        std::string(recovered.data(), recovered_size)
        == sequence
    );
}
