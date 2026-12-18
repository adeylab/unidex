#pragma once

#include "unidex/output_record.hpp"

#include <filesystem>
#include <memory>
#include <optional>

namespace unidex {

struct FastqWriterOptions {

    bool compressed = true;

    // BGZF is gzip-compatible blocked compression.
    bool bgzf = false;

    int compression_level = 2;

    // Missing qualities are rejected unless this
    // value is explicitly configured.

    std::optional<std::uint8_t>
        missing_quality_fill;
};


class FastqWriter {

public:

    explicit FastqWriter(
        const std::filesystem::path& path,
        const FastqWriterOptions& options = {}
    );

    ~FastqWriter();

    FastqWriter(const FastqWriter&) = delete;

    FastqWriter& operator=(const FastqWriter&) = delete;

    void write(const OutputRecord& record);

    void close();

    std::uint64_t records_written() const noexcept;

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};

}  // namespace unidex
