#pragma once

#include "unidex/sequencing_record.hpp"

#include <filesystem>
#include <memory>
#include <string>

struct hts_tpool;

namespace unidex {

enum class FastqBackend {
    Automatic,
    Zlib,
    Bgzf
};

struct FastqReaderOptions {

    // Modern Illumina FASTQ uses Phred+33.
    int quality_offset = 33;

    // Keep the qualified backend as the default
    // until parallel input integration is complete.
    FastqBackend backend = FastqBackend::Zlib;

    // Optional shared HTSlib codec resources.
    std::shared_ptr<hts_tpool> codec_pool;

    // Explicit bounded per-stream codec queue.
    int codec_queue_size = 8;
};


class FastqReader {

public:

    explicit FastqReader(
        const std::filesystem::path& input,
        const FastqReaderOptions& options = {}
    );

    ~FastqReader();

    FastqReader(const FastqReader&) = delete;

    FastqReader& operator=(const FastqReader&) = delete;

    bool next(SequencingRecord& output);

    // Read complete four-line records into contiguous recyclable storage.
    // Structural/content validation is deferred to the exclusive consumer.
    std::size_t read_raw_records(std::string& output, std::size_t requested);

    std::uint64_t records_read() const noexcept;

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};


// Normalize read identity for synchronization.
//
// Preserve the original name in the physical record.

std::string normalize_read_identity(
    const std::string& name
);

}  // namespace unidex
