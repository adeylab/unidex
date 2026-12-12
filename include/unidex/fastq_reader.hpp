#pragma once

#include "unidex/sequencing_record.hpp"

#include <filesystem>
#include <memory>
#include <string>

namespace unidex {

struct FastqReaderOptions {

    // Modern Illumina FASTQ uses Phred+33.
    int quality_offset = 33;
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
