#pragma once

#include "unidex/sequencing_record.hpp"

#include <filesystem>
#include <memory>

namespace unidex {

struct AlignmentReaderOptions {

    // Optional reference for reference-dependent CRAMs.
    std::filesystem::path reference;

    // Total HTSlib reader threads, not a run-wide budget.
    int threads = 1;
};


class AlignmentReader {

public:

    explicit AlignmentReader(
        const std::filesystem::path& input,

        const AlignmentReaderOptions& options = {}
    );

    ~AlignmentReader();

    AlignmentReader(
        const AlignmentReader&
    ) = delete;

    AlignmentReader& operator=(
        const AlignmentReader&
    ) = delete;

    // Return true when a record is read.
    // Return false at EOF.
    // Throw on decoding errors.

    bool next(SequencingRecord& output);

    std::uint64_t records_read() const noexcept;

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};

}  // namespace unidex
