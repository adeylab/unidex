#pragma once

#include "unidex/sequencing_record.hpp"
#include "unidex/alignment_tag_retention.hpp"

#include <filesystem>
#include <memory>
#include <string>
#include <vector>

struct hts_tpool;

namespace unidex {

struct AlignmentReaderOptions {

    // Optional reference for reference-dependent CRAMs.
    std::filesystem::path reference;

    // Total HTSlib reader threads, not a run-wide budget.
    int threads = 1;

    // Optional externally managed decoding pool.
    // A shared pool and an independent multithreaded
    // allocation are mutually exclusive.

    std::shared_ptr<hts_tpool> codec_pool;

    int codec_queue_size = 8;

    AlignmentTagRetention retain_input_tags;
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

    std::vector<std::string> header_read_groups() const;

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};

}  // namespace unidex
