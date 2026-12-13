#pragma once

#include "unidex/output_record.hpp"

#include <filesystem>
#include <map>
#include <memory>
#include <string>

struct hts_tpool;

namespace unidex {

enum class AlignmentOutputFormat {

    Bam,

    Cram
};


struct AlignmentWriterOptions {

    AlignmentOutputFormat format =
        AlignmentOutputFormat::Bam;

    int compression_level = 2;

    int threads = 1;

    // Optional externally managed codec pool.
    //
    // Mutually exclusive with independent
    // multithreaded writer allocation.

    std::shared_ptr<hts_tpool> codec_pool;

    int codec_queue_size = 8;

    // RG identifier -> sample name.

    std::map<
        std::string,
        std::string
    > read_groups;
};


class AlignmentWriter {

public:

    explicit AlignmentWriter(
        const std::filesystem::path& path,
        const AlignmentWriterOptions& options = {}
    );

    ~AlignmentWriter();

    AlignmentWriter(const AlignmentWriter&) = delete;

    AlignmentWriter& operator=(
        const AlignmentWriter&
    ) = delete;

    void write(const OutputRecord& record);

    void close();

    std::uint64_t records_written() const noexcept;

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};

}  // namespace unidex
