#pragma once

#include "unidex/output_record.hpp"
#include "unidex/fastq_writer.hpp"
#include "unidex/alignment_writer.hpp"

#include <filesystem>
#include <memory>
#include <optional>
#include <vector>

namespace unidex {

enum class OutputFormat {

    Fastq,
    Bam,
    Cram
};


enum class OutputLayout {

    SingleEnd,
    PairedEnd
};


struct UnifiedOutputOptions {

    OutputFormat format = OutputFormat::Fastq;

    OutputLayout layout = OutputLayout::SingleEnd;

    FastqWriterOptions fastq;

    AlignmentWriterOptions alignment;
};


struct OutputBundle {

    OutputRecord first;

    std::optional<OutputRecord> second;
};


class UnifiedOutputWriter {

public:

    UnifiedOutputWriter(
        const std::filesystem::path& prefix,
        const UnifiedOutputOptions& options = {}
    );

    ~UnifiedOutputWriter();

    UnifiedOutputWriter(
        const UnifiedOutputWriter&
    ) = delete;

    UnifiedOutputWriter& operator=(
        const UnifiedOutputWriter&
    ) = delete;

    void write(const OutputBundle& bundle);

    void close();

    std::uint64_t bundles_written() const noexcept;

    std::uint64_t records_written() const noexcept;

    bool failed() const noexcept;

    const std::vector<std::filesystem::path>&
        output_paths() const noexcept;

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};

}  // namespace unidex
