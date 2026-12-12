#pragma once

#include "unidex/sequencing_record.hpp"
#include "unidex/fastq_reader.hpp"
#include "unidex/alignment_reader.hpp"

#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace unidex {

struct SequencingBundle {

    std::uint64_t ordinal = 0;

    std::string identity;

    std::map<
        std::string,
        SequencingRecord
    > streams;
};


enum class InputRecordFormat {

    Fastq,

    Alignment
};


struct InputStreamSpec {

    std::string name;

    std::filesystem::path path;

    InputRecordFormat format =
        InputRecordFormat::Fastq;
};


struct BundleReaderOptions {

    bool validate_read_names = true;

    bool strip_mate_suffix = true;

    FastqReaderOptions fastq;

    AlignmentReaderOptions alignment;
};


class BundleReader {

public:

    explicit BundleReader(
        const std::vector<InputStreamSpec>& streams,
        const BundleReaderOptions& options = {}
    );

    ~BundleReader();

    BundleReader(const BundleReader&) = delete;

    BundleReader& operator=(const BundleReader&) = delete;

    bool next(SequencingBundle& output);

    std::uint64_t bundles_read() const noexcept;

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};

}  // namespace unidex
