#pragma once

#include "unidex/fastq_format.hpp"
#include "unidex/fastq_writer.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>

namespace unidex {

struct EncodedFastqFragment {

    std::string bytes;

    std::uint64_t records = 0;

    std::size_t uncompressed_bytes = 0;

    bool compressed = true;
};


// Reusable FASTQ formatting buffer.
//
// Fragment targets are soft limits: individual
// sequencing records are never split.

class FastqFragmentBuffer {

public:

    explicit FastqFragmentBuffer(
        const FastqWriterOptions& options = {},
        std::size_t target_bytes =
            4ULL * 1024ULL * 1024ULL
    );

    void append(const OutputRecord& record);

    bool ready() const noexcept;

    bool empty() const noexcept;

    std::uint64_t records() const noexcept;

    std::size_t size() const noexcept;

    std::size_t capacity() const noexcept;

    std::string_view data() const noexcept;

    void clear() noexcept;

private:

    FastqWriterOptions options_;

    std::size_t target_bytes_;

    std::string data_;

    std::uint64_t records_ = 0;
};


// Worker-local compression context.
//
// A single instance must not be used concurrently.
//
// Encoded gzip fragments can be concatenated in
// the required output order.

class FastqFragmentEncoder {

public:

    explicit FastqFragmentEncoder(
        const FastqWriterOptions& options = {}
    );

    ~FastqFragmentEncoder();

    FastqFragmentEncoder(
        const FastqFragmentEncoder&
    ) = delete;

    FastqFragmentEncoder& operator=(
        const FastqFragmentEncoder&
    ) = delete;

    EncodedFastqFragment encode(
        std::string_view data,
        std::uint64_t records
    );

    // Reuse an existing destination allocation.

    void encode_into(
        std::string_view data,
        std::uint64_t records,
        EncodedFastqFragment& destination
    );

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};

} // namespace unidex
