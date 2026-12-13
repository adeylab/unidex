#include "unidex/fastq_fragment.hpp"

#include <libdeflate.h>

#include <limits>
#include <stdexcept>

namespace unidex {

namespace {

void validate_options(
    const FastqWriterOptions& options
)
{
    if (
        options.compression_level < 0
        || options.compression_level > 9
    ) {
        throw std::invalid_argument(
            "FASTQ compression level must be 0-9"
        );
    }

    if (
        options.missing_quality_fill
        && *options.missing_quality_fill > 93
    ) {
        throw std::invalid_argument(
            "Invalid missing-quality fill value"
        );
    }
}

} // namespace


FastqFragmentBuffer::FastqFragmentBuffer(
    const FastqWriterOptions& options,
    std::size_t target_bytes
)
    : options_(options),
      target_bytes_(target_bytes)
{
    validate_options(options_);

    if (!target_bytes_) {

        throw std::invalid_argument(
            "FASTQ fragment target must be positive"
        );
    }

    // Allocate lazily. A run may have many output
    // partitions that receive few or no records.
}


void FastqFragmentBuffer::append(
    const OutputRecord& record
)
{
    if (
        records_
        == std::numeric_limits<
            std::uint64_t
        >::max()
    ) {
        throw std::overflow_error(
            "FASTQ fragment record count overflow"
        );
    }

    const auto original_size = data_.size();

    try {

        append_fastq_record(
            data_,
            record,
            options_.missing_quality_fill
        );

    } catch (...) {

        // Preserve logical buffer contents even
        // if appending failed during allocation.

        data_.resize(original_size);

        throw;
    }

    ++records_;
}


bool FastqFragmentBuffer::ready() const noexcept
{
    return data_.size() >= target_bytes_;
}


bool FastqFragmentBuffer::empty() const noexcept
{
    return records_ == 0;
}


std::uint64_t
FastqFragmentBuffer::records() const noexcept
{
    return records_;
}


std::size_t FastqFragmentBuffer::size() const noexcept
{
    return data_.size();
}


std::size_t FastqFragmentBuffer::capacity() const noexcept
{
    return data_.capacity();
}


std::string_view
FastqFragmentBuffer::data() const noexcept
{
    return data_;
}


void FastqFragmentBuffer::clear() noexcept
{
    data_.clear();

    records_ = 0;
}


struct FastqFragmentEncoder::Impl {

    FastqWriterOptions options;

    libdeflate_compressor* compressor = nullptr;

    ~Impl()
    {
        if (compressor) {

            libdeflate_free_compressor(
                compressor
            );
        }
    }
};


FastqFragmentEncoder::FastqFragmentEncoder(
    const FastqWriterOptions& options
)
    : impl_(std::make_unique<Impl>())
{
    validate_options(options);

    impl_->options = options;

    if (options.compressed) {

        impl_->compressor =
            libdeflate_alloc_compressor(
                options.compression_level
            );

        if (!impl_->compressor) {

            throw std::runtime_error(
                "Cannot allocate FASTQ compression workspace"
            );
        }
    }
}


FastqFragmentEncoder::~FastqFragmentEncoder()
    = default;


EncodedFastqFragment FastqFragmentEncoder::encode(
    std::string_view data,
    std::uint64_t records
)
{
    EncodedFastqFragment result;

    encode_into(
        data,
        records,
        result
    );

    return result;
}


void FastqFragmentEncoder::encode_into(
    std::string_view data,
    std::uint64_t records,
    EncodedFastqFragment& destination
)
{
    if (data.empty() != (records == 0)) {

        throw std::invalid_argument(
            "Inconsistent FASTQ fragment record count"
        );
    }

    // The input view must not reference destination.bytes.

    destination.records = 0;

    destination.uncompressed_bytes = 0;

    destination.compressed =
        impl_->options.compressed;

    if (data.empty()) {

        destination.bytes.clear();

        return;
    }

    if (!impl_->options.compressed) {

        destination.bytes.assign(data);

    } else {

        const auto bound =
            libdeflate_gzip_compress_bound(
                impl_->compressor,
                data.size()
            );

        destination.bytes.resize(bound);

        const auto written =
            libdeflate_gzip_compress(
                impl_->compressor,
                data.data(),
                data.size(),
                destination.bytes.data(),
                destination.bytes.size()
            );

        if (!written) {

            destination.bytes.clear();

            throw std::runtime_error(
                "FASTQ fragment compression failed"
            );
        }

        destination.bytes.resize(written);
    }

    destination.records = records;

    destination.uncompressed_bytes =
        data.size();
}

} // namespace unidex
