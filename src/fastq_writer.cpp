#include "unidex/fastq_writer.hpp"
#include "unidex/fastq_format.hpp"

#include <zlib.h>
#include <htslib/bgzf.h>

#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

namespace unidex {

struct FastqWriter::Impl {

    std::filesystem::path path;

    FastqWriterOptions options;

    gzFile gzip = nullptr;

    BGZF* bgzf = nullptr;

    int fd = -1;

    std::string buffer;

    std::uint64_t count = 0;

    bool closed = false;

    ~Impl()
    {
        if (bgzf) {
            bgzf_close(bgzf);
        }

        if (gzip) {
            gzclose(gzip);
        }

        if (fd >= 0) {
            ::close(fd);
        }
    }


    void emit(const std::string& data)
    {
        std::size_t offset = 0;

        while (offset < data.size()) {

            const auto length = std::min(
                data.size() - offset,
                std::size_t(1U << 30)
            );

            if (bgzf) {

                const auto n = bgzf_write(
                    bgzf,
                    data.data() + offset,
                    length
                );

                if (n <= 0) {
                    throw std::runtime_error(
                        "FASTQ BGZF write failed: "
                        + path.string()
                    );
                }

                offset += static_cast<std::size_t>(n);

            } else if (gzip) {

                const int n = gzwrite(
                    gzip,
                    data.data() + offset,
                    static_cast<unsigned int>(length)
                );

                if (n <= 0) {

                    throw std::runtime_error(
                        "FASTQ compression write failed: "
                        + path.string()
                    );
                }

                offset += static_cast<std::size_t>(n);

            } else {

                const auto n = ::write(
                    fd,
                    data.data() + offset,
                    length
                );

                if (n < 0 && errno == EINTR) {
                    continue;
                }

                if (n <= 0) {

                    throw std::runtime_error(
                        "FASTQ write failed: "
                        + path.string()
                    );
                }

                offset += static_cast<std::size_t>(n);
            }
        }
    }


    void flush_buffer()
    {
        if (!buffer.empty()) {

            emit(buffer);

            buffer.clear();
        }
    }
};


FastqWriter::FastqWriter(
    const std::filesystem::path& path,
    const FastqWriterOptions& options
)
    : impl_(std::make_unique<Impl>())
{
    impl_->path = path;

    impl_->options = options;

    if (
        options.compression_level < 0
        || options.compression_level > 9
    ) {

        throw std::runtime_error(
            "FASTQ compression level must be 0-9"
        );
    }

    if (
        options.missing_quality_fill
        && *options.missing_quality_fill > 93
    ) {

        throw std::runtime_error(
            "Invalid missing-quality fill value"
        );
    }

    // Exclusive creation prevents accidental replacement
    // of existing files.

    impl_->fd = ::open(
        path.c_str(),
        O_WRONLY | O_CREAT | O_EXCL,
        0666
    );

    if (impl_->fd < 0) {

        throw std::runtime_error(
            "Cannot create FASTQ output: "
            + path.string()
            + ": "
            + std::strerror(errno)
        );
    }

    if (options.compressed && options.bgzf) {

        const auto mode =
            "w" + std::to_string(
                options.compression_level
            );

        impl_->bgzf = bgzf_dopen(
            impl_->fd,
            mode.c_str()
        );

        if (!impl_->bgzf) {
            throw std::runtime_error(
                "Cannot initialize FASTQ BGZF compression"
            );
        }

        impl_->fd = -1;

    } else if (options.compressed) {

        const auto mode =
            "wb" + std::to_string(
                options.compression_level
            );

        impl_->gzip = gzdopen(
            impl_->fd,
            mode.c_str()
        );

        if (!impl_->gzip) {

            throw std::runtime_error(
                "Cannot initialize FASTQ compression"
            );
        }

        // gzdopen now owns the file descriptor.

        impl_->fd = -1;

        if (gzbuffer(impl_->gzip, 1024 * 1024) != 0) {

            throw std::runtime_error(
                "Cannot allocate FASTQ compression buffer"
            );
        }
    }

    impl_->buffer.reserve(1024 * 1024);
}


FastqWriter::~FastqWriter() = default;


void FastqWriter::write(
    const OutputRecord& record
)
{
    if (impl_->closed) {

        throw std::runtime_error(
            "Cannot write to closed FASTQ output"
        );
    }

    append_fastq_record(
        impl_->buffer,
        record,
        impl_->options.missing_quality_fill
    );

    auto& buffer = impl_->buffer;

    if (buffer.size() >= 1024 * 1024) {

        impl_->flush_buffer();
    }

    ++impl_->count;
}


void FastqWriter::close()
{
    if (impl_->closed) {
        return;
    }

    impl_->flush_buffer();

    int status = 0;

    if (impl_->bgzf) {

        status = bgzf_close(impl_->bgzf);

        impl_->bgzf = nullptr;

    } else if (impl_->gzip) {

        status = gzclose(impl_->gzip);

        impl_->gzip = nullptr;

    } else if (impl_->fd >= 0) {

        status = ::close(impl_->fd);

        impl_->fd = -1;
    }

    impl_->closed = true;

    if (status != 0) {

        throw std::runtime_error(
            "FASTQ output close failed: "
            + impl_->path.string()
        );
    }
}


std::uint64_t
FastqWriter::records_written() const noexcept
{
    return impl_->count;
}

}  // namespace unidex
