#include "unidex/partition_writer.hpp"

#include <set>
#include <stdexcept>

namespace unidex {

namespace fs = std::filesystem;

struct PartitionWriter::Impl {

    UnifiedOutputOptions options;

    std::unique_ptr<FastqWriter> first_fastq;

    std::unique_ptr<FastqWriter> second_fastq;

    std::unique_ptr<AlignmentWriter> alignment;

    std::uint64_t bundles = 0;

    std::uint64_t records = 0;

    bool failed = false;

    bool closed = false;
};

PartitionWriter::PartitionWriter(
    const std::vector<fs::path>& paths,
    const UnifiedOutputOptions& options
)
    : impl_(std::make_unique<Impl>())
{
    impl_->options = options;

    const bool paired =
        options.layout == OutputLayout::PairedEnd;

    const bool fastq =
        options.format == OutputFormat::Fastq;

    const std::size_t expected_files =
        fastq && paired ? 2 : 1;

    if (paths.size() != expected_files) {

        throw std::invalid_argument(
            "Partition writer file count mismatch"
        );
    }

    std::set<fs::path> unique;

    for (const auto& path : paths) {

        if (!unique.insert(path).second) {

            throw std::invalid_argument(
                "Duplicate partition output path"
            );
        }

        if (
            fs::exists(path)
            || fs::is_symlink(path)
        ) {

            throw std::runtime_error(
                "Partition output already exists: "
                + path.string()
            );
        }
    }

    if (fastq) {

        impl_->first_fastq =
            std::make_unique<FastqWriter>(
                paths.at(0),
                options.fastq
            );

        if (paired) {

            impl_->second_fastq =
                std::make_unique<FastqWriter>(
                    paths.at(1),
                    options.fastq
                );
        }

    } else {

        auto settings = options.alignment;

        settings.format =
            options.format == OutputFormat::Bam
            ? AlignmentOutputFormat::Bam
            : AlignmentOutputFormat::Cram;

        impl_->alignment =
            std::make_unique<AlignmentWriter>(
                paths.at(0),
                settings
            );
    }
}

PartitionWriter::~PartitionWriter() = default;

void PartitionWriter::write(
    const OutputBundle& bundle
)
{
    if (impl_->closed || impl_->failed) {

        throw std::logic_error(
            "Partition writer is not writable"
        );
    }

    const bool paired =
        impl_->options.layout
        == OutputLayout::PairedEnd;

    // Validate the complete bundle before
    // performing physical writes.

    validate_output_record(bundle.first);

    if (paired) {

        if (!bundle.second) {

            throw std::invalid_argument(
                "Missing second output mate"
            );
        }

        validate_output_record(*bundle.second);

        if (
            bundle.first.mate != OutputMate::First
            || bundle.second->mate != OutputMate::Second
            || bundle.first.name != bundle.second->name
            || bundle.first.read_group
                != bundle.second->read_group
        ) {

            throw std::invalid_argument(
                "Inconsistent paired output bundle"
            );
        }

    } else {

        if (
            bundle.second
            || bundle.first.mate != OutputMate::Single
        ) {

            throw std::invalid_argument(
                "Unexpected paired output bundle"
            );
        }
    }

    try {

        if (impl_->first_fastq) {

            impl_->first_fastq->write(bundle.first);

            if (paired) {

                impl_->second_fastq->write(
                    *bundle.second
                );
            }

        } else {

            impl_->alignment->write(bundle.first);

            if (paired) {

                impl_->alignment->write(
                    *bundle.second
                );
            }
        }

        ++impl_->bundles;

        impl_->records += paired ? 2 : 1;

    } catch (...) {

        impl_->failed = true;

        throw;
    }
}

void PartitionWriter::close()
{
    if (impl_->closed) {
        return;
    }

    if (impl_->failed) {

        throw std::runtime_error(
            "Cannot finalize failed partition writer"
        );
    }

    try {

        if (impl_->first_fastq) {

            impl_->first_fastq->close();

            if (impl_->second_fastq) {
                impl_->second_fastq->close();
            }

        } else {

            impl_->alignment->close();
        }

        // Check physical writer counters.

        if (impl_->alignment) {

            if (
                impl_->alignment->records_written()
                != impl_->records
            ) {

                throw std::runtime_error(
                    "Alignment record count mismatch"
                );
            }

        } else {

            if (
                impl_->first_fastq->records_written()
                != impl_->bundles
            ) {

                throw std::runtime_error(
                    "R1 FASTQ count mismatch"
                );
            }

            if (
                impl_->second_fastq
                && impl_->second_fastq->records_written()
                    != impl_->bundles
            ) {

                throw std::runtime_error(
                    "R2 FASTQ count mismatch"
                );
            }
        }

        impl_->closed = true;

    } catch (...) {

        impl_->failed = true;

        throw;
    }
}

std::uint64_t
PartitionWriter::bundles_written() const noexcept
{
    return impl_->bundles;
}

std::uint64_t
PartitionWriter::records_written() const noexcept
{
    return impl_->records;
}

bool PartitionWriter::failed() const noexcept
{
    return impl_->failed;
}

bool PartitionWriter::closed() const noexcept
{
    return impl_->closed;
}

} // namespace unidex
