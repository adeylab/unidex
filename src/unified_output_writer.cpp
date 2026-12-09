#include "unidex/unified_output_writer.hpp"

#include <stdexcept>

namespace unidex {

namespace {

namespace fs = std::filesystem;


void validate_bundle(
    const OutputBundle& bundle,
    const UnifiedOutputOptions& options
)
{
    validate_output_record(bundle.first);

    if (options.layout == OutputLayout::SingleEnd) {

        if (bundle.second) {

            throw std::runtime_error(
                "Read pair supplied to single-end output"
            );
        }

        if (bundle.first.mate != OutputMate::Single) {

            throw std::runtime_error(
                "Invalid single-end mate designation"
            );
        }

    } else {

        if (!bundle.second) {

            throw std::runtime_error(
                "Missing second mate in paired-end output"
            );
        }

        validate_output_record(*bundle.second);

        if (
            bundle.first.mate != OutputMate::First
            || bundle.second->mate != OutputMate::Second
        ) {

            throw std::runtime_error(
                "Invalid paired-end mate designations"
            );
        }

        if (
            bundle.first.name
            != bundle.second->name
        ) {

            throw std::runtime_error(
                "Paired output read names differ"
            );
        }

        if (
            bundle.first.read_group
            != bundle.second->read_group
        ) {

            throw std::runtime_error(
                "Paired output read groups differ"
            );
        }
    }

    if (
        options.format == OutputFormat::Fastq
        && !options.fastq.missing_quality_fill
    ) {

        if (
            !bundle.first.qualities
            || (
                bundle.second
                && !bundle.second->qualities
            )
        ) {

            throw std::runtime_error(
                "FASTQ output requires qualities for all mates"
            );
        }
    }
}

}  // anonymous namespace


struct UnifiedOutputWriter::Impl {

    UnifiedOutputOptions options;

    std::vector<fs::path> paths;

    std::unique_ptr<FastqWriter> first;

    std::unique_ptr<FastqWriter> second;

    std::unique_ptr<AlignmentWriter> alignment;

    std::uint64_t bundles = 0;

    std::uint64_t records = 0;

    bool closed = false;

    bool failed = false;
};


UnifiedOutputWriter::UnifiedOutputWriter(
    const std::filesystem::path& prefix,
    const UnifiedOutputOptions& options
)
    : impl_(std::make_unique<Impl>())
{
    impl_->options = options;

    const auto base = prefix.string();

    if (options.format == OutputFormat::Fastq) {

        const std::string extension =
            options.fastq.compressed
            ? ".fastq.gz"
            : ".fastq";

        impl_->paths.emplace_back(
            base + ".R1" + extension
        );

        if (options.layout == OutputLayout::PairedEnd) {

            impl_->paths.emplace_back(
                base + ".R2" + extension
            );
        }

        // Check all intended output paths before creating
        // any files. Private staging will provide the
        // production-level overwrite guarantee.

        for (const auto& path : impl_->paths) {

            if (fs::exists(fs::symlink_status(path))) {

                throw std::runtime_error(
                    "Output already exists: "
                    + path.string()
                );
            }
        }

        impl_->first =
            std::make_unique<FastqWriter>(
                impl_->paths.at(0),
                options.fastq
            );

        if (impl_->paths.size() == 2) {

            impl_->second =
                std::make_unique<FastqWriter>(
                    impl_->paths.at(1),
                    options.fastq
                );
        }

    } else {

        auto alignment_options =
            options.alignment;

        const bool cram =
            options.format == OutputFormat::Cram;

        alignment_options.format =
            cram
            ? AlignmentOutputFormat::Cram
            : AlignmentOutputFormat::Bam;

        impl_->paths.emplace_back(
            base + (cram ? ".cram" : ".bam")
        );

        impl_->alignment =
            std::make_unique<AlignmentWriter>(
                impl_->paths.front(),
                alignment_options
            );
    }
}


UnifiedOutputWriter::~UnifiedOutputWriter() = default;


void UnifiedOutputWriter::write(
    const OutputBundle& bundle
)
{
    if (impl_->closed || impl_->failed) {

        throw std::runtime_error(
            "Output writer is closed or failed"
        );
    }

    // Validate both mates before writing either.

    validate_bundle(bundle, impl_->options);

    try {

        if (impl_->alignment) {

            impl_->alignment->write(bundle.first);

            if (bundle.second) {

                impl_->alignment->write(
                    *bundle.second
                );
            }

        } else {

            impl_->first->write(bundle.first);

            if (bundle.second) {

                impl_->second->write(
                    *bundle.second
                );
            }
        }

    } catch (...) {

        // A partial bundle may have reached disk.
        // Such output must never be published.

        impl_->failed = true;

        throw;
    }

    ++impl_->bundles;

    impl_->records +=
        bundle.second ? 2 : 1;
}


void UnifiedOutputWriter::close()
{
    if (impl_->closed) {

        if (impl_->failed) {

            throw std::runtime_error(
                "Cannot finalize failed output"
            );
        }

        return;
    }

    try {

        if (impl_->first) {
            impl_->first->close();
        }

        if (impl_->second) {
            impl_->second->close();
        }

        if (impl_->alignment) {
            impl_->alignment->close();
        }

        impl_->closed = true;

    } catch (...) {

        impl_->failed = true;

        throw;
    }

    if (impl_->failed) {

        throw std::runtime_error(
            "Cannot finalize failed output"
        );
    }
}


std::uint64_t
UnifiedOutputWriter::bundles_written() const noexcept
{
    return impl_->bundles;
}


std::uint64_t
UnifiedOutputWriter::records_written() const noexcept
{
    return impl_->records;
}


bool UnifiedOutputWriter::failed() const noexcept
{
    return impl_->failed;
}


const std::vector<std::filesystem::path>&
UnifiedOutputWriter::output_paths() const noexcept
{
    return impl_->paths;
}

}  // namespace unidex
