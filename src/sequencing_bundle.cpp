#include "unidex/sequencing_bundle.hpp"

#include <set>
#include <stdexcept>
#include <utility>

namespace unidex {

struct BundleReader::Impl {

    struct Source {

        InputStreamSpec specification;

        std::unique_ptr<FastqReader> fastq;

        std::unique_ptr<AlignmentReader> alignment;

        bool next(SequencingRecord& record)
        {
            if (fastq) {
                return fastq->next(record);
            }

            return alignment->next(record);
        }
    };

    BundleReaderOptions options;

    std::vector<Source> sources;

    std::uint64_t count = 0;

    bool finished = false;
};


BundleReader::BundleReader(
    const std::vector<InputStreamSpec>& streams,
    const BundleReaderOptions& options
)
    : impl_(std::make_unique<Impl>())
{
    impl_->options = options;

    if (streams.empty()) {

        throw std::runtime_error(
            "At least one input stream is required"
        );
    }

    std::set<std::string> names;

    std::set<std::filesystem::path> paths;

    for (const auto& stream : streams) {

        if (
            stream.name.empty()
            || !names.insert(stream.name).second
        ) {

            throw std::runtime_error(
                "Empty or repeated logical stream name: "
                + stream.name
            );
        }

        if (!std::filesystem::is_regular_file(
                stream.path
            )) {

            throw std::runtime_error(
                "Input file not found: "
                + stream.path.string()
            );
        }

        const auto canonical =
            std::filesystem::canonical(
                stream.path
            );

        if (!paths.insert(canonical).second) {

            throw std::runtime_error(
                "Input file assigned to multiple streams: "
                + canonical.string()
            );
        }

        if (
            stream.format
                == InputRecordFormat::Alignment
            && streams.size() != 1
        ) {

            throw std::runtime_error(
                "Multiple-stream alignment input "
                "is not implemented yet"
            );
        }

        Impl::Source source;

        source.specification = stream;

        if (
            stream.format
            == InputRecordFormat::Fastq
        ) {

            source.fastq =
                std::make_unique<FastqReader>(
                    stream.path,
                    options.fastq
                );

        } else {

            source.alignment =
                std::make_unique<AlignmentReader>(
                    stream.path,
                    options.alignment
                );
        }

        impl_->sources.push_back(
            std::move(source)
        );
    }
}


BundleReader::~BundleReader() = default;


std::uint64_t
BundleReader::bundles_read() const noexcept
{
    return impl_->count;
}


bool BundleReader::next(
    SequencingBundle& output
)
{
    if (impl_->finished) {
        return false;
    }

    std::vector<std::string> ended;

    std::vector<std::string> available;

    std::string expected_identity;

    std::string expected_stream;

    for (auto& source : impl_->sources) {

        const auto& stream =
            source.specification.name;

        auto& record =
            output.streams[stream];

        if (!source.next(record)) {

            ended.push_back(stream);

            continue;
        }

        available.push_back(stream);

        auto identity = record.name;

        if (
            source.fastq
            && impl_->options.strip_mate_suffix
        ) {

            identity =
                normalize_read_identity(
                    identity
                );
        }

        if (identity.empty()) {

            throw std::runtime_error(
                "Empty normalized read identity "
                "in stream " + stream
            );
        }

        if (expected_stream.empty()) {

            expected_identity = identity;

            expected_stream = stream;

        } else if (
            impl_->options.validate_read_names
            && identity != expected_identity
        ) {

            throw std::runtime_error(
                "Read synchronization failure at bundle "
                + std::to_string(impl_->count + 1)
                + ": "
                + expected_stream
                + "=" + expected_identity
                + ", "
                + stream
                + "=" + identity
            );
        }
    }

    if (ended.size() == impl_->sources.size()) {

        impl_->finished = true;

        output.streams.clear();

        output.identity.clear();

        output.ordinal = 0;

        return false;
    }

    if (!ended.empty()) {

        throw std::runtime_error(
            "Input streams have different record counts "
            "at bundle "
            + std::to_string(impl_->count + 1)
            + ": "
            + ended.front()
            + " ended before "
            + available.front()
        );
    }

    // Remove stale entries if the caller reused a bundle
    // previously populated by another reader.

    for (
        auto it = output.streams.begin();
        it != output.streams.end();
    ) {

        bool found = false;

        for (const auto& source : impl_->sources) {

            if (
                source.specification.name
                == it->first
            ) {
                found = true;
                break;
            }
        }

        if (!found) {

            it = output.streams.erase(it);

        } else {

            ++it;
        }
    }

    output.identity =
        std::move(expected_identity);

    output.ordinal =
        ++impl_->count;

    return true;
}

}  // namespace unidex
