#include "unidex/alignment_reader.hpp"

#include <htslib/hts.h>
#include <htslib/sam.h>

#include <memory>
#include <stdexcept>
#include <sstream>
#include <set>
#include <string>

namespace unidex {

namespace {

struct FileDeleter {

    void operator()(htsFile* file) const noexcept
    {
        if (file) {
            hts_close(file);
        }
    }
};


struct HeaderDeleter {

    void operator()(sam_hdr_t* header) const noexcept
    {
        if (header) {
            sam_hdr_destroy(header);
        }
    }
};


struct RecordDeleter {

    void operator()(bam1_t* record) const noexcept
    {
        if (record) {
            bam_destroy1(record);
        }
    }
};

}  // anonymous namespace


struct AlignmentReader::Impl {

    std::filesystem::path path;

    std::shared_ptr<hts_tpool> codec_pool;

    std::unique_ptr<
        htsFile,
        FileDeleter
    > file;

    std::unique_ptr<
        sam_hdr_t,
        HeaderDeleter
    > header;

    std::unique_ptr<
        bam1_t,
        RecordDeleter
    > record;

    std::uint64_t count = 0;
};


AlignmentReader::AlignmentReader(
    const std::filesystem::path& input,
    const AlignmentReaderOptions& options
)
    : impl_(std::make_unique<Impl>())
{
    impl_->path = input;

    if (options.threads < 1) {

        throw std::runtime_error(
            "Alignment reader requires at least one thread"
        );
    }

    if (options.codec_pool && options.threads != 1) {

        throw std::invalid_argument(
            "Shared alignment codec pool cannot be combined "
            "with independent reader threads"
        );
    }

    if (
        options.codec_pool
        && options.codec_queue_size < 1
    ) {
        throw std::invalid_argument(
            "Invalid alignment codec queue size"
        );
    }

    impl_->codec_pool = options.codec_pool;

    impl_->file.reset(
        sam_open(input.c_str(), "r")
    );

    if (!impl_->file) {

        throw std::runtime_error(
            "Cannot open alignment input: "
            + input.string()
        );
    }

    if (!options.reference.empty()) {

        if (
            hts_set_fai_filename(
                impl_->file.get(),
                options.reference.c_str()
            ) != 0
        ) {

            throw std::runtime_error(
                "Cannot configure alignment reference: "
                + options.reference.string()
            );
        }
    }

    if (impl_->codec_pool) {

        htsThreadPool pool{
            impl_->codec_pool.get(),
            options.codec_queue_size
        };

        if (
            hts_set_thread_pool(
                impl_->file.get(),
                &pool
            ) != 0
        ) {
            throw std::runtime_error(
                "Cannot attach shared alignment codec pool"
            );
        }

    } else if (options.threads > 1) {

        if (
            hts_set_threads(
                impl_->file.get(),
                options.threads - 1
            ) != 0
        ) {

            throw std::runtime_error(
                "Cannot configure alignment reader threads"
            );
        }
    }

    impl_->header.reset(
        sam_hdr_read(impl_->file.get())
    );

    if (!impl_->header) {

        throw std::runtime_error(
            "Cannot read alignment header: "
            + input.string()
        );
    }

    impl_->record.reset(
        bam_init1()
    );

    if (!impl_->record) {

        throw std::runtime_error(
            "Cannot allocate alignment record"
        );
    }
}


AlignmentReader::~AlignmentReader() = default;


std::vector<std::string>
AlignmentReader::header_read_groups() const
{
    const char* header_text =
        sam_hdr_str(impl_->header.get());

    if (!header_text) {

        throw std::runtime_error(
            "Cannot access alignment header: "
            + impl_->path.string()
        );
    }

    std::istringstream lines(header_text);

    std::string line;

    std::vector<std::string> groups;

    std::set<std::string> seen;

    while (std::getline(lines, line)) {

        if (!line.starts_with("@RG\t")) {
            continue;
        }

        std::istringstream fields(line);

        std::string field;

        std::string id;

        while (std::getline(fields, field, '\t')) {

            if (field.starts_with("ID:")) {

                id = field.substr(3);

                break;
            }
        }

        if (id.empty()) {

            throw std::runtime_error(
                "Read group header lacks an ID: "
                + impl_->path.string()
            );
        }

        if (!seen.insert(id).second) {

            throw std::runtime_error(
                "Repeated read group ID: " + id
            );
        }

        groups.push_back(id);
    }

    return groups;
}


std::uint64_t
AlignmentReader::records_read() const noexcept
{
    return impl_->count;
}


bool AlignmentReader::next(
    SequencingRecord& output
)
{
    const auto status = sam_read1(
        impl_->file.get(),
        impl_->header.get(),
        impl_->record.get()
    );

    if (status == -1) {
        return false;
    }

    if (status < -1) {

        throw std::runtime_error(
            "Alignment decoding failed in "
            + impl_->path.string()
            + " after "
            + std::to_string(impl_->count)
            + " records"
        );
    }

    const auto* record =
        impl_->record.get();

    const auto length =
        static_cast<std::size_t>(
            record->core.l_qseq
        );

    ++impl_->count;

    output.ordinal = impl_->count;

    output.name =
        bam_get_qname(record);

    output.header_comment.clear();

    output.alignment_flags =
        record->core.flag;

    // Decode packed BAM nucleotide representation.

    const auto* packed_sequence =
        bam_get_seq(record);

    output.sequence.resize(length);

    for (
        std::size_t i = 0;
        i < length;
        ++i
    ) {

        output.sequence[i] =
            seq_nt16_str[
                bam_seqi(packed_sequence, i)
            ];
    }

    // Preserve numeric Phred scores.
    // BAM represents unavailable qualities as 0xff.

    const auto* qualities =
        bam_get_qual(record);

    if (length == 0) {

        output.qualities.reset();

    } else {

        if (qualities[0] == 0xff) {

            output.qualities.reset();

            for (
                std::size_t i = 1;
                i < length;
                ++i
            ) {

                if (qualities[i] != 0xff) {

                    throw std::runtime_error(
                        "Inconsistent missing quality values: "
                        + output.name
                    );
                }
            }

        } else {

            for (
                std::size_t i = 0;
                i < length;
                ++i
            ) {

                if (qualities[i] > 93) {

                    throw std::runtime_error(
                        "Invalid Phred quality value: "
                        + output.name
                    );
                }
            }

            if (!output.qualities) {
                output.qualities.emplace();
            }

            output.qualities->assign(
                qualities,
                qualities + length
            );
        }
    }

    // Reset metadata between records to prevent
    // a missing tag from inheriting an earlier value.

    output.read_group.reset();

    const auto* rg =
        bam_aux_get(record, "RG");

    if (rg) {

        if (*rg != 'Z') {

            throw std::runtime_error(
                "RG tag is not a string: "
                + output.name
            );
        }

        const auto* value =
            bam_aux2Z(rg);

        if (!value) {

            throw std::runtime_error(
                "Cannot decode RG tag: "
                + output.name
            );
        }

        output.read_group =
            std::string(value);
    }

    return true;
}

}  // namespace unidex
