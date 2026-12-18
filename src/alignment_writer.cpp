#include "unidex/alignment_writer.hpp"

#include <htslib/hts.h>
#include <htslib/sam.h>

#include <cctype>
#include <limits>
#include <stdexcept>
#include <set>

namespace unidex {

namespace {

void validate_metadata_string(
    const std::string& value
)
{
    for (const unsigned char c : value) {

        if (c < 32 || c >= 127) {

            throw std::runtime_error(
                "Invalid alignment metadata character"
            );
        }
    }
}


void validate_tag(
    const std::string& tag,
    const std::string& value
)
{
    if (
        tag.size() != 2
        || !std::isalpha(
            static_cast<unsigned char>(tag[0])
        )
        || !std::isalnum(
            static_cast<unsigned char>(tag[1])
        )
    ) {

        throw std::runtime_error(
            "Invalid SAM auxiliary tag: " + tag
        );
    }

    if (tag == "RG") {

        throw std::runtime_error(
            "Specify RG through read_group, "
            "not string_tags"
        );
    }

    validate_metadata_string(value);
}


std::uint16_t output_flags(OutputMate mate)
{
    switch (mate) {

        case OutputMate::Single:

            return BAM_FUNMAP;

        case OutputMate::First:

            return BAM_FUNMAP
                | BAM_FPAIRED
                | BAM_FMUNMAP
                | BAM_FREAD1;

        case OutputMate::Second:

            return BAM_FUNMAP
                | BAM_FPAIRED
                | BAM_FMUNMAP
                | BAM_FREAD2;
    }

    throw std::runtime_error(
        "Invalid output mate type"
    );
}

}  // anonymous namespace


struct AlignmentWriter::Impl {

    std::filesystem::path path;

    AlignmentWriterOptions options;

    htsFile* file = nullptr;

    sam_hdr_t* header = nullptr;

    bam1_t* record = nullptr;

    std::uint64_t count = 0;

    bool closed = false;


    ~Impl()
    {
        if (file) {
            sam_close(file);
        }

        if (header) {
            sam_hdr_destroy(header);
        }

        if (record) {
            bam_destroy1(record);
        }
    }


    void append_tag(
        const std::string& tag,
        const std::string& value
    )
    {
        if (
            value.size()
            >= static_cast<std::size_t>(
                std::numeric_limits<int>::max()
            )
        ) {

            throw std::runtime_error(
                "Alignment tag value is too long"
            );
        }

        if (
            bam_aux_append(
                record,
                tag.c_str(),
                'Z',
                static_cast<int>(value.size() + 1),
                reinterpret_cast<
                    const std::uint8_t*
                >(value.c_str())
            ) != 0
        ) {

            throw std::runtime_error(
                "Cannot append alignment tag: " + tag
            );
        }
    }
};


AlignmentWriter::AlignmentWriter(
    const std::filesystem::path& path,
    const AlignmentWriterOptions& options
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
            "Alignment compression level must be 0-9"
        );
    }

    if (options.threads < 1) {

        throw std::runtime_error(
            "Alignment writer requires at least one thread"
        );
    }

    if (options.codec_pool && options.threads != 1) {

        throw std::invalid_argument(
            "Shared alignment writer codec pool cannot "
            "be combined with independent threads"
        );
    }

    if (
        options.codec_pool
        && options.codec_queue_size < 1
    ) {

        throw std::invalid_argument(
            "Invalid alignment writer codec queue size"
        );
    }

    for (
        const auto& [id, sample]
        : options.read_groups
    ) {

        if (id.empty() || sample.empty()) {

            throw std::runtime_error(
                "Read group ID and sample cannot be empty"
            );
        }

        validate_metadata_string(id);

        validate_metadata_string(sample);
    }

    impl_->header = sam_hdr_init();

    if (!impl_->header) {

        throw std::runtime_error(
            "Cannot initialize alignment output header"
        );
    }

    if (
        sam_hdr_add_line(
            impl_->header,
            "HD",
            "VN", "1.6",
            "SO", "unsorted",
            nullptr
        ) != 0
    ) {

        throw std::runtime_error(
            "Cannot construct alignment header"
        );
    }

    for (
        const auto& [id, sample]
        : options.read_groups
    ) {

        if (
            sam_hdr_add_line(
                impl_->header,
                "RG",
                "ID", id.c_str(),
                "SM", sample.c_str(),
                nullptr
            ) != 0
        ) {

            throw std::runtime_error(
                "Cannot add read group: " + id
            );
        }
    }

    if (
        sam_hdr_add_line(
            impl_->header,
            "PG",
            "ID", "unidex",
            "PN", "unidex",
            nullptr
        ) != 0
    ) {

        throw std::runtime_error(
            "Cannot add UniDex program header"
        );
    }

    // The initial writer refuses existing files.
    // Production output will use private staging paths.

    if (
        std::filesystem::exists(
            std::filesystem::symlink_status(path)
        )
    ) {

        throw std::runtime_error(
            "Alignment output already exists: "
            + path.string()
        );
    }

    const std::string mode =
        (
            options.format == AlignmentOutputFormat::Bam
            ? "wb"
            : "wc"
        )
        + std::to_string(options.compression_level);

    impl_->file =
        sam_open(path.c_str(), mode.c_str());

    if (!impl_->file) {

        throw std::runtime_error(
            "Cannot create alignment output: "
            + path.string()
        );
    }

    if (
        options.format
        == AlignmentOutputFormat::Cram
    ) {

        if (
            hts_set_opt(
                impl_->file,
                CRAM_OPT_NO_REF,
                1
            ) != 0
        ) {

            throw std::runtime_error(
                "Cannot enable reference-free CRAM"
            );
        }
    }

    if (options.codec_pool) {

        htsThreadPool pool{
            options.codec_pool.get(),
            options.codec_queue_size
        };

        if (
            hts_set_thread_pool(
                impl_->file,
                &pool
            ) != 0
        ) {

            throw std::runtime_error(
                "Cannot attach shared alignment writer codec pool"
            );
        }

    } else if (options.threads > 1) {

        if (
            hts_set_threads(
                impl_->file,
                options.threads - 1
            ) != 0
        ) {

            throw std::runtime_error(
                "Cannot configure alignment writer threads"
            );
        }
    }

    if (
        sam_hdr_write(
            impl_->file,
            impl_->header
        ) != 0
    ) {

        throw std::runtime_error(
            "Cannot write alignment output header"
        );
    }

    impl_->record = bam_init1();

    if (!impl_->record) {

        throw std::runtime_error(
            "Cannot allocate output alignment record"
        );
    }
}


AlignmentWriter::~AlignmentWriter() = default;


void AlignmentWriter::write(
    const OutputRecord& record
)
{
    if (impl_->closed) {

        throw std::runtime_error(
            "Cannot write to closed alignment output"
        );
    }

    validate_output_record(record);

    // BAM read names have a maximum length of 254
    // characters, excluding their NUL terminator.

    if (
        record.name.size() > 254
        || record.name == "*"
        || record.name.find('@') != std::string::npos
    ) {

        throw std::runtime_error(
            "Invalid BAM/CRAM output read name"
        );
    }

    if (record.read_group) {

        if (
            !impl_->options.read_groups.contains(
                *record.read_group
            )
        ) {

            throw std::runtime_error(
                "Output RG is not declared in header: "
                + *record.read_group
            );
        }
    }

    for (
        const auto& [tag, value]
        : record.string_tags
    ) {

        validate_tag(tag, value);
    }

    const char* qualities =
        record.qualities
        ? reinterpret_cast<const char*>(
            record.qualities->data()
          )
        : nullptr;

    const int status = bam_set1(

        impl_->record,

        record.name.size(),

        record.name.c_str(),

        output_flags(record.mate),

        -1,    // Reference ID

        -1,    // Reference position

        0,     // Mapping quality

        0,     // Number of CIGAR operations

        nullptr,

        -1,    // Mate reference ID

        -1,    // Mate reference position

        0,     // Template length

        record.sequence.size(),

        record.sequence.c_str(),

        qualities,

        0      // Auxiliary storage reserved
    );

    if (status < 0) {

        throw std::runtime_error(
            "Cannot encode output alignment record"
        );
    }

    if (record.read_group) {

        impl_->append_tag(
            "RG",
            *record.read_group
        );
    }

    for (
        const auto& [tag, value]
        : record.string_tags
    ) {

        impl_->append_tag(tag, value);
    }

    if (record.inherited_tags) {
        std::set<std::string> seen;
        for (const auto& tag : *record.inherited_tags) {
            if (tag.name == "RG" || record.string_tags.contains(tag.name)) continue;
            validate_tag(tag.name, "");
            if (!seen.insert(tag.name).second || tag.typed_payload.empty()
                || tag.typed_payload.size() - 1 > static_cast<std::size_t>(std::numeric_limits<int>::max()))
                throw std::runtime_error("Invalid inherited auxiliary tag: " + tag.name);
            if (bam_aux_append(impl_->record, tag.name.c_str(), tag.typed_payload.front(),
                static_cast<int>(tag.typed_payload.size()-1),
                reinterpret_cast<const std::uint8_t*>(tag.typed_payload.data()+1)) != 0)
                throw std::runtime_error("Cannot append inherited auxiliary tag: " + tag.name);
        }
    }

    if (
        sam_write1(
            impl_->file,
            impl_->header,
            impl_->record
        ) < 0
    ) {

        throw std::runtime_error(
            "Alignment output write failed: "
            + impl_->path.string()
        );
    }

    ++impl_->count;
}


void AlignmentWriter::close()
{
    if (impl_->closed) {
        return;
    }

    const auto status =
        sam_close(impl_->file);

    impl_->file = nullptr;

    impl_->closed = true;

    if (status != 0) {

        throw std::runtime_error(
            "Alignment output close failed: "
            + impl_->path.string()
        );
    }
}


std::uint64_t
AlignmentWriter::records_written() const noexcept
{
    return impl_->count;
}

}  // namespace unidex
