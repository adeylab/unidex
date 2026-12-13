#include "unidex/fastq_reader.hpp"

#include <zlib.h>
#include <htslib/bgzf.h>
#include <htslib/thread_pool.h>

#include <fstream>
#include <string_view>
#include <vector>

#include <algorithm>
#include <array>
#include <cctype>
#include <cstring>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

constexpr std::size_t BUFFER_SIZE =
    1024 * 1024;

// Detect the BGZF BC extra field without consuming
// any bytes from the actual decoding stream.
bool has_bgzf_header(
    const std::filesystem::path& path
)
{
    std::ifstream file(path, std::ios::binary);

    if (!file) {
        throw std::runtime_error(
            "Cannot open FASTQ input: "
            + path.string()
        );
    }

    std::array<unsigned char, 12> header{};

    if (!file.read(
            reinterpret_cast<char*>(header.data()),
            header.size()
        )) {
        return false;
    }

    if (
        header[0] != 0x1f
        || header[1] != 0x8b
        || header[2] != 8
        || !(header[3] & 4)
    ) {
        return false;
    }

    const std::size_t extra_length =
        header[10]
        | (std::size_t(header[11]) << 8);

    std::vector<unsigned char> extra(extra_length);

    if (!file.read(
            reinterpret_cast<char*>(extra.data()),
            extra.size()
        )) {
        return false;
    }

    std::size_t pos = 0;

    while (pos + 4 <= extra.size()) {

        const std::size_t len =
            extra[pos + 2]
            | (std::size_t(extra[pos + 3]) << 8);

        if (pos + 4 + len > extra.size())
            return false;

        if (
            extra[pos] == 'B'
            && extra[pos + 1] == 'C'
            && len == 2
        ) {
            return true;
        }

        pos += 4 + len;
    }

    return false;
}

}  // anonymous namespace


struct FastqReader::Impl {

    std::filesystem::path path;

    gzFile file = nullptr;

    BGZF* bgzf = nullptr;

    std::shared_ptr<hts_tpool> codec_pool;

    std::array<char, BUFFER_SIZE> buffer;

    std::size_t position = 0;

    std::size_t available = 0;

    std::uint64_t count = 0;

    std::uint64_t line_number = 0;

    int quality_offset = 33;

    bool eof = false;

    // Reused for the lifetime of this physical reader.
    std::string header_workspace;
    std::string sequence_workspace;
    std::string separator_workspace;
    std::string quality_workspace;


    ~Impl()
    {
        if (bgzf) {
            bgzf_close(bgzf);
        }

        if (file) {
            gzclose(file);
        }
    }


    [[noreturn]]
    void fail(const std::string& message) const
    {
        throw std::runtime_error(
            path.string()
            + ": line "
            + std::to_string(line_number)
            + ", record "
            + std::to_string(count + 1)
            + ": "
            + message
        );
    }


    bool refill()
    {
        if (eof) {
            return false;
        }

        std::ptrdiff_t n = 0;

        if (bgzf) {

            n = bgzf_read(
                bgzf,
                buffer.data(),
                buffer.size()
            );

            if (n < 0) {
                fail("BGZF decompression/read error");
            }

        } else {

            n = gzread(
                file,
                buffer.data(),
                static_cast<unsigned int>(
                    buffer.size()
                )
            );

            int error_code = Z_OK;

            const char* message =
                gzerror(file, &error_code);

            if (
                n < 0
                || (
                    error_code != Z_OK
                    && error_code != Z_STREAM_END
                )
            ) {
                fail(
                    "FASTQ decompression/read error: "
                    + std::string(
                        message ? message : "unknown"
                    )
                );
            }
        }

        if (n == 0) {

            eof = true;

            return false;
        }

        position = 0;

        available =
            static_cast<std::size_t>(n);

        return true;
    }


    bool getline(std::string& output)
    {
        output.clear();

        while (true) {

            if (position == available) {

                if (!refill()) {

                    if (output.empty()) {
                        return false;
                    }

                    // Allow a final line without
                    // a terminating newline.

                    break;
                }
            }

            const char* begin =
                buffer.data() + position;

            const auto remaining =
                available - position;

            const auto* newline =
                static_cast<const char*>(
                    std::memchr(
                        begin,
                        '\n',
                        remaining
                    )
                );

            if (newline) {

                const auto length =
                    static_cast<std::size_t>(
                        newline - begin
                    );

                output.append(begin, length);

                position += length + 1;

                break;
            }

            output.append(begin, remaining);

            position = available;
        }

        ++line_number;

        // Support CRLF as well as LF line endings.

        if (
            !output.empty()
            && output.back() == '\r'
        ) {
            output.pop_back();
        }

        if (
            output.find('\0')
            != std::string::npos
        ) {
            fail("Unexpected NUL character");
        }

        return true;
    }
};


FastqReader::FastqReader(
    const std::filesystem::path& input,
    const FastqReaderOptions& options
)
    : impl_(std::make_unique<Impl>())
{
    impl_->path = input;

    if (
        options.quality_offset != 33
        && options.quality_offset != 64
    ) {

        throw std::runtime_error(
            "FASTQ quality offset must be 33 or 64"
        );
    }

    impl_->quality_offset =
        options.quality_offset;

    bool use_bgzf = false;

    if (options.backend != FastqBackend::Zlib) {

        use_bgzf = has_bgzf_header(input);

        if (
            options.backend == FastqBackend::Bgzf
            && !use_bgzf
        ) {
            throw std::runtime_error(
                "BGZF backend requires BGZF input: "
                + input.string()
            );
        }
    }

    if (use_bgzf) {

        impl_->bgzf = bgzf_open(
            input.c_str(), "r"
        );

        if (!impl_->bgzf) {
            throw std::runtime_error(
                "Cannot open BGZF FASTQ: "
                + input.string()
            );
        }

        impl_->codec_pool = options.codec_pool;

        if (impl_->codec_pool) {

            if (options.codec_queue_size < 1) {
                throw std::runtime_error(
                    "Invalid BGZF codec queue size"
                );
            }

            if (
                bgzf_thread_pool(
                    impl_->bgzf,
                    impl_->codec_pool.get(),
                    options.codec_queue_size
                ) != 0
            ) {
                throw std::runtime_error(
                    "Cannot attach BGZF codec pool"
                );
            }
        }

        return;
    }

    impl_->file =
        gzopen(input.c_str(), "rb");

    if (!impl_->file) {

        throw std::runtime_error(
            "Cannot open FASTQ input: "
            + input.string()
        );
    }

    if (
        gzbuffer(
            impl_->file,
            BUFFER_SIZE
        ) != 0
    ) {

        throw std::runtime_error(
            "Cannot configure FASTQ input buffer"
        );
    }
}


FastqReader::~FastqReader() = default;


std::uint64_t
FastqReader::records_read() const noexcept
{
    return impl_->count;
}


std::string normalize_read_identity(
    const std::string& name
)
{
    // Handle legacy Illumina mate suffixes.
    // Do not modify other parts of the identifier.

    if (
        name.ends_with("/1")
        || name.ends_with("/2")
    ) {

        return name.substr(
            0,
            name.size() - 2
        );
    }

    return name;
}


bool FastqReader::next(
    SequencingRecord& output
)
{
    auto& header = impl_->header_workspace;
    auto& sequence = impl_->sequence_workspace;
    auto& separator = impl_->separator_workspace;
    auto& qualities = impl_->quality_workspace;

    if (!impl_->getline(header)) {
        return false;
    }

    if (
        header.empty()
        || header.front() != '@'
    ) {

        impl_->fail(
            "FASTQ header must start with @"
        );
    }

    if (
        !impl_->getline(sequence)
        || !impl_->getline(separator)
        || !impl_->getline(qualities)
    ) {

        impl_->fail(
            "Truncated FASTQ record"
        );
    }

    if (
        separator.empty()
        || separator.front() != '+'
    ) {

        impl_->fail(
            "FASTQ separator must start with +"
        );
    }

    if (sequence.empty()) {

        impl_->fail(
            "Empty FASTQ sequence"
        );
    }

    if (
        sequence.size()
        != qualities.size()
    ) {

        impl_->fail(
            "Sequence and quality lengths differ"
        );
    }

    const auto header_body =
        std::string_view(header).substr(1);

    const auto split =
        header_body.find_first_of(" \t");

    const auto name =
        header_body.substr(0, split);

    if (name.empty()) {

        impl_->fail(
            "Empty FASTQ read identifier"
        );
    }

    // The optional + line identifier must agree
    // with the corresponding header identifier.

    if (separator.size() > 1) {

        auto plus_body =
            std::string_view(separator).substr(1);

        if (plus_body.starts_with('@')) {
            plus_body.remove_prefix(1);
        }

        const auto plus_split =
            plus_body.find_first_of(" \t");

        const auto plus_name =
            plus_body.substr(0, plus_split);

        if (plus_name != name) {

            impl_->fail(
                "FASTQ separator identifier differs "
                "from header identifier"
            );
        }
    }

    output.name = name;

    output.header_comment.clear();

    if (split != std::string::npos) {

        const auto comment_start =
            header_body.find_first_not_of(
                " \t", split
            );

        if (comment_start != std::string::npos) {

            output.header_comment =
                header_body.substr(
                    comment_start
                );
        }
    }

    // Preserve standard nucleotide ambiguity symbols.
    // Barcode matching will define its own policy.

    // The accepted FASTQ alphabet is ASCII. One table operation
    // normalizes and validates each nucleotide, including IUPAC ambiguity.
    static constexpr auto nucleotide_table = [] {
        std::array<unsigned char, 256> table{};
        for (unsigned char c : std::string_view("ACGTNMRWSYKVHDB")) {
            table[c] = c;
            table[c + ('a' - 'A')] = c;
        }
        return table;
    }();

    for (char& base : sequence) {
        const auto normalized = nucleotide_table[static_cast<unsigned char>(base)];
        if (!normalized) impl_->fail("Invalid FASTQ nucleotide");
        base = static_cast<char>(normalized);
    }

    output.sequence.swap(sequence);

    if (!output.qualities) {
        output.qualities.emplace();
    }

    auto& decoded =
        *output.qualities;

    decoded.resize(qualities.size());

    for (
        std::size_t i = 0;
        i < qualities.size();
        ++i
    ) {

        const auto encoded =
            static_cast<unsigned char>(
                qualities[i]
            );

        const int phred =
            static_cast<int>(encoded)
            - impl_->quality_offset;

        if (
            encoded > 126
            || phred < 0
            || phred > 93
        ) {

            impl_->fail(
                "Invalid FASTQ quality character"
            );
        }

        decoded[i] =
            static_cast<std::uint8_t>(phred);
    }

    output.read_group.reset();

    output.alignment_flags = 0;

    output.ordinal = ++impl_->count;

    return true;
}

}  // namespace unidex
