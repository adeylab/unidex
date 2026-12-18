#pragma once
#include "unidex/sequencing_record.hpp"
#include <array>
#include <string_view>
#include <stdexcept>

namespace unidex {
// One parser, used for both serial and deferred FASTQ input.
template<class Fail>
inline void decode_fastq_fields(std::string_view header, std::string_view sequence,
    std::string_view separator, std::string_view qualities, int quality_offset,
    SequencingRecord& output, Fail&& fail)
{
    if (
        header.empty()
        || header.front() != '@'
    ) {

        fail(
            "FASTQ header must start with @"
        );
    }

    if (
        separator.empty()
        || separator.front() != '+'
    ) {

        fail(
            "FASTQ separator must start with +"
        );
    }

    if (sequence.empty()) {

        fail(
            "Empty FASTQ sequence"
        );
    }

    if (
        sequence.size()
        != qualities.size()
    ) {

        fail(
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

        fail(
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

            fail(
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

    output.sequence.resize(sequence.size());
    for (std::size_t i = 0; i < sequence.size(); ++i) {
        const char base = sequence[i];
        const auto normalized = nucleotide_table[static_cast<unsigned char>(base)];
        if (!normalized) fail("Invalid FASTQ nucleotide");
        output.sequence[i] = static_cast<char>(normalized);
    }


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
            - quality_offset;

        if (
            encoded > 126
            || phred < 0
            || phred > 93
        ) {

            fail(
                "Invalid FASTQ quality character"
            );
        }

        decoded[i] =
            static_cast<std::uint8_t>(phred);
    }

    output.inherited_tags.reset();
    output.read_group.reset();

    output.alignment_flags = 0;

}

inline std::string_view p08_raw_line(std::string_view& text) {
    const auto i = text.find('\n');
    if (i == std::string_view::npos) throw std::runtime_error("Truncated raw FASTQ chunk");
    auto line = text.substr(0,i);
    text.remove_prefix(i+1);
    if (line.ends_with('\r')) line.remove_suffix(1);
    if (line.find('\0') != std::string_view::npos) throw std::runtime_error("Unexpected NUL character");
    return line;
}
inline void p08_decode_raw_record(std::string_view& text, int offset, SequencingRecord& record) {
    const auto h=p08_raw_line(text), s=p08_raw_line(text), p=p08_raw_line(text), q=p08_raw_line(text);
    decode_fastq_fields(h,s,p,q,offset,record,[](const char* message){throw std::runtime_error(message);});
}
} // namespace unidex
