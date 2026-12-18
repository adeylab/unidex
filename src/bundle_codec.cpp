#include "unidex/bundle_codec.hpp"

#include <zlib.h>

#include <limits>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

constexpr std::string_view magic = "UDB2";

[[noreturn]]
void invalid(const std::string& reason)
{
    throw std::runtime_error(
        "Invalid molecular spool frame: " + reason
    );
}

void ensure_capacity(
    const std::string& output,
    std::size_t additional
)
{
    if (
        output.size() > maximum_bundle_payload_bytes
        || additional >
            maximum_bundle_payload_bytes - output.size()
    ) {
        invalid("payload exceeds size limit");
    }
}

void put_u8(
    std::string& output,
    std::uint8_t value
)
{
    ensure_capacity(output, 1);

    output.push_back(
        static_cast<char>(value)
    );
}

void put_u32(
    std::string& output,
    std::uint32_t value
)
{
    ensure_capacity(output, 4);

    for (unsigned shift = 0; shift < 32; shift += 8) {

        output.push_back(
            static_cast<char>(
                (value >> shift) & 0xffU
            )
        );
    }
}

void put_bytes(
    std::string& output,
    std::string_view value
)
{
    if (
        value.size() >
        std::numeric_limits<std::uint32_t>::max()
    ) {
        invalid("field exceeds size limit");
    }

    put_u32(
        output,
        static_cast<std::uint32_t>(value.size())
    );

    ensure_capacity(output, value.size());

    output.append(value);
}

std::uint32_t get_u32(
    std::string_view input,
    std::size_t offset
)
{
    if (
        offset > input.size()
        || input.size() - offset < 4
    ) {
        invalid("truncated integer");
    }

    std::uint32_t value = 0;

    for (unsigned i = 0; i < 4; ++i) {

        value |=
            static_cast<std::uint32_t>(
                static_cast<unsigned char>(
                    input[offset + i]
                )
            ) << (8 * i);
    }

    return value;
}

std::uint32_t checksum(std::string_view payload)
{
    return static_cast<std::uint32_t>(
        crc32(
            0,
            reinterpret_cast<const Bytef*>(
                payload.data()
            ),
            static_cast<uInt>(payload.size())
        )
    );
}

class Cursor {

public:

    explicit Cursor(std::string_view input)
        : input_(input)
    {
    }

    std::size_t remaining() const noexcept
    {
        return input_.size() - offset_;
    }

    std::uint8_t u8()
    {
        if (!remaining()) {
            invalid("truncated byte");
        }

        return static_cast<std::uint8_t>(
            input_[offset_++]
        );
    }

    std::uint32_t u32()
    {
        const auto value = get_u32(
            input_, offset_
        );

        offset_ += 4;

        return value;
    }

    bool presence()
    {
        const auto value = u8();

        if (value > 1) {
            invalid("invalid optional-field marker");
        }

        return value == 1;
    }

    std::string_view bytes()
    {
        const auto length = u32();

        if (length > remaining()) {
            invalid("truncated length-prefixed field");
        }

        const auto value = input_.substr(
            offset_, length
        );

        offset_ += length;

        return value;
    }

    std::string string()
    {
        return std::string(bytes());
    }

private:

    std::string_view input_;

    std::size_t offset_ = 0;
};

void validate_bundle(const OutputBundle& bundle)
{
    validate_output_record(bundle.first);

    if (bundle.second) {

        validate_output_record(*bundle.second);

        if (
            bundle.first.mate != OutputMate::First
            || bundle.second->mate != OutputMate::Second
            || bundle.first.name != bundle.second->name
        ) {
            invalid("invalid paired molecular bundle");
        }

    } else if (
        bundle.first.mate != OutputMate::Single
    ) {
        invalid("invalid single-end molecular bundle");
    }
}

std::uint8_t encode_mate(OutputMate mate)
{
    switch (mate) {

        case OutputMate::Single:
            return 0;

        case OutputMate::First:
            return 1;

        case OutputMate::Second:
            return 2;
    }

    invalid("unknown mate designation");
}

OutputMate decode_mate(std::uint8_t value)
{
    switch (value) {

        case 0:
            return OutputMate::Single;

        case 1:
            return OutputMate::First;

        case 2:
            return OutputMate::Second;

        default:
            invalid("unknown mate designation");
    }
}

void encode_record(
    std::string& payload,
    const OutputRecord& record
)
{
    put_bytes(payload, record.name);

    put_bytes(payload, record.sequence);

    put_u8(
        payload,
        record.qualities.has_value() ? 1 : 0
    );

    if (record.qualities) {

        const auto& qualities = *record.qualities;

        put_bytes(
            payload,
            std::string_view(
                reinterpret_cast<const char*>(
                    qualities.data()
                ),
                qualities.size()
            )
        );
    }

    put_u8(
        payload,
        encode_mate(record.mate)
    );

    put_u8(
        payload,
        record.read_group.has_value() ? 1 : 0
    );

    if (record.read_group) {

        put_bytes(payload, *record.read_group);
    }

    if (
        record.string_tags.size()
        > std::numeric_limits<std::uint32_t>::max()
    ) {
        invalid("too many auxiliary tags");
    }

    put_u32(
        payload,
        static_cast<std::uint32_t>(
            record.string_tags.size()
        )
    );

    for (
        const auto& [key, value] :
        record.string_tags
    ) {
        put_bytes(payload, key);

        put_bytes(payload, value);
    }
    const auto count = record.inherited_tags ? record.inherited_tags->size() : 0;
    if (count > std::numeric_limits<std::uint32_t>::max()) invalid("too many inherited tags");
    put_u32(payload, static_cast<std::uint32_t>(count));
    if (record.inherited_tags)
        for (const auto& tag : *record.inherited_tags) {
            put_bytes(payload, tag.name);
            put_bytes(payload, tag.typed_payload);
        }
}

OutputRecord decode_record(Cursor& cursor)
{
    OutputRecord result;

    result.name = cursor.string();

    result.sequence = cursor.string();

    if (cursor.presence()) {

        const auto raw = cursor.bytes();

        if (raw.size() != result.sequence.size()) {
            invalid("incorrect quality length");
        }

        result.qualities.emplace(
            raw.begin(), raw.end()
        );
    }

    result.mate = decode_mate(cursor.u8());

    if (cursor.presence()) {

        result.read_group = cursor.string();
    }

    const auto tags = cursor.u32();

    // Each tag requires at least two length fields.

    if (tags > cursor.remaining() / 8) {
        invalid("impossible auxiliary tag count");
    }

    for (std::uint32_t i = 0; i < tags; ++i) {

        auto key = cursor.string();

        auto value = cursor.string();

        const auto inserted =
            result.string_tags.emplace(
                std::move(key),
                std::move(value)
            ).second;

        if (!inserted) {
            invalid("duplicate auxiliary tag");
        }
    }

    const auto inherited = cursor.u32();
    if (inherited > cursor.remaining()/8) invalid("impossible inherited auxiliary tag count");
    if (inherited) {
        InheritedAlignmentTags tags;
        tags.reserve(inherited);
        for (std::uint32_t i = 0; i < inherited; ++i) {
            auto name = cursor.string();
            auto typed = cursor.string();
            if (name.size() != 2 || typed.empty()) invalid("invalid inherited auxiliary tag");
            tags.push_back({std::move(name), std::move(typed)});
        }
        result.inherited_tags = std::make_shared<const InheritedAlignmentTags>(std::move(tags));
    }
    return result;
}

std::size_t check_header(std::string_view header)
{
    if (header.size() < bundle_frame_header_bytes) {
        invalid("truncated frame header");
    }

    if (header.substr(0, 4) != magic) {
        invalid("unknown magic or version");
    }

    const auto length = get_u32(header, 4);

    if (
        length == 0
        || length > maximum_bundle_payload_bytes
    ) {
        invalid("invalid payload length");
    }

    return length;
}

} // anonymous namespace


std::string encode_bundle(
    const OutputBundle& bundle
)
{
    validate_bundle(bundle);

    std::string payload;

    put_u8(payload, bundle.second ? 2 : 1);

    encode_record(payload, bundle.first);

    if (bundle.second) {

        encode_record(payload, *bundle.second);
    }

    std::string frame;

    frame.reserve(
        bundle_frame_header_bytes
        + payload.size()
    );

    frame.append(magic);

    put_u32(
        frame,
        static_cast<std::uint32_t>(
            payload.size()
        )
    );

    put_u32(frame, checksum(payload));

    frame.append(payload);

    return frame;
}


OutputBundle decode_bundle(
    std::string_view frame
)
{
    const auto length = check_header(frame);

    if (
        frame.size() - bundle_frame_header_bytes
        != length
    ) {
        invalid("incorrect frame length");
    }

    const auto payload = frame.substr(
        bundle_frame_header_bytes
    );

    if (checksum(payload) != get_u32(frame, 8)) {
        invalid("CRC32 mismatch");
    }

    Cursor cursor(payload);

    const auto mates = cursor.u8();

    if (mates != 1 && mates != 2) {
        invalid("invalid mate count");
    }

    OutputBundle result;

    result.first = decode_record(cursor);

    if (mates == 2) {

        result.second = decode_record(cursor);
    }

    if (cursor.remaining()) {
        invalid("unexpected trailing payload");
    }

    validate_bundle(result);

    return result;
}


bool read_spooled_bundle(
    std::istream& input,
    OutputBundle& bundle
)
{
    char header[bundle_frame_header_bytes];

    input.read(
        header,
        sizeof(header)
    );

    if (
        input.gcount() == 0
        && input.eof()
        && !input.bad()
    ) {
        return false;
    }

    if (
        !input
        || input.gcount() != sizeof(header)
    ) {
        invalid("truncated spool header");
    }

    const std::string_view view(
        header,
        sizeof(header)
    );

    const auto length = check_header(view);

    std::string frame(view);

    frame.resize(
        bundle_frame_header_bytes + length
    );

    input.read(
        frame.data() + bundle_frame_header_bytes,
        static_cast<std::streamsize>(length)
    );

    if (
        !input
        || input.gcount()
            != static_cast<std::streamsize>(length)
    ) {
        invalid("truncated spool payload");
    }

    auto decoded = decode_bundle(frame);

    bundle = std::move(decoded);

    return true;
}

} // namespace unidex
