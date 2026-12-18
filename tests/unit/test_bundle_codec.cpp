#include "unidex/bundle_codec.hpp"

#include <catch2/catch_test_macros.hpp>

#include <random>
#include <sstream>

using namespace unidex;

namespace {

OutputRecord make_record(
    OutputMate mate = OutputMate::Single
)
{
    OutputRecord result;

    result.name = "ACGT-AGCT-TGCA:42";

    result.sequence = "ACGTNNACGT";

    result.qualities =
        std::vector<std::uint8_t>{
            0, 10, 20, 30, 40,
            50, 60, 70, 80, 93
        };

    result.mate = mate;
    result.inherited_tags = std::make_shared<const InheritedAlignmentTags>(
        InheritedAlignmentTags{{"NM", std::string("i\x03\x00\x00\x00", 5)}});

    result.read_group = "Z0042";

    result.string_tags = {
        {"ba", "ACGT"},
        {"bb", "AGCT"},
        {"RX", "TGCA"},
        {"XY", ""}
    };

    return result;
}

void check_record(
    const OutputRecord& expected,
    const OutputRecord& observed
)
{
    CHECK(observed.name == expected.name);

    CHECK(observed.sequence == expected.sequence);

    CHECK(observed.qualities == expected.qualities);

    CHECK(observed.mate == expected.mate);

    CHECK(observed.read_group == expected.read_group);

    CHECK(observed.string_tags == expected.string_tags);
    REQUIRE(bool(observed.inherited_tags) == bool(expected.inherited_tags));
    if (expected.inherited_tags)
        CHECK(*observed.inherited_tags == *expected.inherited_tags);
}

void check_bundle(
    const OutputBundle& expected,
    const OutputBundle& observed
)
{
    check_record(expected.first, observed.first);

    REQUIRE(
        expected.second.has_value()
        == observed.second.has_value()
    );

    if (expected.second) {

        check_record(
            *expected.second,
            *observed.second
        );
    }
}

OutputBundle make_pair()
{
    OutputBundle bundle;

    bundle.first = make_record(OutputMate::First);

    bundle.second = make_record(OutputMate::Second);

    bundle.second->sequence = "TGCATGCA";

    bundle.second->qualities =
        std::vector<std::uint8_t>(
            8, 36
        );

    return bundle;
}

} // anonymous namespace


TEST_CASE(
    "Bundle codec preserves single-end fields",
    "[bundle_codec]"
)
{
    OutputBundle original;

    original.first = make_record();

    check_bundle(
        original,
        decode_bundle(encode_bundle(original))
    );
}


TEST_CASE(
    "Bundle codec preserves complete paired molecules",
    "[bundle_codec]"
)
{
    const auto original = make_pair();

    check_bundle(
        original,
        decode_bundle(encode_bundle(original))
    );
}


TEST_CASE(
    "Bundle codec preserves missing optional fields",
    "[bundle_codec]"
)
{
    OutputBundle original;

    original.first = make_record();

    original.first.qualities.reset();

    original.first.read_group.reset();

    original.first.string_tags.clear();

    check_bundle(
        original,
        decode_bundle(encode_bundle(original))
    );
}


TEST_CASE(
    "Bundle codec distinguishes absent and empty metadata",
    "[bundle_codec]"
)
{
    OutputBundle original;

    original.first = make_record();

    original.first.read_group = "";

    check_bundle(
        original,
        decode_bundle(encode_bundle(original))
    );
}


TEST_CASE(
    "Bundle codec encoding is deterministic",
    "[bundle_codec]"
)
{
    const auto original = make_pair();

    const auto encoded = encode_bundle(original);

    CHECK(encoded.substr(0, 4) == "UDB2");

    CHECK(encode_bundle(original) == encoded);

    CHECK(
        encode_bundle(decode_bundle(encoded))
        == encoded
    );
}


TEST_CASE(
    "Bundle codec rejects every truncated frame prefix",
    "[bundle_codec]"
)
{
    const auto encoded = encode_bundle(make_pair());

    for (
        std::size_t length = 0;
        length < encoded.size();
        ++length
    ) {

        CAPTURE(length);

        CHECK_THROWS(
            decode_bundle(
                std::string_view(encoded).substr(
                    0, length
                )
            )
        );
    }
}


TEST_CASE(
    "Bundle codec rejects payload corruption",
    "[bundle_codec]"
)
{
    const auto encoded = encode_bundle(make_pair());

    for (
        std::size_t offset = bundle_frame_header_bytes;
        offset < encoded.size();
        ++offset
    ) {

        auto damaged = encoded;

        damaged[offset] ^= 1;

        CAPTURE(offset);

        CHECK_THROWS(decode_bundle(damaged));
    }
}


TEST_CASE(
    "Bundle codec rejects invalid headers and trailing bytes",
    "[bundle_codec]"
)
{
    const auto encoded = encode_bundle(make_pair());

    auto damaged = encoded;

    damaged[0] = 'X';

    CHECK_THROWS(decode_bundle(damaged));

    damaged = encoded;

    damaged[3] = '9';

    CHECK_THROWS(decode_bundle(damaged));

    damaged = encoded;

    for (std::size_t i = 4; i < 8; ++i) {

        damaged[i] = static_cast<char>(255);
    }

    CHECK_THROWS(decode_bundle(damaged));

    damaged = encoded;

    damaged[8] ^= 1;

    CHECK_THROWS(decode_bundle(damaged));

    CHECK_THROWS(decode_bundle(encoded + "x"));

    CHECK_THROWS(decode_bundle(encoded + encoded));
}


TEST_CASE(
    "Bundle codec rejects invalid molecular bundles",
    "[bundle_codec]"
)
{
    auto original = make_pair();

    original.second->name = "different:1";

    CHECK_THROWS(encode_bundle(original));

    original = make_pair();

    original.second->mate = OutputMate::First;

    CHECK_THROWS(encode_bundle(original));

    original = make_pair();

    original.second.reset();

    CHECK_THROWS(encode_bundle(original));

    original = make_pair();

    original.first.qualities->pop_back();

    CHECK_THROWS(encode_bundle(original));
}


TEST_CASE(
    "Bundle codec replays concatenated molecular frames",
    "[bundle_codec]"
)
{
    OutputBundle first;

    first.first = make_record();

    const auto second = make_pair();

    const auto data =
        encode_bundle(first)
        + encode_bundle(second)
        + encode_bundle(first);

    std::istringstream input(data);

    OutputBundle observed;

    REQUIRE(read_spooled_bundle(input, observed));

    check_bundle(first, observed);

    REQUIRE(read_spooled_bundle(input, observed));

    check_bundle(second, observed);

    REQUIRE(read_spooled_bundle(input, observed));

    check_bundle(first, observed);

    CHECK_FALSE(
        read_spooled_bundle(input, observed)
    );
}


TEST_CASE(
    "Bundle spool reader distinguishes truncation from EOF",
    "[bundle_codec]"
)
{
    const auto encoded = encode_bundle(make_pair());

    OutputBundle observed;

    std::istringstream empty("");

    CHECK_FALSE(
        read_spooled_bundle(empty, observed)
    );

    for (
        std::size_t length = 1;
        length < encoded.size();
        ++length
    ) {

        std::istringstream truncated(
            encoded.substr(0, length)
        );

        CAPTURE(length);

        CHECK_THROWS(
            read_spooled_bundle(
                truncated, observed
            )
        );
    }
}


TEST_CASE(
    "Bundle codec randomized round trips",
    "[bundle_codec]"
)
{
    std::mt19937 random(261209);

    for (unsigned i = 0; i < 1000; ++i) {

        OutputBundle original;

        original.first = make_record();

        const bool paired = random() % 2;

        if (paired) {

            original.first.mate = OutputMate::First;

            original.second =
                make_record(OutputMate::Second);
        }

        auto populate = [&](OutputRecord& record) {

            record.name =
                "random:" + std::to_string(i);

            record.sequence.clear();

            const auto length =
                1 + random() % 512;

            for (unsigned j = 0; j < length; ++j) {

                record.sequence +=
                    "ACGTN"[random() % 5];
            }

            if (random() % 2) {

                record.qualities.emplace();

                for (
                    unsigned j = 0;
                    j < length;
                    ++j
                ) {

                    record.qualities->push_back(
                        random() % 94
                    );
                }

            } else {

                record.qualities.reset();
            }

            if (random() % 2) {

                record.read_group.reset();
            }

            if (random() % 2) {

                record.string_tags.clear();
            }
        };

        populate(original.first);

        if (original.second) {

            populate(*original.second);
        }

        CAPTURE(i);

        check_bundle(
            original,
            decode_bundle(
                encode_bundle(original)
            )
        );
    }
}

TEST_CASE("Bundle spool supports records without inherited tags", "[bundle_codec][p12]")
{
    OutputBundle original;
    original.first = make_record();
    original.first.inherited_tags.reset();
    check_bundle(original, decode_bundle(encode_bundle(original)));
}
