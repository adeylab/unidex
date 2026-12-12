#include <catch2/catch_test_macros.hpp>

#include "unidex/read_trimmer.hpp"

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

namespace {

using namespace unidex;


SequencingRecord make_record(
    const std::string& sequence
)
{
    SequencingRecord record;

    record.name = "test_read";

    record.ordinal = 17;

    record.read_group = "Z0018";

    record.alignment_flags = 4;

    record.header_comment = "test metadata";

    record.sequence = sequence;

    record.qualities.emplace();

    for (std::size_t i = 0; i < sequence.size(); ++i) {

        record.qualities->push_back(
            static_cast<std::uint8_t>(
                i % 41
            )
        );
    }

    return record;
}


std::shared_ptr<const AdapterMatcher>
make_adapter(
    const std::string& sequence,
    std::size_t radius = 0,
    std::size_t minimum_overlap = 8,
    bool partial = false
)
{
    AdapterMatcherOptions options;

    options.metric =
        BarcodeDistanceMetric::Edit;

    options.maximum_distance = radius;

    options.minimum_overlap = minimum_overlap;

    options.allow_terminal_partial = partial;

    return std::make_shared<AdapterMatcher>(
        std::vector<std::string>{sequence},
        options
    );
}


const std::string reverse_adapter =
    "AGATCGGAAGAGCGTCGTGT";

const std::string mosaic =
    "AGATGTGTATAAGAGATAG";

const std::string genomic =
    "CTGACTGACCTGCTACGATGTCCTAGTCCATCGTACGTCC";

} // anonymous namespace


TEST_CASE(
    "Trimmer preserves an insert without enabled trimming",
    "[trimming]"
)
{
    auto record =
        make_record("AAAA" + genomic + "CCCC");

    ReadTrimmer trimmer;

    const ReadInterval interval{

        4,

        4 + genomic.size()
    };

    const auto result =
        trimmer.trim(record, interval);

    REQUIRE(result.passed());

    REQUIRE(result.retained == interval);

    REQUIRE(result.events.empty());

    const auto output =
        extract_trimmed_record(record, result);

    REQUIRE(output.sequence == genomic);

    REQUIRE(output.name == record.name);

    REQUIRE(output.read_group == record.read_group);

    REQUIRE(output.ordinal == record.ordinal);

    REQUIRE(output.header_comment == record.header_comment);

    REQUIRE(output.alignment_flags == record.alignment_flags);

    REQUIRE(
        output.qualities->size()
        == genomic.size()
    );

    REQUIRE(
        output.qualities->front()
        == record.qualities->at(4)
    );

    REQUIRE(
        output.qualities->back()
        == record.qualities->at(interval.end - 1)
    );
}


TEST_CASE(
    "Optional distal adapter is removed when present",
    "[trimming][adapter]"
)
{
    ReadTrimOptions options;

    options.distal_adapter =
        make_adapter(reverse_adapter, 2);

    ReadTrimmer trimmer(options);

    auto record =
        make_record(
            "CCCC"
            + genomic
            + reverse_adapter
            + "GGGG"
        );

    const auto result =
        trimmer.trim(
            record,
            {4, record.sequence.size()}
        );

    REQUIRE(result.passed());

    REQUIRE(result.events.size() == 1);

    REQUIRE(
        result.events.front().operation
        == "distal_adapter"
    );

    REQUIRE(
        result.events.front().matching_distance
        == 0
    );

    REQUIRE(
        extract_trimmed_record(record, result)
            .sequence == genomic
    );
}


TEST_CASE(
    "Absence of optional distal adapter does not fail read",
    "[trimming][adapter]"
)
{
    ReadTrimOptions options;

    options.distal_adapter =
        make_adapter(reverse_adapter, 1);

    ReadTrimmer trimmer(options);

    auto record = make_record(genomic);

    const auto result =
        trimmer.trim(
            record,
            {0, record.sequence.size()}
        );

    REQUIRE(result.passed());

    REQUIRE(result.events.empty());

    REQUIRE(
        result.retained.length()
        == genomic.size()
    );
}


TEST_CASE(
    "Terminal partial distal adapters can be removed",
    "[trimming][adapter]"
)
{
    ReadTrimOptions options;

    options.distal_adapter =
        make_adapter(
            reverse_adapter,
            1,
            10,
            true
        );

    ReadTrimmer trimmer(options);

    auto record = make_record(
        genomic + reverse_adapter.substr(0, 12)
    );

    const auto result =
        trimmer.trim(
            record,
            {0, record.sequence.size()}
        );

    REQUIRE(result.passed());

    REQUIRE(
        extract_trimmed_record(record, result)
            .sequence == genomic
    );
}


TEST_CASE(
    "Distal trimming prefers exact boundary to earlier approximate alignment",
    "[trimming][adapter]"
)
{
    ReadTrimOptions options;

    options.distal_adapter =
        make_adapter("GATTACAA", 1);

    ReadTrimmer trimmer(options);

    auto record =
        make_record("CCCCGCGATTACAA");

    const auto result =
        trimmer.trim(
            record,
            {0, record.sequence.size()}
        );

    REQUIRE(result.passed());

    REQUIRE(
        extract_trimmed_record(record, result)
            .sequence == "CCCCGC"
    );

    REQUIRE(
        result.events.front().matching_distance
        == 0
    );
}


TEST_CASE(
    "Equally supported distal start positions are rejected",
    "[trimming][adapter]"
)
{
    ReadTrimOptions options;

    options.distal_adapter =
        make_adapter(
            "ACGT",
            1,
            4,
            false
        );

    ReadTrimmer trimmer(options);

    // ACGT reference can align to:
    //
    // AAGT: one substitution
    //  AGT: one deletion
    //
    // Different observed starts with equal distance.

    auto record =
        make_record("CCCCAAGT");

    const auto result =
        trimmer.trim(
            record,
            {0, record.sequence.size()}
        );

    REQUIRE(
        result.status
        == TrimStatus::AmbiguousAdapterBoundary
    );

    REQUIRE_THROWS(
        extract_trimmed_record(record, result)
    );
}


TEST_CASE(
    "Residual adapter sequences are removed at both ends",
    "[trimming]"
)
{
    ReadTrimOptions options;

    options.residual_5prime.sequences = {
        "GCTCTTCCGATCT"
    };

    options.residual_5prime.maximum_distance = 0;

    options.residual_3prime.sequences = {
        "CTATCTCTTATA"
    };

    options.residual_3prime.maximum_distance = 0;

    ReadTrimmer trimmer(options);

    auto record = make_record(
        "GCTCTTCCGATCT"
        + genomic
        + "CTATCTCTTATA"
    );

    const auto result =
        trimmer.trim(
            record,
            {0, record.sequence.size()}
        );

    REQUIRE(result.passed());

    REQUIRE(result.events.size() == 2);

    REQUIRE(
        result.events[0].operation
        == "residual_5prime"
    );

    REQUIRE(
        result.events[1].operation
        == "residual_3prime"
    );

    REQUIRE(
        extract_trimmed_record(record, result)
            .sequence == genomic
    );
}


TEST_CASE(
    "Residual cleanup respects its maximum rounds",
    "[trimming]"
)
{
    const std::string residual =
        "GATTACAA";

    ReadTrimOptions options;

    options.residual_5prime.sequences = {
        residual
    };

    options.residual_5prime.maximum_distance = 0;

    options.residual_5prime.maximum_rounds = 2;

    ReadTrimmer trimmer(options);

    auto record = make_record(
        residual
        + residual
        + residual
        + genomic
    );

    const auto result =
        trimmer.trim(
            record,
            {0, record.sequence.size()}
        );

    REQUIRE(result.passed());

    REQUIRE(result.events.size() == 2);

    REQUIRE(
        extract_trimmed_record(record, result)
            .sequence == residual + genomic
    );
}


TEST_CASE(
    "Residual cleanup supports a corrected terminal sequence",
    "[trimming]"
)
{
    ReadTrimOptions options;

    options.residual_5prime.sequences = {
        "GATTACAA"
    };

    options.residual_5prime.maximum_distance = 1;

    ReadTrimmer trimmer(options);

    // A missing terminal reference base.
    // The following genomic C differs from the
    // missing A, so constrain this regression
    // to a substitution-only residual matcher.

    auto settings = options;

    settings.residual_5prime.metric =
        BarcodeDistanceMetric::Hamming;

    ReadTrimmer fixed_length_trimmer(settings);

    auto record =
        make_record("GATTACAC" + genomic);

    const auto result =
        fixed_length_trimmer.trim(
            record,
            {0, record.sequence.size()}
        );

    REQUIRE(result.passed());

    REQUIRE(
        result.events.front().matching_distance
        == 1
    );

    REQUIRE(
        extract_trimmed_record(record, result)
            .sequence == genomic
    );
}


TEST_CASE(
    "Internal adapter cleanup truncates at first qualifying adapter",
    "[trimming]"
)
{
    ReadTrimOptions options;

    options.internal_adapters = {

        make_adapter(mosaic),

        make_adapter(reverse_adapter)
    };

    ReadTrimmer trimmer(options);

    auto record = make_record(
        genomic
        + mosaic
        + "GGGG"
        + reverse_adapter
    );

    const auto result =
        trimmer.trim(
            record,
            {0, record.sequence.size()}
        );

    REQUIRE(result.passed());

    REQUIRE(
        result.events.front().operation
        == "internal_adapter"
    );

    REQUIRE(
        extract_trimmed_record(record, result)
            .sequence == genomic
    );
}


TEST_CASE(
    "Fixed trimming preserves sequence and quality correspondence",
    "[trimming]"
)
{
    ReadTrimOptions options;

    options.trim_5prime = 2;

    options.trim_3prime = 3;

    ReadTrimmer trimmer(options);

    auto record =
        make_record("GGGGACGTACGTACCCCC");

    const auto result =
        trimmer.trim(record, {4, 14});

    REQUIRE(result.passed());

    REQUIRE(result.retained.begin == 6);

    REQUIRE(result.retained.end == 11);

    const auto output =
        extract_trimmed_record(record, result);

    REQUIRE(
        output.sequence
        == record.sequence.substr(6, 5)
    );

    const std::vector<std::uint8_t> expected =
        {6, 7, 8, 9, 10};

    REQUIRE(output.qualities == expected);
}


TEST_CASE(
    "Fixed trimming cannot underflow the interval",
    "[trimming]"
)
{
    ReadTrimOptions options;

    options.trim_5prime = 100;

    options.trim_3prime = 100;

    ReadTrimmer trimmer(options);

    auto record = make_record("ACGT");

    const auto result =
        trimmer.trim(record, {0, 4});

    REQUIRE(result.status == TrimStatus::TooShort);

    REQUIRE(result.retained.length() == 0);

    REQUIRE(result.bases_removed() == 4);
}


TEST_CASE(
    "Terminal quality trimming respects configured ends",
    "[trimming]"
)
{
    ReadTrimOptions options;

    options.quality.enabled = true;

    options.quality.trim_5prime = true;

    options.quality.trim_3prime = true;

    options.quality.window_size = 2;

    options.quality.minimum_mean_quality = 20;

    ReadTrimmer trimmer(options);

    auto record = make_record("AACCGGTTAA");

    record.qualities = std::vector<std::uint8_t>{

        0, 0,

        30, 30, 30, 30, 30, 30,

        0, 0
    };

    const auto result =
        trimmer.trim(record, {0, 10});

    REQUIRE(result.passed());

    REQUIRE(result.retained.begin == 2);

    REQUIRE(result.retained.end == 8);

    const auto output =
        extract_trimmed_record(record, result);

    REQUIRE(output.sequence == "CCGGTT");

    REQUIRE(output.qualities->size() == 6);

    REQUIRE(
        std::all_of(
            output.qualities->begin(),
            output.qualities->end(),
            [](auto q) { return q == 30; }
        )
    );
}


TEST_CASE(
    "Missing qualities follow the quality trimming policy",
    "[trimming]"
)
{
    auto record = make_record(genomic);

    record.qualities.reset();

    ReadTrimOptions options;

    SECTION("Quality trimming disabled") {

        ReadTrimmer trimmer(options);

        const auto result =
            trimmer.trim(
                record,
                {0, genomic.size()}
            );

        REQUIRE(result.passed());

        const auto output =
            extract_trimmed_record(record, result);

        REQUIRE_FALSE(output.qualities.has_value());
    }

    SECTION("Quality trimming enabled") {

        options.quality.enabled = true;

        ReadTrimmer trimmer(options);

        const auto result =
            trimmer.trim(
                record,
                {0, genomic.size()}
            );

        REQUIRE(
            result.status
            == TrimStatus::MissingQualities
        );
    }
}


TEST_CASE(
    "Final minimum and maximum length policies are enforced",
    "[trimming]"
)
{
    ReadTrimOptions options;

    options.minimum_length = 25;

    options.maximum_length = 30;

    SECTION("Minimum length") {

        options.trim_3prime =
            genomic.size() - 24;

        ReadTrimmer trimmer(options);

        auto record = make_record(genomic);

        const auto result =
            trimmer.trim(
                record,
                {0, genomic.size()}
            );

        REQUIRE(
            result.status == TrimStatus::TooShort
        );
    }

    SECTION("Reject excessive length") {

        ReadTrimmer trimmer(options);

        auto record = make_record(genomic);

        const auto result =
            trimmer.trim(
                record,
                {0, genomic.size()}
            );

        REQUIRE(
            result.status == TrimStatus::TooLong
        );
    }

    SECTION("Truncate excessive length") {

        options.maximum_length_action =
            MaximumLengthAction::Truncate3Prime;

        ReadTrimmer trimmer(options);

        auto record = make_record(genomic);

        const auto result =
            trimmer.trim(
                record,
                {0, genomic.size()}
            );

        REQUIRE(result.passed());

        REQUIRE(result.retained.length() == 30);
    }
}


TEST_CASE(
    "Combined Ultima-like trimming preserves the final insert",
    "[trimming][ultima]"
)
{
    ReadTrimOptions options;

    options.distal_adapter =
        make_adapter(reverse_adapter, 1);

    options.residual_5prime.sequences = {
        "GCTCTTCCGATCT"
    };

    options.residual_5prime.maximum_distance = 0;

    options.residual_3prime.sequences = {
        "CTATCTCTTATA"
    };

    options.residual_3prime.maximum_distance = 0;

    options.internal_adapters = {
        make_adapter(mosaic)
    };

    options.trim_3prime = 10;

    options.minimum_length = 25;

    ReadTrimmer trimmer(options);

    const std::string prefix =
        "AAAACCCCGGGG";

    auto record = make_record(

        prefix

        + "GCTCTTCCGATCT"

        + genomic

        + "CTATCTCTTATA"

        + reverse_adapter
    );

    const auto result =
        trimmer.trim(
            record,
            {
                prefix.size(),
                record.sequence.size()
            }
        );

    REQUIRE(result.passed());

    const auto output =
        extract_trimmed_record(record, result);

    REQUIRE(
        output.sequence
        == genomic.substr(
            0,
            genomic.size() - 10
        )
    );

    REQUIRE(result.events.size() == 4);

    REQUIRE(
        result.events[0].operation
        == "distal_adapter"
    );

    REQUIRE(
        result.events[1].operation
        == "residual_5prime"
    );

    REQUIRE(
        result.events[2].operation
        == "residual_3prime"
    );

    REQUIRE(
        result.events[3].operation
        == "fixed_3prime"
    );

    REQUIRE(
        output.qualities->front()
        == record.qualities->at(
            prefix.size() + 13
        )
    );
}


TEST_CASE(
    "Invalid intervals and trimming settings are rejected",
    "[trimming]"
)
{
    auto record = make_record("ACGT");

    ReadTrimmer trimmer;

    REQUIRE_THROWS(
        trimmer.trim(record, {3, 2})
    );

    REQUIRE_THROWS(
        trimmer.trim(record, {0, 5})
    );

    record.qualities->pop_back();

    REQUIRE_THROWS(
        trimmer.trim(record, {0, 4})
    );

    ReadTrimOptions options;

    options.minimum_length = 25;

    options.maximum_length = 10;

    REQUIRE_THROWS(
        ReadTrimmer{options}
    );
}
