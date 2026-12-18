#pragma once

#include "unidex/adapter_matcher.hpp"
#include "unidex/sequencing_record.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace unidex {

struct ReadInterval {

    std::size_t begin = 0;

    std::size_t end = 0;

    std::size_t length() const noexcept
    {
        return end - begin;
    }

    bool operator==(const ReadInterval&) const = default;
};


enum class TrimStatus {

    Retained,

    TooShort,

    TooLong,

    MissingQualities,

    AmbiguousAdapterBoundary
};


enum class MaximumLengthAction {

    Reject,

    Truncate3Prime
};


struct ResidualTrimOptions {

    std::vector<std::string> sequences;

    BarcodeDistanceMetric metric =
        BarcodeDistanceMetric::Edit;

    std::size_t maximum_distance = 1;

    std::size_t maximum_rounds = 3;
};


struct QualityTrimOptions {

    bool enabled = false;

    bool trim_5prime = false;

    bool trim_3prime = true;

    std::size_t window_size = 4;

    std::uint8_t minimum_mean_quality = 20;
};


struct ReadTrimOptions {

    // Optional distal adapter.
    // Absence of a match does not fail the read.

    std::shared_ptr<const AdapterMatcher>
        distal_adapter;

    ResidualTrimOptions residual_5prime;

    ResidualTrimOptions residual_3prime;

    // Matchers supplied here must require full
    // reference adapter alignment.

    std::vector<
        std::shared_ptr<const AdapterMatcher>
    > internal_adapters;

    std::size_t trim_5prime = 0;

    std::size_t trim_3prime = 0;

    QualityTrimOptions quality;

    std::size_t minimum_length = 1;

    std::optional<std::size_t> maximum_length;

    MaximumLengthAction maximum_length_action =
        MaximumLengthAction::Reject;
};


struct TrimEvent {

    std::string operation;

    ReadInterval before;

    ReadInterval after;

    std::optional<std::size_t> matching_distance;


    std::size_t bases_removed() const noexcept
    {
        return before.length() - after.length();
    }
};


struct ReadTrimResult {

    TrimStatus status =
        TrimStatus::Retained;

    ReadInterval original;

    ReadInterval retained;

    std::vector<TrimEvent> events;


    bool passed() const noexcept
    {
        return status == TrimStatus::Retained;
    }

    std::size_t bases_removed() const noexcept
    {
        return original.length() - retained.length();
    }
};


class ReadTrimmer {

public:

    explicit ReadTrimmer(
        const ReadTrimOptions& options = {}
    );

    ReadTrimResult trim(
        const SequencingRecord& record,
        ReadInterval interval
    ) const;

    const ReadTrimOptions&
        options() const noexcept;

private:

    ReadTrimOptions options_;
};


// Preserve record identity, read group, alignment flags
// and all other physical-record metadata.
//
// Extract the retained sequence and matching qualities.

void extract_trimmed_record_into(
    const SequencingRecord& record,
    const ReadTrimResult& result,
    SequencingRecord& output
);

SequencingRecord extract_trimmed_record(
    const SequencingRecord& record,
    const ReadTrimResult& result
);


const char* trim_status_name(
    TrimStatus status
) noexcept;

} // namespace unidex
