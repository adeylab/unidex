#include "unidex/adapter_search_candidates.hpp"
#include "unidex/profiling.hpp"
#include "unidex/read_trimmer.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

void validate_interval(
    ReadInterval interval,
    std::size_t sequence_length
)
{
    if (
        interval.begin > interval.end
        || interval.end > sequence_length
    ) {

        throw std::out_of_range(
            "Invalid read trimming interval"
        );
    }
}


void validate_residual(
    const ResidualTrimOptions& options
)
{
    for (const auto& sequence : options.sequences) {

        if (
            sequence.empty()
            || sequence.find_first_not_of("ACGT")
                != std::string::npos
        ) {

            throw std::invalid_argument(
                "Invalid residual adapter sequence"
            );
        }

        if (
            options.maximum_distance
            >= sequence.size()
        ) {

            throw std::invalid_argument(
                "Residual adapter correction distance "
                "must be smaller than sequence length"
            );
        }
    }

    if (
        options.metric == BarcodeDistanceMetric::Exact
        && options.maximum_distance != 0
    ) {

        throw std::invalid_argument(
            "Exact residual matching requires distance zero"
        );
    }
}


void apply_trim(
    ReadTrimResult& result,
    const std::string& operation,
    ReadInterval next,
    std::optional<std::size_t> distance = std::nullopt
)
{
    const auto before =
        result.retained;

    if (
        next.begin < before.begin
        || next.end > before.end
        || next.begin > next.end
    ) {

        throw std::logic_error(
            "Trimming operation expanded or inverted interval"
        );
    }

    if (next == before) {
        return;
    }

    result.events.push_back({

        operation,

        before,

        next,

        distance
    });

    result.retained = next;
}


struct DistalChoice {

    std::optional<AdapterMatch> match;

    bool ambiguous = false;
};


DistalChoice choose_distal_adapter(
    std::string_view sequence,
    const AdapterMatcher& matcher
)
{
    UNIDEX_PROFILE_SCOPE(DistalTrimming);

    DistalChoice result;

    // Search until the first overlapping region
    // of qualifying adapter matches has been evaluated.

    std::optional<std::size_t> region_end;


    // Lossless full-reference candidate filter.
    // Terminal partial candidates remain enabled.

    const auto candidate_starts =
        adapter_search_candidates(
            sequence,
            matcher
        );

    for (
        std::size_t position = 0;
        position < sequence.size();
        ++position
    ) {

        if (
            region_end
            && position >= *region_end
        ) {
            break;
        }

        if (!candidate_starts[position]) {
            continue;
        }

        const auto matches =
            matcher.match_at(sequence, position);

        for (const auto& match : matches) {

            if (!region_end) {

                region_end = match.end;

            } else {

                region_end = std::max(
                    *region_end,
                    match.end
                );
            }

            const bool better =
                !result.match
                || match.distance
                    < result.match->distance
                || (
                    match.distance
                        == result.match->distance
                    && match.reference_overlap
                        > result.match->reference_overlap
                );

            if (better) {

                result.match = match;

                result.ambiguous = false;

            } else if (
                match.distance
                    == result.match->distance
                && match.reference_overlap
                    == result.match->reference_overlap
                && match.begin
                    != result.match->begin
            ) {

                result.ambiguous = true;
            }
        }
    }

    return result;
}


struct ResidualChoice {

    std::size_t length = 0;

    std::size_t distance = 0;

    std::size_t reference_length = 0;

    bool ambiguous = false;
};


std::optional<ResidualChoice> choose_residual(
    std::string_view sequence,
    const ResidualTrimOptions& options,
    bool five_prime
)
{
    std::optional<ResidualChoice> best;

    const bool edit =
        options.metric == BarcodeDistanceMetric::Edit;

    const auto radius =
        options.maximum_distance;

    for (const auto& reference : options.sequences) {

        const auto minimum =
            edit
            ? reference.size() - radius
            : reference.size();

        const auto maximum =
            edit
            ? reference.size() + radius
            : reference.size();

        const auto available =
            std::min(
                sequence.size(),
                maximum
            );

        // One DP traversal computes every eligible end length instead of
        // allocating and running a separate scalar DP for each candidate.
        // Reverse both strings for 3-prime trimming; distance is invariant.
        std::optional<BitEditPattern> pattern;
        std::optional<BitEditState> state;
        if (edit && reference.size() <= 64 && minimum <= available) {
            pattern.emplace(reference, !five_prime);
            state.emplace(*pattern);
            for (std::size_t i = 0; i + 1 < minimum; ++i)
                state->advance(five_prime ? sequence[i] : sequence[sequence.size()-1-i]);
        }
        for (
            std::size_t length = minimum;
            length <= available;
            ++length
        ) {

            const auto observation =
                five_prime
                ? sequence.substr(0, length)
                : sequence.substr(
                    sequence.size() - length
                );

            std::optional<std::size_t> distance;
            if (state) {
                const auto d = state->advance(five_prime ? sequence[length-1] : sequence[sequence.size()-length]);
                if (d <= radius) distance = d;
            } else {
                distance = barcode_distance(observation, reference, options.metric, radius);
            }

            if (!distance) {
                continue;
            }

            const bool better =
                !best
                || *distance < best->distance
                || (
                    *distance == best->distance
                    && reference.size()
                        > best->reference_length
                );

            if (better) {

                best = ResidualChoice{

                    length,

                    *distance,

                    reference.size(),

                    false
                };

            } else if (
                *distance == best->distance
                && reference.size()
                    == best->reference_length
                && length != best->length
            ) {

                best->ambiguous = true;
            }
        }
    }

    return best;
}


bool trim_residual(
    const SequencingRecord& record,
    ReadTrimResult& result,
    const ResidualTrimOptions& options,
    bool five_prime
)
{
    UNIDEX_PROFILE_SCOPE(ResidualTrimming);

    if (options.sequences.empty()) {
        return true;
    }

    const std::string_view sequence =
        record.sequence;

    for (
        std::size_t round = 0;
        round < options.maximum_rounds;
        ++round
    ) {

        if (result.retained.length() == 0) {
            break;
        }

        const auto interval =
            result.retained;

        const auto choice =
            choose_residual(
                sequence.substr(
                    interval.begin,
                    interval.length()
                ),
                options,
                five_prime
            );

        if (!choice) {
            break;
        }

        if (choice->ambiguous) {

            result.status =
                TrimStatus::AmbiguousAdapterBoundary;

            return false;
        }

        auto next = interval;

        if (five_prime) {

            next.begin += choice->length;

        } else {

            next.end -= choice->length;
        }

        apply_trim(
            result,
            five_prime
                ? "residual_5prime"
                : "residual_3prime",
            next,
            choice->distance
        );
    }

    return true;
}


void trim_internal_adapters(
    const SequencingRecord& record,
    ReadTrimResult& result,
    const ReadTrimOptions& options
)
{
    UNIDEX_PROFILE_SCOPE(InternalTrimming);

    if (options.internal_adapters.empty()) {
        return;
    }

    const std::string_view sequence =
        record.sequence;

    const auto interval =
        result.retained;

    const auto observed =
        sequence.substr(
            interval.begin,
            interval.length()
        );


    // Optimized exact internal adapter search.
    //
    // Searching each full reference and taking the
    // earliest occurrence is equivalent to scanning
    // every position for an exact adapter match.

    const bool all_exact = std::all_of(

        options.internal_adapters.begin(),

        options.internal_adapters.end(),

        [](const auto& matcher) {

            const auto& settings = matcher->options();

            return
                settings.metric == BarcodeDistanceMetric::Exact
                && settings.maximum_distance == 0
                && !settings.allow_terminal_partial;
        }
    );

    if (all_exact) {

        std::size_t earliest =
            std::string_view::npos;

        for (
            const auto& matcher
            : options.internal_adapters
        ) {

            for (
                std::size_t i = 0;
                i < matcher->size();
                ++i
            ) {

                const auto& reference =
                    matcher->sequence(i);

                const auto position =
                    observed.find(reference);

                if (position < earliest) {

                    earliest = position;
                }

                if (earliest == 0) {
                    break;
                }
            }

            if (earliest == 0) {
                break;
            }
        }

        if (earliest != std::string_view::npos) {

            apply_trim(
                result,
                "internal_adapter",
                {
                    interval.begin,
                    interval.begin + earliest
                },
                std::size_t{0}
            );
        }

        return;
    }

    // Approximate matching retains the generic
    // position-by-position implementation.

    // Explicit truncate_at_first_match semantics.

    for (
        std::size_t position = 0;
        position < observed.size();
        ++position
    ) {

        std::optional<std::size_t> best_distance;

        for (
            const auto& matcher
            : options.internal_adapters
        ) {

            for (
                const auto& match
                : matcher->match_at(observed, position)
            ) {

                if (
                    !best_distance
                    || match.distance < *best_distance
                ) {

                    best_distance =
                        match.distance;
                }
            }
        }

        if (best_distance) {

            apply_trim(
                result,
                "internal_adapter",
                {
                    interval.begin,
                    interval.begin + position
                },
                best_distance
            );

            return;
        }
    }
}


bool quality_window_passes(
    const std::vector<std::uint8_t>& qualities,
    std::size_t begin,
    std::size_t end,
    std::uint8_t minimum_mean_quality
)
{
    std::uint64_t total = 0;

    for (auto i = begin; i < end; ++i) {

        total += qualities[i];
    }

    const auto required =
        static_cast<std::uint64_t>(
            minimum_mean_quality
        ) * (end - begin);

    return total >= required;
}


bool trim_quality(
    const SequencingRecord& record,
    ReadTrimResult& result,
    const QualityTrimOptions& options
)
{
    UNIDEX_PROFILE_SCOPE(QualityTrimming);

    if (!options.enabled) {
        return true;
    }

    if (!record.qualities) {

        result.status =
            TrimStatus::MissingQualities;

        return false;
    }

    const auto& qualities =
        *record.qualities;

    if (options.trim_5prime) {

        auto next = result.retained;

        while (next.begin < next.end) {

            const auto window =
                std::min(
                    options.window_size,
                    next.length()
                );

            if (
                quality_window_passes(
                    qualities,
                    next.begin,
                    next.begin + window,
                    options.minimum_mean_quality
                )
            ) {
                break;
            }

            ++next.begin;
        }

        apply_trim(
            result,
            "quality_5prime",
            next
        );
    }

    if (options.trim_3prime) {

        auto next = result.retained;

        while (next.begin < next.end) {

            const auto window =
                std::min(
                    options.window_size,
                    next.length()
                );

            if (
                quality_window_passes(
                    qualities,
                    next.end - window,
                    next.end,
                    options.minimum_mean_quality
                )
            ) {
                break;
            }

            --next.end;
        }

        apply_trim(
            result,
            "quality_3prime",
            next
        );
    }

    return true;
}

} // anonymous namespace


ReadTrimmer::ReadTrimmer(
    const ReadTrimOptions& options
)
    : options_(options)
{
    validate_residual(options_.residual_5prime);

    validate_residual(options_.residual_3prime);

    if (options_.minimum_length == 0) {

        throw std::invalid_argument(
            "Minimum retained length must be positive"
        );
    }

    if (
        options_.maximum_length
        && *options_.maximum_length
            < options_.minimum_length
    ) {

        throw std::invalid_argument(
            "Maximum length is below minimum length"
        );
    }

    if (
        options_.quality.window_size == 0
        || options_.quality.minimum_mean_quality > 93
    ) {

        throw std::invalid_argument(
            "Invalid quality trimming settings"
        );
    }

    for (
        const auto& matcher
        : options_.internal_adapters
    ) {

        if (!matcher) {

            throw std::invalid_argument(
                "Missing internal adapter matcher"
            );
        }

        if (
            matcher->options().allow_terminal_partial
        ) {

            throw std::invalid_argument(
                "Internal adapter cleanup requires "
                "full reference alignment"
            );
        }
    }
}


ReadTrimResult ReadTrimmer::trim(
    const SequencingRecord& record,
    ReadInterval interval
) const
{
    UNIDEX_PROFILE_SCOPE(TrimmingTotal);

    validate_interval(
        interval,
        record.sequence.size()
    );

    if (
        record.qualities
        && record.qualities->size()
            != record.sequence.size()
    ) {

        throw std::invalid_argument(
            "Input sequence and quality lengths differ"
        );
    }

    ReadTrimResult result;

    result.original = interval;

    result.retained = interval;

    const std::string_view sequence =
        record.sequence;

    // 1. Optional distal adapter removal.

    if (
        options_.distal_adapter
        && result.retained.length() > 0
    ) {

        const auto observed =
            sequence.substr(
                interval.begin,
                interval.length()
            );

        const auto choice =
            choose_distal_adapter(
                observed,
                *options_.distal_adapter
            );

        if (choice.ambiguous) {

            result.status =
                TrimStatus::AmbiguousAdapterBoundary;

            return result;
        }

        if (choice.match) {

            apply_trim(
                result,
                "distal_adapter",
                {
                    interval.begin,

                    interval.begin
                        + choice.match->begin
                },
                choice.match->distance
            );
        }
    }

    // 2. Residual terminal adapter cleanup.

    if (
        !trim_residual(
            record,
            result,
            options_.residual_5prime,
            true
        )
    ) {
        return result;
    }

    if (
        !trim_residual(
            record,
            result,
            options_.residual_3prime,
            false
        )
    ) {
        return result;
    }

    // 3. Internal adapter cleanup.

    trim_internal_adapters(
        record,
        result,
        options_
    );

    // 4. Fixed-base trimming.

    {
        auto next = result.retained;

        next.begin += std::min(
            options_.trim_5prime,
            next.length()
        );

        apply_trim(
            result,
            "fixed_5prime",
            next
        );
    }

    {
        auto next = result.retained;

        next.end -= std::min(
            options_.trim_3prime,
            next.length()
        );

        apply_trim(
            result,
            "fixed_3prime",
            next
        );
    }

    // 5. Optional quality trimming.

    if (
        !trim_quality(
            record,
            result,
            options_.quality
        )
    ) {
        return result;
    }

    // 6. Final length requirements.

    if (
        result.retained.length()
        < options_.minimum_length
    ) {

        result.status = TrimStatus::TooShort;

        return result;
    }

    if (
        options_.maximum_length
        && result.retained.length()
            > *options_.maximum_length
    ) {

        if (
            options_.maximum_length_action
            == MaximumLengthAction::Reject
        ) {

            result.status = TrimStatus::TooLong;

            return result;
        }

        apply_trim(
            result,
            "maximum_length",
            {
                result.retained.begin,

                result.retained.begin
                    + *options_.maximum_length
            }
        );
    }

    return result;
}


const ReadTrimOptions&
ReadTrimmer::options() const noexcept
{
    return options_;
}


void extract_trimmed_record_into(
    const SequencingRecord& record,
    const ReadTrimResult& result,
    SequencingRecord& output
)
{
    UNIDEX_PROFILE_SCOPE(RecordExtraction);

    if (!result.passed()) {

        throw std::invalid_argument(
            "Cannot extract a rejected trimmed read"
        );
    }

    validate_interval(
        result.retained,
        record.sequence.size()
    );

    output.ordinal = record.ordinal;

    output.name = record.name;

    output.header_comment = record.header_comment;

    output.read_group = record.read_group;
    output.inherited_tags = record.inherited_tags;

    output.alignment_flags = record.alignment_flags;

    output.sequence.assign(
        record.sequence,
            result.retained.begin,
            result.retained.length()
        );

    if (record.qualities) {

        if (
            record.qualities->size()
            != record.sequence.size()
        ) {

            throw std::invalid_argument(
                "Sequence and quality lengths differ"
            );
        }

        const auto first =
            record.qualities->begin()
            + result.retained.begin;

        const auto last =
            record.qualities->begin()
            + result.retained.end;

        if (!output.qualities) output.qualities.emplace();
        output.qualities->assign(first, last);
    } else {
        output.qualities.reset();
    }
}

SequencingRecord extract_trimmed_record(
    const SequencingRecord& record,
    const ReadTrimResult& result
)
{
    SequencingRecord output;
    extract_trimmed_record_into(record, result, output);
    return output;
}


const char* trim_status_name(
    TrimStatus status
) noexcept
{
    switch (status) {

        case TrimStatus::Retained:
            return "retained";

        case TrimStatus::TooShort:
            return "too_short";

        case TrimStatus::TooLong:
            return "too_long";

        case TrimStatus::MissingQualities:
            return "missing_qualities";

        case TrimStatus::AmbiguousAdapterBoundary:
            return "ambiguous_adapter_boundary";
    }

    return "unknown";
}

} // namespace unidex
