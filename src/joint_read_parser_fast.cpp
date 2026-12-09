#include "unidex/joint_read_parser.hpp"
#include "unidex/profiling.hpp"

#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace unidex {

namespace {


// Return a unique exact interpretation of one
// structural component.
//
// No match or multiple exact interpretations
// both cause conservative full-parser fallback.

std::optional<ParsedComponent> exact_component(
    const ReadComponent& component,
    std::string_view read,
    std::size_t position
)
{
    const auto remaining =
        read.size() - position;

    ParsedComponent parsed{};

    parsed.id = component.id;

    parsed.type = component.type;

    parsed.begin = position;

    parsed.distance = 0;

    switch (component.type) {

        case ReadComponentType::Adapter:
        {
            const auto& matcher =
                *component.adapter_matcher;

            std::optional<AdapterMatch> exact;

            for (
                std::size_t index = 0;
                index < matcher.size();
                ++index
            ) {

                const auto& reference =
                    matcher.sequence(index);

                const auto length =
                    reference.size();

                if (
                    length > remaining
                    || length <
                        matcher.options().minimum_overlap
                ) {

                    continue;
                }

                if (
                    read.substr(position, length)
                    != reference
                ) {

                    continue;
                }

                // Even equivalent exact adapter
                // variants cause fallback initially.

                if (exact) {

                    return std::nullopt;
                }

                exact = AdapterMatch{

                    index,

                    position,

                    position + length,

                    0,

                    length,

                    false
                };
            }

            if (!exact) {

                return std::nullopt;
            }

            parsed.adapter = exact;

            parsed.end = exact->end;

            return parsed;
        }


        case ReadComponentType::Barcode:
        {
            const auto& matcher =
                *component.barcode_matcher;

            std::optional<BarcodeMatch> exact;

            std::size_t selected_length = 0;

            for (
                const auto length
                : component.observed_lengths
            ) {

                if (length > remaining) {

                    continue;
                }

                const auto observed =
                    read.substr(position, length);

                const auto match =
                    matcher.match(observed);

                if (
                    !match.distance
                    || *match.distance != 0
                ) {

                    continue;
                }

                // Zero-distance ambiguity must
                // be handled by the full parser.

                if (
                    !match.assigned()
                    || !match.barcode_index
                ) {

                    return std::nullopt;
                }

                if (exact) {

                    return std::nullopt;
                }

                exact = match;

                selected_length = length;
            }

            if (!exact) {

                return std::nullopt;
            }

            parsed.barcode = exact;

            parsed.end =
                position + selected_length;

            return parsed;
        }


        case ReadComponentType::Umi:

        case ReadComponentType::Discard:
        {
            if (
                component.fixed_length
                > remaining
            ) {

                return std::nullopt;
            }

            parsed.end =
                position + component.fixed_length;

            return parsed;
        }


        case ReadComponentType::Insert:
        {
            if (
                remaining
                < component.minimum_length
            ) {

                return std::nullopt;
            }

            parsed.end = read.size();

            return parsed;
        }
    }

    return std::nullopt;
}

} // anonymous namespace


ReadParseResult JointReadParser::parse(
    std::string_view read,
    std::size_t start
) const
{
    UNIDEX_PROFILE_SCOPE(JointParser);

    if (start > read.size()) {

        throw std::out_of_range(
            "Read parser start exceeds read length"
        );
    }

    // Preserve the behavior of explicitly
    // restrictive complexity-limit settings.
    //
    // The initial fast path is enabled only
    // for ordinary default-or-higher budgets.

    if (
        options_.maximum_candidate_extensions
        < 100000
    ) {

        return parse_full(read, start);
    }

    // The exact component parser currently enumerates
    // full-length adapter matches only. Architectures
    // permitting terminal partial structural adapters
    // must use the complete parser.
    for (const auto& component : components_) {

        if (
            component.type == ReadComponentType::Adapter
            && component.adapter_matcher
            && component.adapter_matcher
                ->options().allow_terminal_partial
        ) {

            return parse_full(read, start);
        }
    }

    std::vector<ParsedComponent> exact_path;

    exact_path.reserve(components_.size());

    std::size_t position = start;

    for (const auto& component : components_) {

        auto parsed =
            exact_component(
                component,
                read,
                position
            );

        if (!parsed) {

            return parse_full(read, start);
        }

        position = parsed->end;

        exact_path.push_back(
            std::move(*parsed)
        );
    }

    if (
        options_.require_complete_consumption
        && position != read.size()
    ) {

        return parse_full(read, start);
    }

    // Every component had exactly one
    // zero-distance interpretation.
    //
    // No positive-distance path can improve
    // or tie this complete zero-distance path.

    ReadParseResult result;

    result.status =
        ReadParseStatus::Assigned;

    result.total_distance = 0;

    result.components =
        std::move(exact_path);

    result.optimal_endpoint_count = 1;

    result.used_exact_fast_path = true;

    result.maximum_active_states = 1;

    // No full DP candidate extensions were
    // generated on this path.

    result.candidate_extensions = 0;

    return result;
}


} // namespace unidex
