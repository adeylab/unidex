#include "unidex/adapter_matcher.hpp"
#include "unidex/bit_edit_distance.hpp"
#include "unidex/profiling.hpp"

#include <algorithm>
#include <tuple>
#include <vector>

namespace unidex {


std::vector<AdapterMatch> AdapterMatcher::match_at(
    std::string_view read,
    std::size_t begin
) const
{
    UNIDEX_PROFILE_SCOPE(AdapterMatching);

    const auto& settings = options();

    if (
        settings.metric != BarcodeDistanceMetric::Edit
        || begin >= read.size()
    ) {

        return match_at_scalar(read, begin);
    }

    const auto remaining =
        read.size() - begin;

    const auto radius =
        settings.maximum_distance;

    // Preserve scalar behavior for longer adapters
    // and any position where terminal partial
    // alignment could be possible.

    for (std::size_t i = 0; i < size(); ++i) {

        const auto length =
            sequence(i).size();

        if (
            length > 64
            || radius >= length
        ) {

            return match_at_scalar(read, begin);
        }

        if (
            settings.allow_terminal_partial
            && remaining <= length + radius
        ) {

            return match_at_scalar(read, begin);
        }
    }

    std::vector<AdapterMatch> matches;

    for (
        std::size_t adapter_index = 0;
        adapter_index < size();
        ++adapter_index
    ) {

        const auto& reference =
            sequence(adapter_index);

        const auto length =
            reference.size();

        if (
            length < settings.minimum_overlap
        ) {

            continue;
        }

        const auto minimum =
            length - radius;

        const auto maximum =
            std::min(
                remaining,
                length + radius
            );

        if (maximum < minimum) {

            continue;
        }

        const auto& pattern = bit_patterns_.at(adapter_index).value();

        BitEditState state(pattern);

        // One alignment pass evaluates every
        // permissible full-reference endpoint.

        for (
            std::size_t observed = 1;
            observed <= maximum;
            ++observed
        ) {

            const auto distance =
                state.advance(
                    read[begin + observed - 1]
                );

            if (
                observed < minimum
                || distance > radius
            ) {

                continue;
            }

            matches.push_back(

                AdapterMatch{

                    adapter_index,

                    begin,

                    begin + observed,

                    distance,

                    length,

                    false
                }
            );
        }
    }

    // Preserve the ordering contract of the
    // existing scalar implementation.

    std::sort(
        matches.begin(),
        matches.end(),

        [](const AdapterMatch& a,
           const AdapterMatch& b) {

            return std::tie(

                a.begin,
                a.end,
                a.adapter_index,
                a.distance,
                a.partial,
                a.reference_overlap

            ) < std::tie(

                b.begin,
                b.end,
                b.adapter_index,
                b.distance,
                b.partial,
                b.reference_overlap
            );
        }
    );

    return matches;
}


} // namespace unidex
