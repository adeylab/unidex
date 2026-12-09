#!/usr/bin/env python3

from pathlib import Path

path = Path("src/read_trimmer.cpp")
text = path.read_text()

marker = "// Optimized exact internal adapter search."

if marker in text:
    print("Exact internal search already optimized")
    raise SystemExit(0)

anchor = "    // Explicit truncate_at_first_match semantics.\n"

assert text.count(anchor) == 1

addition = """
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

"""

text = text.replace(
    anchor,
    addition + anchor
)

path.write_text(text)

print("EXACT_INTERNAL_ADAPTER_SEARCH=PASS")
