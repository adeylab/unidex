#include "unidex/barcode_distance.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace unidex {

std::optional<std::size_t> hamming_distance(
    std::string_view a,
    std::string_view b,
    std::size_t maximum_distance
)
{
    if (a.size() != b.size()) {
        return std::nullopt;
    }

    std::size_t distance = 0;

    for (
        std::size_t i = 0;
        i < a.size();
        ++i
    ) {

        distance += (a[i] != b[i]);

        if (distance > maximum_distance) {

            return std::nullopt;
        }
    }

    return distance;
}


std::optional<std::size_t> edit_distance(
    std::string_view a,
    std::string_view b,
    std::size_t maximum_distance
)
{
    // Use the shorter sequence for DP columns.

    if (a.size() < b.size()) {
        std::swap(a, b);
    }

    const auto m = a.size();

    const auto n = b.size();

    if (m - n > maximum_distance) {

        return std::nullopt;
    }

    if (a == b) {
        return 0;
    }

    if (n == 0) {

        return m <= maximum_distance
            ? std::optional<std::size_t>(m)
            : std::nullopt;
    }

    // The maximum possible Levenshtein distance
    // is bounded by the longer sequence length.

    const auto k =
        std::min(maximum_distance, m);

    if (k == 0) {
        return std::nullopt;
    }

    const auto infinity = k + 1;

    std::vector<std::size_t>
        previous(n + 1, infinity);

    std::vector<std::size_t>
        current(n + 1, infinity);

    for (
        std::size_t j = 0;
        j <= std::min(n, k);
        ++j
    ) {

        previous[j] = j;
    }

    for (
        std::size_t i = 1;
        i <= m;
        ++i
    ) {

        const auto lo =
            i > k ? i - k : 0;

        const auto hi =
            i >= n || k >= n - i
            ? n
            : i + k;

        if (lo > hi) {
            return std::nullopt;
        }

        // Invalidate cells immediately outside the
        // current band to prevent stale DP values.

        if (lo == 0) {

            current[0] = i;

        } else {

            current[lo - 1] = infinity;
        }

        if (hi < n) {

            current[hi + 1] = infinity;
        }

        std::size_t row_min =
            lo == 0
            ? current[0]
            : infinity;

        for (
            std::size_t j =
                std::max<std::size_t>(1, lo);
            j <= hi;
            ++j
        ) {

            current[j] = std::min({

                previous[j] + 1,

                current[j - 1] + 1,

                previous[j - 1]
                    + (a[i - 1] != b[j - 1]),

                infinity
            });

            row_min =
                std::min(row_min, current[j]);
        }

        if (row_min > k) {

            return std::nullopt;
        }

        previous.swap(current);
    }

    if (previous[n] > maximum_distance) {

        return std::nullopt;
    }

    return previous[n];
}


std::optional<std::size_t> barcode_distance(
    std::string_view a,
    std::string_view b,
    BarcodeDistanceMetric metric,
    std::size_t maximum_distance
)
{
    switch (metric) {

        case BarcodeDistanceMetric::Exact:

            return a == b
                ? std::optional<std::size_t>(0)
                : std::nullopt;

        case BarcodeDistanceMetric::Hamming:

            return hamming_distance(
                a,
                b,
                maximum_distance
            );

        case BarcodeDistanceMetric::Edit:

            return edit_distance(
                a,
                b,
                maximum_distance
            );
    }

    throw std::invalid_argument(
        "Unknown barcode distance metric"
    );
}

}  // namespace unidex
