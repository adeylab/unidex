#pragma once

#include <cstddef>
#include <optional>
#include <string_view>

namespace unidex {

enum class BarcodeDistanceMetric {

    Exact,

    Hamming,

    Edit
};


std::optional<std::size_t> hamming_distance(
    std::string_view a,
    std::string_view b,
    std::size_t maximum_distance
);


std::optional<std::size_t> edit_distance(
    std::string_view a,
    std::string_view b,
    std::size_t maximum_distance
);


std::optional<std::size_t> barcode_distance(
    std::string_view a,
    std::string_view b,
    BarcodeDistanceMetric metric,
    std::size_t maximum_distance
);

}  // namespace unidex
