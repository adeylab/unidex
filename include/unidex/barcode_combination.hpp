#pragma once

#include "unidex/barcode_representation.hpp"

#include <stdexcept>
#include <string>
#include <vector>

namespace unidex {

using BarcodeCombinationKey =
    std::vector<std::string>;


inline BarcodeCombinationKey barcode_combination_key(
    const AssayResult& result,

    const BarcodeRepresentationResolver& resolver,

    const std::vector<std::string>& roles
)
{
    if (!result.assigned()) {

        throw std::invalid_argument(
            "Barcode combination requires assigned result"
        );
    }

    BarcodeCombinationKey key;

    key.reserve(roles.size());

    for (const auto& role : roles) {

        key.push_back(
            resolver.identity(
                result.barcodes.at(role)
            )
        );
    }

    return key;
}


inline std::string join_output_values(
    const std::vector<std::string>& values,

    const std::string& separator
)
{
    std::string result;

    bool first = true;

    for (const auto& value : values) {

        if (!first) {
            result += separator;
        }

        result += value;

        first = false;
    }

    return result;
}


inline std::string format_barcode_combination(
    const AssayResult& result,

    const BarcodeRepresentationResolver& resolver,

    const std::vector<std::string>& roles,

    const std::string& separator
)
{
    if (!result.assigned()) {

        throw std::invalid_argument(
            "Barcode formatting requires assigned result"
        );
    }

    std::vector<std::string> values;

    values.reserve(roles.size());

    for (const auto& role : roles) {

        values.push_back(
            resolver.represent(
                result.barcodes.at(role)
            )
        );
    }

    return join_output_values(
        values,
        separator
    );
}


} // namespace unidex
