#pragma once

#include "unidex/barcode_combination.hpp"

#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace unidex {

enum class CounterScope {
    Run,
    Mode,
    BarcodeCombination
};

inline CounterScope parse_counter_scope(
    const std::string& value
)
{
    if (value == "run")
        return CounterScope::Run;

    if (value == "mode")
        return CounterScope::Mode;

    if (value == "barcode_combination")
        return CounterScope::BarcodeCombination;

    throw std::invalid_argument(
        "Unsupported counter scope: " + value
    );
}

class OutputCounterManager {

public:

    using Key = std::vector<std::string>;

    static Key make_key(
        CounterScope scope,
        const std::string& mode,
        const BarcodeCombinationKey& identity
    )
    {
        switch (scope) {

            case CounterScope::Run:
                return {"run"};

            case CounterScope::Mode:
                return {"mode", mode};

            case CounterScope::BarcodeCombination:
            {
                Key key = {
                    "barcode_combination", mode
                };

                key.insert(
                    key.end(),
                    identity.begin(),
                    identity.end()
                );

                return key;
            }
        }

        throw std::logic_error(
            "Invalid counter scope"
        );
    }

    std::uint64_t peek_next(
        const Key& key
    ) const
    {
        const auto it = counters_.find(key);

        const auto current =
            it == counters_.end()
            ? std::uint64_t{0}
            : it->second;

        if (
            current ==
            std::numeric_limits<std::uint64_t>::max()
        ) {
            throw std::overflow_error(
                "Output counter overflow"
            );
        }

        return current + 1;
    }

    std::uint64_t next(const Key& key)
    {
        const auto value = peek_next(key);

        counters_[key] = value;

        return value;
    }

    // Reserve a contiguous range of one-based counters.
    //
    // Returns the first value in the reserved range.
    // Only the ordered coordinator may modify counters.

    std::uint64_t reserve(
        const Key& key,
        std::uint64_t count
    )
    {
        if (!count) {

            throw std::invalid_argument(
                "Cannot reserve zero output counters"
            );
        }

        const auto found =
            counters_.find(key);

        const auto current =
            found == counters_.end()
            ? std::uint64_t{0}
            : found->second;

        if (
            count >
            std::numeric_limits<
                std::uint64_t
            >::max() - current
        ) {
            throw std::overflow_error(
                "Output counter reservation overflow"
            );
        }

        counters_[key] = current + count;

        return current + 1;
    }


    std::size_t key_count() const noexcept
    {
        return counters_.size();
    }

    const std::map<Key, std::uint64_t>&
    counts() const noexcept
    {
        return counters_;
    }

private:

    std::map<Key, std::uint64_t> counters_;
};

} // namespace unidex
