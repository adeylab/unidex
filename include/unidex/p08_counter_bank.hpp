#pragma once
#include <array>
#include <cstdint>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace unidex {
struct P08KeyHash {
    std::size_t operator()(const std::vector<std::string>& key) const noexcept {
        std::size_t h = key.size();
        for (const auto& part : key)
            h ^= std::hash<std::string>{}(part) + 0x9e3779b97f4a7c15ULL
                + (h << 6) + (h >> 2);
        return h;
    }
};
// Hash is only a shard selector; equality is always the full structured key.
// All increments are checked and the ranges for each key are contiguous.
class P08CounterBank {
    struct Shard {
        std::mutex mutex;
        std::unordered_map<std::vector<std::string>, std::uint64_t, P08KeyHash> counts;
    };
    std::array<Shard, 256> shards_;
public:
    std::uint64_t reserve(const std::vector<std::string>& key, std::uint64_t n) {
        if (!n) throw std::invalid_argument("Zero counter reservation");
        auto& shard = shards_[P08KeyHash{}(key) % shards_.size()];
        std::lock_guard lock(shard.mutex);
        auto& current = shard.counts[key];
        if (n > std::numeric_limits<std::uint64_t>::max() - current)
            throw std::overflow_error("Output counter reservation overflow");
        const auto first = current+1;
        current += n;
        return first;
    }
};
} // namespace unidex
