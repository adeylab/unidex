#pragma once
#include "unidex/p08_counter_bank.hpp"
#include <atomic>
#include <exception>
#include <map>
#include <thread>
#include <algorithm>
#include <vector>

namespace unidex {
using P08CellKey = std::vector<std::string>;
using P08OrderedCells = std::map<P08CellKey,std::uint64_t>;
struct P08CellCounts {
    static constexpr std::size_t n_shards=64;
    using Map=std::unordered_map<P08CellKey,std::uint64_t,P08KeyHash>;
    std::array<Map,n_shards> shards;
    void increment(const P08CellKey& key) {
        auto& n=shards[P08KeyHash{}(key)%n_shards][key];
        if (n==std::numeric_limits<std::uint64_t>::max()) throw std::overflow_error("Cell count overflow");
        ++n;
    }
};
inline P08OrderedCells p08_reduce_cells(const std::vector<const P08CellCounts*>& inputs,std::size_t workers) {
    if (!workers) throw std::invalid_argument("Zero cell reduction workers");
    std::array<P08OrderedCells,P08CellCounts::n_shards> sorted;
    std::atomic<std::size_t> next{0};
    std::atomic<bool> stop{false};
    std::mutex mutex;
    std::exception_ptr failure;
    auto reduce=[&] {
        try {
            while (!stop.load()) {
                auto i=next.fetch_add(1);
                if (i>=sorted.size()) break;
                P08CellCounts::Map merged;
                for (const auto* input:inputs) for (const auto& [key,n]:input->shards[i]) {
                    auto& total=merged[key];
                    if(n>std::numeric_limits<std::uint64_t>::max()-total) throw std::overflow_error("Cell count reduction overflow");
                    total+=n;
                }
                for (const auto& [key,n]:merged) sorted[i].emplace(key,n);
            }
        } catch (...) { std::lock_guard lock(mutex); if(!failure) failure=std::current_exception();stop=true; }
    };
    std::vector<std::thread> pool;
    try { for(std::size_t i=1;i<std::min(workers,sorted.size());++i) pool.emplace_back(reduce); }
    catch (...) { stop=true;for(auto& t:pool)t.join();throw; }
    reduce();
    for(auto& t:pool)t.join();
    if(failure)std::rethrow_exception(failure);
    P08OrderedCells out;
    for(auto& shard:sorted) { out.merge(shard);if(!shard.empty())throw std::logic_error("Overlapping cell shards"); }
    return out;
}
} // namespace unidex
