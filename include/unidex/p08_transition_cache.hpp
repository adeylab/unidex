#pragma once

#include "unidex/joint_read_parser.hpp"
#include <algorithm>
#include <array>
#include <cstring>
#include <functional>
#include <memory>
#include <vector>

namespace unidex::p08memo {

// Caches are performance hints only. Exact byte comparison and complete
// geometry keys are mandatory; collisions never determine an assignment.
// All cache entries own their immutable compiled matcher/parser.
struct Stats {
    std::uint64_t prefix_hits=0, prefix_misses=0, adapter_hits=0, adapter_misses=0;
    Stats& operator+=(const Stats& b) noexcept {
        prefix_hits+=b.prefix_hits; prefix_misses+=b.prefix_misses;
        adapter_hits+=b.adapter_hits; adapter_misses+=b.adapter_misses;
        return *this;
    }
};
inline thread_local Stats statistics;
inline thread_local bool active=false;
inline thread_local bool adapter_enabled=true;
class Scope {
    bool previous_;
public:
    Scope() noexcept : previous_(active) { active=true; }
    ~Scope() { active=previous_; }
    Scope(const Scope&)=delete;
    Scope& operator=(const Scope&)=delete;
};

// Fixed-size direct mapped table. Full key identity is always checked.
// Cache storage is private to the processing worker; no shared hot-path locks.
template<class Result, std::size_t Width, std::size_t Slots>
class Table {
    static_assert(Slots && (Slots&(Slots-1))==0);
    struct Entry {
        std::array<char, Width> bytes{};
        std::size_t geometry=0, length=0;
        bool valid=false;
        Result result;
    };
    std::vector<Entry> entries_;
public:
    template<class Evaluate, class Admit>
    const Result* get(std::string_view key, std::size_t geometry,
        Evaluate&& evaluate, Admit&& admit, std::uint64_t& hits,
        std::uint64_t& misses, Result& scratch)
    {
        if (key.size()>Width) return nullptr;
        if (entries_.empty()) entries_.resize(Slots);
        const auto hash=std::hash<std::string_view>{}(key)
            ^ (geometry*std::size_t{0x9e3779b97f4a7c15ULL});
        auto& e=entries_[hash&(Slots-1)];
        if (e.valid && e.geometry==geometry && e.length==key.size()
            && (key.empty() || std::memcmp(e.bytes.data(),key.data(),key.size())==0)) {
            ++hits;
            return &e.result;
        }
        ++misses;
        auto result=evaluate();
        if (!admit(result)) { scratch=std::move(result); return &scratch; }
        e.valid=false;
        e.result=std::move(result);
        e.geometry=geometry; e.length=key.size();
        if (!key.empty()) std::memcpy(e.bytes.data(),key.data(),key.size());
        e.valid=true;
        return &e.result;
    }
};

// For a barcode/fixed-component prefix with a final remaining-read insert,
// only the finite prefix and the full read length can affect parse results.
// Refuse any geometry that could inspect additional insert sequence content.
inline std::optional<std::size_t> prefix_bound(const JointReadParser& parser) {
    const auto& components=parser.components();
    if (components.empty() || components.size()>8) return std::nullopt;
    std::size_t bound=0;
    for (std::size_t i=0;i<components.size();++i) {
        const auto& c=components[i];
        std::size_t n=0;
        switch(c.type) {
            case ReadComponentType::Adapter: return std::nullopt;
            case ReadComponentType::Barcode:
                if (c.observed_lengths.empty()) return std::nullopt;
                n=*std::max_element(c.observed_lengths.begin(),c.observed_lengths.end());
                break;
            case ReadComponentType::Umi:
            case ReadComponentType::Discard: n=c.fixed_length; break;
            case ReadComponentType::Insert:
                if (i+1!=components.size() || c.equivalence==ComponentEquivalence::ObservedSequence)
                    return std::nullopt;
                break;
            default: return std::nullopt;
        }
        if (n>32-bound) return std::nullopt;
        bound+=n;
    }
    return bound;
}

// An adapter alignment beginning at zero never examines bases beyond the
// maximum permitted observed span. If the window has that full length, all
// longer reads have identical terminal-partial eligibility (none). Shorter
// windows retain the exact remaining length and every byte, including Ns.
inline std::optional<std::size_t> adapter_bound(const AdapterMatcher& matcher) {
    const auto& opt=matcher.options();
    if (opt.metric!=BarcodeDistanceMetric::Edit || !opt.maximum_distance || matcher.size()>4)
        return std::nullopt;
    std::size_t bound=0;
    for (std::size_t i=0;i<matcher.size();++i) {
        auto n=matcher.sequence(i).size();
        if (n>64 || opt.maximum_distance>64-n) return std::nullopt;
        bound=std::max(bound,n+opt.maximum_distance);
    }
    return bound;
}

struct PrefixCache {
    std::shared_ptr<const JointReadParser> owner;
    std::optional<std::size_t> bound;
    Table<ReadParseResult,32,4096> table;
    ReadParseResult scratch;
};
struct AdapterCache {
    std::shared_ptr<const AdapterMatcher> owner;
    std::optional<std::size_t> bound;
    Table<std::vector<AdapterMatch>,64,4096> table;
    std::vector<AdapterMatch> scratch;
};

template<class Cache, class Owner, class Bound>
Cache& get_cache(std::vector<std::unique_ptr<Cache>>& caches,
    std::size_t& cursor, const std::shared_ptr<const Owner>& owner, Bound&& bound)
{
    for (auto& c:caches) if(c->owner==owner) return *c;
    auto c=std::make_unique<Cache>();
    c->owner=owner; c->bound=bound(*owner);
    auto* result=c.get();
    if(caches.size()<8) caches.push_back(std::move(c));
    else {caches[cursor]=std::move(c);cursor=(cursor+1)%8;}
    return *result;
}

inline const ReadParseResult* prefix(const std::shared_ptr<const JointReadParser>& parser,
    std::string_view read)
{
    if(!active) return nullptr;
    thread_local std::vector<std::unique_ptr<PrefixCache>> caches;
    thread_local std::size_t cursor=0;
    auto& c=get_cache(caches,cursor,parser,prefix_bound);
    if(!c.bound) return nullptr;
    return c.table.get(read.substr(0,*c.bound),read.size(),[&]{return parser->parse(read);},
        [](const ReadParseResult& r){return r.components.capacity()<=8;},
        statistics.prefix_hits,statistics.prefix_misses,c.scratch);
}

// Returns relative coordinates. Caller adds the original candidate start.
// Long/unsupported matchers return nullptr for the qualified generic path.
inline const std::vector<AdapterMatch>* adapter(const std::shared_ptr<const AdapterMatcher>& matcher,
    std::string_view remaining)
{
    if(!active || !adapter_enabled) return nullptr;
    thread_local std::vector<std::unique_ptr<AdapterCache>> caches;
    thread_local std::size_t cursor=0;
    auto& c=get_cache(caches,cursor,matcher,adapter_bound);
    if(!c.bound) return nullptr;
    const auto key=remaining.substr(0,*c.bound);
    return c.table.get(key,key.size(),[&]{return matcher->match_at(key,0);},
        [](const std::vector<AdapterMatch>& v){return v.capacity()<=32;},
        statistics.adapter_hits,statistics.adapter_misses,c.scratch);
}

} // namespace unidex::p08memo
