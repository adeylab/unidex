#pragma once
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace unidex {
// Finite, exact mixed-radix identities. A role's matching sequence maps to
// its canonical identity. Non-bijective mappings use the general path.
class P08DenseIdentity {
    struct Hash {
        using is_transparent = void;
        std::size_t operator()(std::string_view x) const noexcept {
            return std::hash<std::string_view>{}(x);
        }
    };
    struct Role {
        std::string name;
        std::vector<std::string> canonical;
        std::unordered_map<std::string,std::size_t,Hash,std::equal_to<>> matching;
    };
    std::vector<Role> roles_;
    std::size_t size_=1;
public:
    using Values=std::vector<std::pair<std::string,std::string>>;
    bool add_role(std::string name, Values values, std::size_t limit) {
        if (values.empty() || size_>limit/values.size()) return false;
        if (!roles_.empty() && name<=roles_.back().name) return false;
        // Sorting by canonical identity makes numeric ordering identical to
        // lexicographic ordering of the original structured identity keys.
        std::sort(values.begin(),values.end(),[](const auto& a,const auto& b){return a.second<b.second;});
        Role role; role.name=std::move(name);
        role.canonical.reserve(values.size()); role.matching.reserve(values.size());
        for(auto& [matching,canonical]:values) {
            if(matching.empty() || canonical.empty() || (!role.canonical.empty() && role.canonical.back()==canonical)) return false;
            if(!role.matching.emplace(std::move(matching),role.canonical.size()).second) return false;
            role.canonical.push_back(std::move(canonical));
        }
        size_*=role.canonical.size(); roles_.push_back(std::move(role)); return true;
    }
    std::size_t size() const noexcept {return size_;}
    template<class Getter> std::size_t encode(Getter&& get) const {
        std::size_t result=0;
        for(const auto& role:roles_) {
            const auto it=role.matching.find(std::string_view(get(role.name)));
            if(it==role.matching.end()) throw std::logic_error("Assigned barcode outside compiled identity: "+role.name);
            result=result*role.canonical.size()+it->second;
        }
        return result;
    }
    std::vector<std::string> decode(std::size_t id) const {
        if(id>=size_) throw std::out_of_range("Dense barcode identity");
        std::vector<std::string> result(roles_.size());
        for(std::size_t i=roles_.size();i>0;--i) {
            const auto& r=roles_[i-1]; result[i-1]=r.canonical[id%r.canonical.size()];id/=r.canonical.size();
        }
        return result;
    }
};
// Each plan is constructed at most once for publication. Contending workers
// may construct private candidates, but only the winning immutable plan is
// shared; its lifetime extends through final reduction. No hash collisions,
// no per-molecule locks, no per-worker duplication of complete plans.
template<class Plan> class P08DensePlanTable {
    P08DenseIdentity codec_;
    std::unique_ptr<std::atomic<Plan*>[]> slots_;
public:
    explicit P08DensePlanTable(P08DenseIdentity codec):codec_(std::move(codec)),slots_(std::make_unique<std::atomic<Plan*>[]>(codec_.size())) {
        for(std::size_t i=0;i<codec_.size();++i) slots_[i].store(nullptr,std::memory_order_relaxed);
    }
    ~P08DensePlanTable(){for(std::size_t i=0;i<codec_.size();++i) delete slots_[i].load(std::memory_order_relaxed);}
    P08DensePlanTable(const P08DensePlanTable&)=delete;
    P08DensePlanTable& operator=(const P08DensePlanTable&)=delete;
    const P08DenseIdentity& codec() const noexcept{return codec_;}
    template<class Factory> Plan& get(std::size_t id,Factory&& make) {
        if(id>=codec_.size()) throw std::out_of_range("Dense plan index");
        auto& slot=slots_[id]; auto* found=slot.load(std::memory_order_acquire);
        if(found) return *found;
        auto candidate=make(); if(!candidate) throw std::logic_error("Empty dense plan");
        auto* proposed=candidate.get();
        if(slot.compare_exchange_strong(found,proposed,std::memory_order_acq_rel,std::memory_order_acquire)) return *candidate.release();
        return *found;
    }
    template<class Visitor> void visit(Visitor&& visitor) const {
        for(std::size_t i=0;i<codec_.size();++i) if(auto* plan=slots_[i].load(std::memory_order_acquire)) visitor(i,*plan);
    }
};
// Counter scope may reuse this exact emission count. One-based and checked;
// compare-exchange avoids wrapping even on overflow. No speculative counts
// reach a published output if the transaction fails.
inline std::uint64_t p08_increment_emissions(std::atomic<std::uint64_t>& count) {
    auto old=count.load(std::memory_order_relaxed);
    for(;;) {
        if(old==std::numeric_limits<std::uint64_t>::max()) throw std::overflow_error("Dense emission counter overflow");
        if(count.compare_exchange_weak(old,old+1,std::memory_order_relaxed)) return old+1;
    }
}
} // namespace unidex
