#pragma once

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>

#include <nlohmann/json.hpp>

namespace unidex {

enum class ProfileRegion : std::size_t {

    AssayTotal,

    MetadataAssignment,

    JointParser,

    CandidateGeneration,

    BarcodeMatching,

    AdapterMatching,

    AdapterDistance,

    BarcodeMaterialization,

    TrimmingTotal,

    DistalTrimming,

    ResidualTrimming,

    InternalTrimming,

    FixedTrimming,

    QualityTrimming,

    RecordExtraction,

    Count
};


struct ProfileCounter {

    std::uint64_t calls = 0;

    std::uint64_t nanoseconds = 0;
};


inline constexpr std::size_t profile_region_count =
    static_cast<std::size_t>(
        ProfileRegion::Count
    );


using ProfileCounters =
    std::array<
        ProfileCounter,
        profile_region_count
    >;


#ifdef UNIDEX_ENABLE_PROFILING

inline thread_local ProfileCounters
    thread_profile_counters{};


class ProfileScope {

public:

    explicit ProfileScope(
        ProfileRegion region
    ) noexcept

        : region_(region),

          start_(
              std::chrono::steady_clock::now()
          )
    {
    }


    ~ProfileScope() noexcept
    {
        const auto elapsed =
            std::chrono::duration_cast<
                std::chrono::nanoseconds
            >(
                std::chrono::steady_clock::now()
                - start_
            ).count();

        auto& counter =
            thread_profile_counters[
                static_cast<std::size_t>(region_)
            ];

        ++counter.calls;

        counter.nanoseconds +=
            static_cast<std::uint64_t>(elapsed);
    }


    ProfileScope(const ProfileScope&) = delete;

    ProfileScope& operator=(
        const ProfileScope&
    ) = delete;

private:

    ProfileRegion region_;

    std::chrono::steady_clock::time_point start_;
};


inline void reset_profile_counters()
{
    thread_profile_counters = {};
}


inline ProfileCounters get_profile_counters()
{
    return thread_profile_counters;
}


#define UNIDEX_PROFILE_CONCAT_IMPL(a, b) a##b
#define UNIDEX_PROFILE_CONCAT(a, b) \
    UNIDEX_PROFILE_CONCAT_IMPL(a, b)

#define UNIDEX_PROFILE_SCOPE(region) \
    ::unidex::ProfileScope \
    UNIDEX_PROFILE_CONCAT(profile_scope_, __LINE__)( \
        ::unidex::ProfileRegion::region \
    )


#else


inline void reset_profile_counters()
{
}


inline ProfileCounters get_profile_counters()
{
    return {};
}


#define UNIDEX_PROFILE_SCOPE(region) \
    do {} while (false)


#endif


inline nlohmann::json profile_summary()
{
    static constexpr std::array<
        const char*,
        profile_region_count
    > names = {

        "assay_total",

        "metadata_assignment",

        "joint_parser",

        "candidate_generation",

        "barcode_matching",

        "adapter_matching",

        "adapter_distance",

        "barcode_materialization",

        "trimming_total",

        "distal_trimming",

        "residual_trimming",

        "internal_trimming",

        "fixed_trimming",

        "quality_trimming",

        "record_extraction"
    };

    const auto counters =
        get_profile_counters();

    nlohmann::json result =
        nlohmann::json::object();

    for (
        std::size_t i = 0;
        i < counters.size();
        ++i
    ) {

        const auto& counter = counters[i];

        result[names[i]] = {

            {"calls", counter.calls},

            {"seconds",
                counter.nanoseconds / 1.0e9},

            {"mean_nanoseconds",
                counter.calls
                ? static_cast<double>(
                    counter.nanoseconds
                  ) / counter.calls
                : 0.0}
        };
    }

    return result;
}

} // namespace unidex
