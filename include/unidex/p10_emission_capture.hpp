#pragma once

#ifdef UNIDEX_P10_CAPTURE

#include "unidex/executable_assay.hpp"
#include "unidex/sequencing_batch.hpp"

#include <nlohmann/json.hpp>

#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

namespace unidex::p10 {

using Json = nlohmann::json;

inline Json capture_record(const SequencingRecord& r)
{
    Json j = {
        {"ordinal", r.ordinal},
        {"name", r.name},
        {"header_comment", r.header_comment},
        {"sequence", r.sequence},
        {"alignment_flags", r.alignment_flags}
    };

    j["qualities"] = r.qualities
        ? Json::binary(*r.qualities)
        : Json(nullptr);

    j["read_group"] = r.read_group
        ? Json(*r.read_group)
        : Json(nullptr);

    return j;
}

inline Json capture_barcode(const AssignedBarcode& b)
{
    return {
        {"role", b.role},
        {"stream", b.stream},
        {"observed_sequence", b.observed_sequence},
        {"matching_sequence", b.matching_sequence},
        {"barcode_index", b.barcode_index
            ? Json(*b.barcode_index) : Json(nullptr)},
        {"distance", b.distance},
        {"metadata", b.metadata}
    };
}

class EmissionCapture {
public:
    EmissionCapture()
    {
        const char* path = std::getenv("UNIDEX_P10_CAPTURE_DIR");

        if (!path || !*path)
            return;

        directory_ = path;

        const char* limit = std::getenv("UNIDEX_P10_CAPTURE_LIMIT");

        if (!limit || !*limit)
            throw std::runtime_error(
                "P10 capture requires an explicit positive limit"
            );

        limit_ = std::stoull(limit);

        if (!limit_)
            throw std::runtime_error("P10 capture limit is zero");

        std::filesystem::create_directories(directory_);

        if (!std::filesystem::is_empty(directory_))
            throw std::runtime_error(
                "P10 capture directory must be empty"
            );

        enabled_ = true;
    }

    void capture(
        std::size_t mode_index,
        const AssayResult& result,
        const SequencingBundleView& view
    )
    {
        if (!enabled_)
            return;

        auto ticket = next_.load(std::memory_order_relaxed);

        do {
            if (ticket >= limit_)
                return;
        } while (!next_.compare_exchange_weak(
            ticket, ticket + 1,
            std::memory_order_relaxed
        ));

        Json j = {
            {"schema_version", 1},
            {"mode_index", mode_index},
            {"ordinal", result.ordinal},
            {"identity", result.identity},
            {"status", static_cast<int>(result.status)},
            {"input_group_index", view.input_group_index()},
            {"group_ordinal", view.group_ordinal()},
            {"barcodes", Json::object()},
            {"output_reads", Json::object()}
        };

        const auto global = view.global_ordinal();

        j["global_ordinal"] = global
            ? Json(*global)
            : Json(nullptr);

        for (const auto& [role, b] : result.barcodes)
            j["barcodes"][role] = capture_barcode(b);

        for (const auto& [role, r] : result.output_reads)
            j["output_reads"][role] = capture_record(r);

        auto bytes = Json::to_msgpack(j);

        std::lock_guard<std::mutex> lock(mutex_);

        if (!output_.is_open()) {
            output_.open(
                directory_ / "emissions.msgpack",
                std::ios::binary | std::ios::out
            );

            if (!output_)
                throw std::runtime_error(
                    "Cannot open P10 emission fixture"
                );
        }

        // Little-endian uint64 length prefix.
        const auto size = static_cast<std::uint64_t>(bytes.size());

        unsigned char prefix[8];

        for (unsigned i = 0; i < 8; ++i)
            prefix[i] = static_cast<unsigned char>(
                (size >> (8 * i)) & 0xff
            );

        output_.write(
            reinterpret_cast<const char*>(prefix), 8
        );

        output_.write(
            reinterpret_cast<const char*>(bytes.data()),
            static_cast<std::streamsize>(bytes.size())
        );

        if (!output_)
            throw std::runtime_error("P10 fixture write failed");

        ++written_;
    }

    ~EmissionCapture()
    {
        if (!enabled_)
            return;

        output_.close();

        std::ofstream manifest(directory_ / "manifest.json");

        manifest << Json{
            {"schema_version", 1},
            {"encoding", "uint64_le_length_prefixed_msgpack"},
            {"requested_emissions", limit_},
            {"written_emissions", written_}
        }.dump(2) << '\n';
    }

private:
    bool enabled_ = false;
    std::filesystem::path directory_;
    std::uint64_t limit_ = 0;
    std::atomic<std::uint64_t> next_{0};
    std::uint64_t written_ = 0;
    std::mutex mutex_;
    std::ofstream output_;
};

inline EmissionCapture& recorder()
{
    static EmissionCapture instance;
    return instance;
}

} // namespace unidex::p10

#endif
