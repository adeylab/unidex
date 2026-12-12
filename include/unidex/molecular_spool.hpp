#pragma once

#include "unidex/bundle_codec.hpp"
#include "unidex/partition_router.hpp"

#include <nlohmann/json.hpp>

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>

namespace unidex {

struct MolecularSpoolOptions {

    std::filesystem::path directory;

    std::size_t buffer_memory_bytes =
        128ULL * 1024ULL * 1024ULL;

    std::size_t partition_buffer_bytes =
        256ULL * 1024ULL;
};

class MolecularSpool {

public:

    explicit MolecularSpool(
        const MolecularSpoolOptions& options
    );

    ~MolecularSpool();

    MolecularSpool(const MolecularSpool&) = delete;

    MolecularSpool& operator=(
        const MolecularSpool&
    ) = delete;

    void append(
        const PartitionIdentity& identity,
        const OutputBundle& bundle
    );

    // Replay without discarding the source data.
    // The partition becomes immutable after successful replay.

    void replay(
        const PartitionIdentity& identity,
        const std::function<void(
            const OutputBundle&
        )>& consumer
    );

    // Release only after successful replay and downstream close.

    void release(
        const PartitionIdentity& identity
    );

    // Remove the private spool directory after all
    // partitions have been replayed and released.

    void finish();

    std::uint64_t bundles(
        const PartitionIdentity& identity
    ) const;

    std::size_t buffered_bytes() const noexcept;

    std::size_t peak_buffered_bytes() const noexcept;

    std::size_t partition_count() const noexcept;

    bool failed() const noexcept;

    nlohmann::json summary() const;

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};

} // namespace unidex
