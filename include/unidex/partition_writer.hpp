#pragma once

#include "unidex/partition_router.hpp"

#include <memory>
#include <vector>

namespace unidex {

class PartitionWriter {

public:

    PartitionWriter(
        const std::vector<std::filesystem::path>& paths,
        const UnifiedOutputOptions& options
    );

    ~PartitionWriter();

    PartitionWriter(const PartitionWriter&) = delete;

    PartitionWriter& operator=(
        const PartitionWriter&
    ) = delete;

    void write(const OutputBundle& bundle);

    void close();

    std::uint64_t bundles_written() const noexcept;

    std::uint64_t records_written() const noexcept;

    bool failed() const noexcept;

    bool closed() const noexcept;

private:

    struct Impl;

    std::unique_ptr<Impl> impl_;
};

} // namespace unidex
