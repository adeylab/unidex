#pragma once

#include "unidex/partition_writer.hpp"

#include <filesystem>
#include <map>
#include <memory>

namespace unidex {

struct PartitionManagerOptions {

    std::filesystem::path output_directory;

    std::size_t maximum_open_files = 128;
};

class PartitionManager {

public:

    explicit PartitionManager(
        const PartitionManagerOptions& options
    );

    ~PartitionManager();

    PartitionManager(const PartitionManager&) = delete;

    PartitionManager& operator=(
        const PartitionManager&
    ) = delete;

    void register_mode(
        const std::string& mode,
        const UnifiedOutputOptions& options
    );

    void write(
        const PartitionDestination& destination,
        const OutputBundle& bundle
    );

    void finalize();

    void validate_outputs() const;

    void publish();

    bool published() const noexcept;

    bool finalized() const noexcept;

    bool failed() const noexcept;

    std::size_t open_files() const noexcept;

    std::size_t partition_count() const noexcept;

    const std::filesystem::path&
    staging_directory() const noexcept;

    nlohmann::json summary() const;

private:

    struct ActivePartition {

        PartitionDestination destination;

        std::vector<std::filesystem::path>
            staged_paths;

        std::unique_ptr<PartitionWriter> writer;
    };

    PartitionManagerOptions options_;

    std::filesystem::path staging_;

    PartitionRegistry registry_;

    std::map<
        std::string,
        UnifiedOutputOptions
    > mode_options_;

    std::map<
        PartitionIdentity,
        ActivePartition
    > partitions_;

    std::size_t open_files_ = 0;

    bool published_ = false;

    bool finalized_ = false;

    bool failed_ = false;
};

} // namespace unidex
