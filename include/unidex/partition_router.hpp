#pragma once

#include "unidex/output_assembler.hpp"
#include "unidex/output_template.hpp"

#include <filesystem>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace unidex {

using PartitionIdentity = std::vector<std::string>;

struct PartitionDestination {

    PartitionIdentity identity;

    std::string mode;

    OutputFormat format = OutputFormat::Fastq;

    OutputLayout layout = OutputLayout::SingleEnd;

    std::vector<std::filesystem::path> files;
};

class PartitionRouter {

public:

    PartitionRouter(
        const std::string& run,
        const ResolvedMode& mode
    );

    PartitionDestination route(
        const AssembledOutput& assembled
    ) const;

    OutputFormat format() const noexcept;

    OutputLayout layout() const noexcept;

private:

    std::string run_;
    std::string mode_;

    std::filesystem::path directory_;

    OutputFormat format_ = OutputFormat::Fastq;

    OutputLayout layout_ = OutputLayout::SingleEnd;

    bool gzip_ = true;

    std::vector<std::string> partition_roles_;

    std::string partition_separator_;

    std::optional<OutputTemplate> filename_template_;
};


// One registry shared across all routers in a run.
//
// Tracks filename ownership independently of
// physical writer state.

class PartitionRegistry {

public:

    void register_destination(
        const PartitionDestination& destination
    );

    std::size_t partition_count() const noexcept;

    std::size_t file_count() const noexcept;

    const std::map<
        PartitionIdentity,
        PartitionDestination
    >& destinations() const noexcept;

private:

    std::map<
        PartitionIdentity,
        PartitionDestination
    > destinations_;

    std::map<
        std::filesystem::path,
        PartitionIdentity
    > file_owners_;
};

} // namespace unidex
