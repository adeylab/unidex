#pragma once

#include "unidex/partition_writer.hpp"
#include "unidex/fastq_fragment_bundle.hpp"
#include "unidex/p08_fragment_io.hpp"
#include "unidex/molecular_spool.hpp"

#include <filesystem>
#include <map>
#include <memory>

namespace unidex {

enum class PublicationBackend {
    NativeNoReplace,
    ReservedDirectory
};

enum class WriterManagementStrategy {
    Direct,
    BufferedSpool
};

struct PartitionManagerOptions {

    std::filesystem::path output_directory;

    std::size_t maximum_open_files = 128;

    // Development/testing override. The default automatically
    // selects the appropriate filesystem backend.
    bool force_reserved_directory_publication = false;

    WriterManagementStrategy writer_strategy =
        WriterManagementStrategy::Direct;

    std::size_t buffer_memory_bytes =
        128ULL * 1024ULL * 1024ULL;

    std::size_t partition_buffer_bytes =
        256ULL * 1024ULL;

    // Coordinator-provided budget for independent direct CRAM closes.
    // Other output formats and standalone callers retain serial closing.
    std::size_t cram_finalize_workers = 1;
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

    // Append a complete single-end or paired-end FASTQ
    // fragment. The caller serializes manager access.
    //
    // Fragment order determines output order.

    void write_fastq_fragment(
        const PartitionDestination& destination,
        const EncodedFastqBundle& fragment
    );

    // Permanently close an existing output partition.
    // Its files and statistics remain available for validation.
    void retire(const PartitionIdentity& identity);

    std::size_t retired_partition_count() const noexcept;

    std::size_t peak_open_files() const noexcept;

    void finalize();

    void begin_parallel_fragment_output(std::size_t writers);
    P08FastqRange reserve_fastq_fragment(
        const PartitionDestination& destination,
        const EncodedFastqBundle& fragment);
    void validate_outputs(std::size_t workers = 1);

    void publish();

    bool published() const noexcept;

    const char* publication_backend_name() const noexcept;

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

        std::uint64_t bundles = 0;

        std::uint64_t records = 0;

        // Fragment output does not require a persistent
        // compression stream or physical writer.

        bool fragment_output = false;
        std::array<std::uint64_t,2> parallel_offsets{};
        std::vector<P08FastqRange> parallel_ranges;

        bool writer_closed = false;

        bool retired = false;
    };

    void close_partition(
        const PartitionIdentity& identity,
        ActivePartition& partition
    );

    std::unique_ptr<MolecularSpool> spool_;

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

    std::size_t peak_open_files_ = 0;

    std::size_t retired_partitions_ = 0;

    PublicationBackend publication_backend_ =
        PublicationBackend::NativeNoReplace;

    std::size_t parallel_fragment_writers_ = 0;
    bool validated_ = false;

    bool published_ = false;

    bool finalized_ = false;

    bool failed_ = false;
};

} // namespace unidex
