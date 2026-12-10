from pathlib import Path

header_path = Path("include/unidex/partition_manager.hpp")
source_path = Path("src/partition_manager.cpp")

header = header_path.read_text()
source = source_path.read_text()

states = [
    "enum class WriterManagementStrategy" in header,
    "void PartitionManager::close_partition(" in source
]

if all(states):
    print("MOLECULAR_SPOOL_INTEGRATION=ALREADY_APPLIED")
    raise SystemExit(0)

if any(states):
    raise RuntimeError("Partially applied migration")


def replace(text, old, new):

    count = text.count(old)

    if count != 1:
        raise RuntimeError(
            f"Expected one anchor, found {count}:\n{old}"
        )

    return text.replace(old, new, 1)


# ============================================================
# 1. Extend the public configuration.
# ============================================================

header = replace(
    header,
    '#include "unidex/partition_writer.hpp"',
    '''#include "unidex/partition_writer.hpp"
#include "unidex/molecular_spool.hpp"'''
)

header = replace(
    header,
    'struct PartitionManagerOptions {',
    '''enum class WriterManagementStrategy {
    Direct,
    BufferedSpool
};

struct PartitionManagerOptions {'''
)

# Append new fields after the existing fields to preserve
# aggregate initialization in previous tests.

header = replace(
    header,
    '''    bool force_reserved_directory_publication = false;
};''',
    '''    bool force_reserved_directory_publication = false;

    WriterManagementStrategy writer_strategy =
        WriterManagementStrategy::Direct;

    std::size_t buffer_memory_bytes =
        128ULL * 1024ULL * 1024ULL;

    std::size_t partition_buffer_bytes =
        256ULL * 1024ULL;
};'''
)


# ============================================================
# 2. Separate physical writer lifetime from partition state.
# ============================================================

header = replace(
    header,
    '''        std::unique_ptr<PartitionWriter> writer;

        bool retired = false;''',
    '''        std::unique_ptr<PartitionWriter> writer;

        std::uint64_t bundles = 0;

        std::uint64_t records = 0;

        bool writer_closed = false;

        bool retired = false;'''
)

header = replace(
    header,
    '''    PartitionManagerOptions options_;''',
    '''    void close_partition(
        const PartitionIdentity& identity,
        ActivePartition& partition
    );

    std::unique_ptr<MolecularSpool> spool_;

    PartitionManagerOptions options_;'''
)


# ============================================================
# 3. Initialize the private spool directory.
# ============================================================

source = replace(
    source,
    '''    staging_ = create_staging_directory(
        options_.output_directory
    );''',
    '''    if (
        options_.writer_strategy
            == WriterManagementStrategy::BufferedSpool
        && (
            !options_.buffer_memory_bytes
            || !options_.partition_buffer_bytes
            || options_.partition_buffer_bytes
                > options_.buffer_memory_bytes
        )
    ) {

        throw std::invalid_argument(
            "Invalid buffered writer configuration"
        );
    }

    staging_ = create_staging_directory(
        options_.output_directory
    );'''
)

source = replace(
    source,
    '''                options_.force_reserved_directory_publication
            );

    } catch (...) {''',
    '''                options_.force_reserved_directory_publication
            );

        if (
            options_.writer_strategy
                == WriterManagementStrategy::BufferedSpool
        ) {

            MolecularSpoolOptions settings;

            settings.directory =
                staging_ / "_unidex_spool";

            settings.buffer_memory_bytes =
                options_.buffer_memory_bytes;

            settings.partition_buffer_bytes =
                options_.partition_buffer_bytes;

            spool_ = std::make_unique<MolecularSpool>(
                settings
            );
        }

    } catch (...) {'''
)


# ============================================================
# 4. Register partitions without unnecessarily opening writers.
# ============================================================

source = replace(
    source,
    '''            if (
                required >
                options_.maximum_open_files - open_files_
            ) {''',
    '''            if (
                required > options_.maximum_open_files
                || (
                    !spool_
                    && required >
                        options_.maximum_open_files - open_files_
                )
            ) {'''
)

source = replace(
    source,
    '''            partition.writer =
                std::make_unique<PartitionWriter>(
                    partition.staged_paths,
                    settings
                );''',
    '''            if (!spool_) {

                partition.writer =
                    std::make_unique<PartitionWriter>(
                        partition.staged_paths,
                        settings
                    );
            }'''
)

source = replace(
    source,
    '''            open_files_ += required;

            if (open_files_ > peak_open_files_) {

                peak_open_files_ = open_files_;
            }''',
    '''            if (!spool_) {

                open_files_ += required;

                if (open_files_ > peak_open_files_) {

                    peak_open_files_ = open_files_;
                }
            }'''
)


# ============================================================
# 5. Route complete molecular bundles.
# ============================================================

source = replace(
    source,
    '''        it->second.writer->write(bundle);''',
    '''        auto& partition = it->second;

        if (partition.writer_closed) {

            throw std::logic_error(
                "Cannot write to a closed output partition"
            );
        }

        const bool paired =
            settings.layout == OutputLayout::PairedEnd;

        // Enforce the same molecular layout contract
        // before either physical writing or spooling.

        if (paired) {

            if (
                !bundle.second
                || bundle.first.mate != OutputMate::First
                || bundle.second->mate != OutputMate::Second
                || bundle.first.name != bundle.second->name
                || bundle.first.read_group
                    != bundle.second->read_group
            ) {

                throw std::invalid_argument(
                    "Inconsistent paired output bundle"
                );
            }

        } else if (
            bundle.second
            || bundle.first.mate != OutputMate::Single
        ) {

            throw std::invalid_argument(
                "Unexpected paired output bundle"
            );
        }

        if (spool_) {

            spool_->append(
                destination.identity,
                bundle
            );

        } else {

            partition.writer->write(bundle);
        }

        ++partition.bundles;

        partition.records += paired ? 2 : 1;'''
)


# ============================================================
# 6. Consolidate and close an individual partition.
# ============================================================

source = replace(
    source,
    '''void PartitionManager::retire(
    const PartitionIdentity& identity
)''',
    '''void PartitionManager::close_partition(
    const PartitionIdentity& identity,
    ActivePartition& partition
)
{
    if (partition.writer_closed) {
        return;
    }

    const auto required =
        partition.staged_paths.size();

    if (spool_) {

        if (
            required >
            options_.maximum_open_files - open_files_
        ) {

            throw std::runtime_error(
                "Insufficient output file budget for spool replay"
            );
        }

        const auto& settings =
            mode_options_.at(
                partition.destination.mode
            );

        partition.writer =
            std::make_unique<PartitionWriter>(
                partition.staged_paths,
                settings
            );

        open_files_ += required;

        if (open_files_ > peak_open_files_) {

            peak_open_files_ = open_files_;
        }

        if (
            spool_->bundles(identity)
            != partition.bundles
        ) {

            throw std::runtime_error(
                "Partition spool count mismatch"
            );
        }

        spool_->replay(
            identity,
            [&](const OutputBundle& bundle) {

                partition.writer->write(bundle);
            }
        );
    }

    if (!partition.writer) {

        throw std::logic_error(
            "Missing physical partition writer"
        );
    }

    if (required > open_files_) {

        throw std::logic_error(
            "Output file accounting underflow"
        );
    }

    partition.writer->close();

    if (
        partition.writer->bundles_written()
            != partition.bundles
        || partition.writer->records_written()
            != partition.records
    ) {

        throw std::runtime_error(
            "Physical partition writer count mismatch"
        );
    }

    // Destroy the closed writer, releasing compression
    // buffers, alignment headers and other resources.

    partition.writer.reset();

    open_files_ -= required;

    if (spool_) {

        // Validate the consolidated sequencing output
        // before discarding its source molecular frames.

        const auto validation =
            validate_physical_output(
                partition.staged_paths,
                partition.destination.format,
                partition.destination.layout,
                partition.bundles
            );

        if (validation.records != partition.records) {

            throw std::runtime_error(
                "Consolidated spool output validation failed"
            );
        }

        spool_->release(identity);
    }

    partition.writer_closed = true;
}


void PartitionManager::retire(
    const PartitionIdentity& identity
)'''
)


# ============================================================
# 7. Use the shared close operation for early retirement.
# ============================================================

source = replace(
    source,
    '''        const auto file_count =
            partition.staged_paths.size();

        if (file_count > open_files_) {

            throw std::logic_error(
                "Output file accounting underflow"
            );
        }

        partition.writer->close();

        partition.retired = true;

        open_files_ -= file_count;

        ++retired_partitions_;''',
    '''        close_partition(identity, partition);

        partition.retired = true;

        ++retired_partitions_;'''
)


# ============================================================
# 8. Consolidate remaining partitions during finalization.
# ============================================================

source = replace(
    source,
    '''        for (auto& [key, partition] : partitions_) {

            (void)key;

            if (!partition.retired) {

                partition.writer->close();
            }
        }

        open_files_ = 0;''',
    '''        for (auto& [key, partition] : partitions_) {

            close_partition(key, partition);
        }

        if (open_files_ != 0) {

            throw std::logic_error(
                "Output writers remain open after finalization"
            );
        }

        if (spool_) {

            spool_->finish();
        }'''
)


# ============================================================
# 9. Validate final outputs using persistent counts.
# ============================================================

source = replace(
    source,
    '''                    partition.writer->bundles_written()''',
    '''                    partition.bundles'''
)

source = replace(
    source,
    '''                != partition.writer->records_written()''',
    '''                != partition.records'''
)


# ============================================================
# 10. Preserve summary statistics after writer destruction.
# ============================================================

source = replace(
    source,
    '''        const auto partition_bundles =
            partition.writer->bundles_written();

        const auto partition_records =
            partition.writer->records_written();''',
    '''        const auto partition_bundles =
            partition.bundles;

        const auto partition_records =
            partition.records;'''
)

source = replace(
    source,
    '''            {"writer_closed",
                partition.writer->closed()},''',
    '''            {"writer_closed",
                partition.writer_closed},'''
)

source = replace(
    source,
    '''        {"maximum_open_files",
            options_.maximum_open_files},''',
    '''        {"writer_strategy",
            spool_ ? "buffered_spool" : "direct"},

        {"spool",
            spool_ ? spool_->summary() : Json(nullptr)},

        {"maximum_open_files",
            options_.maximum_open_files},'''
)


# All anchors verified before either source file is modified.

header_path.write_text(header)
source_path.write_text(source)

print("MOLECULAR_SPOOL_INTEGRATION=PASS")
