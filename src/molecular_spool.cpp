#include "unidex/molecular_spool.hpp"

#include <fstream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

namespace unidex {

namespace fs = std::filesystem;

struct MolecularSpool::Impl {

    struct Partition {

        std::string buffer;

        fs::path path;

        std::uint64_t bundles = 0;

        std::uint64_t encoded_bytes = 0;

        std::uint64_t disk_bytes = 0;

        std::uint64_t flushes = 0;

        bool replayed = false;

        bool released = false;
    };

    MolecularSpoolOptions options;

    std::map<
        PartitionIdentity,
        Partition
    > partitions;

    // Ordered by serialized payload size.
    // Avoid scanning all observed partitions under memory pressure.

    using BufferKey = std::pair<
        std::size_t,
        PartitionIdentity
    >;

    std::set<BufferKey> active_buffers;

    std::size_t buffered = 0;

    std::size_t peak_buffered = 0;

    std::uint64_t total_bundles = 0;

    std::uint64_t total_encoded_bytes = 0;

    std::uint64_t total_disk_bytes_written = 0;

    std::uint64_t total_disk_bytes_read = 0;

    std::uint64_t current_disk_bytes = 0;

    std::uint64_t peak_disk_bytes = 0;

    std::uint64_t flush_count = 0;

    std::uint64_t pressure_flush_count = 0;

    std::uint64_t oversized_frames = 0;

    std::size_t spool_files_created = 0;

    std::size_t current_spool_files = 0;

    std::size_t peak_spool_files = 0;

    std::size_t replayed_partitions = 0;

    std::size_t released_partitions = 0;

    std::size_t memory_only_partitions = 0;

    bool failed = false;

    bool finished = false;

    void require_active() const
    {
        if (failed || finished) {

            throw std::logic_error(
                "Molecular spool is not active"
            );
        }
    }

    void erase_buffer_index(
        const PartitionIdentity& identity,
        const Partition& partition
    )
    {
        if (partition.buffer.empty()) {
            return;
        }

        if (
            active_buffers.erase({
                partition.buffer.size(),
                identity
            }) != 1
        ) {

            throw std::logic_error(
                "Spool buffer index inconsistency"
            );
        }
    }

    void clear_buffer(
        const PartitionIdentity& identity,
        Partition& partition
    )
    {
        erase_buffer_index(identity, partition);

        if (partition.buffer.size() > buffered) {

            throw std::logic_error(
                "Spool buffer accounting underflow"
            );
        }

        buffered -= partition.buffer.size();

        // Actually release the allocation, not only the
        // logical contents of the string.

        std::string().swap(partition.buffer);
    }

    void append_disk(
        Partition& partition,
        std::string_view data
    )
    {
        if (data.empty()) {
            return;
        }

        const bool first_write =
            partition.disk_bytes == 0;

        if (
            first_write
            && fs::exists(partition.path)
        ) {

            throw std::runtime_error(
                "Unexpected existing molecular spool"
            );
        }

        if (
            !first_write
            && (
                !fs::is_regular_file(partition.path)
                || fs::is_symlink(partition.path)
                || fs::file_size(partition.path)
                    != partition.disk_bytes
            )
        ) {

            throw std::runtime_error(
                "Molecular spool size inconsistency"
            );
        }

        std::ofstream stream(
            partition.path,
            std::ios::binary
                | std::ios::app
        );

        stream.exceptions(
            std::ios::badbit
                | std::ios::failbit
        );

        stream.write(
            data.data(),
            static_cast<std::streamsize>(
                data.size()
            )
        );

        stream.close();

        partition.disk_bytes += data.size();

        ++partition.flushes;

        ++flush_count;

        total_disk_bytes_written += data.size();

        current_disk_bytes += data.size();

        if (current_disk_bytes > peak_disk_bytes) {

            peak_disk_bytes = current_disk_bytes;
        }

        if (first_write) {

            ++spool_files_created;

            ++current_spool_files;

            if (
                current_spool_files
                > peak_spool_files
            ) {

                peak_spool_files =
                    current_spool_files;
            }
        }
    }

    void flush(
        const PartitionIdentity& identity,
        Partition& partition
    )
    {
        if (partition.buffer.empty()) {
            return;
        }

        append_disk(
            partition,
            partition.buffer
        );

        clear_buffer(
            identity, partition
        );
    }

    void reclaim(std::size_t required)
    {
        if (
            required
            > options.buffer_memory_bytes
        ) {

            throw std::logic_error(
                "Oversized frame entered buffer reclaim"
            );
        }

        while (
            buffered >
                options.buffer_memory_bytes
                - required
        ) {

            if (active_buffers.empty()) {

                throw std::logic_error(
                    "No spool buffer available for reclaim"
                );
            }

            // Copy identity because flush erases the
            // selected index entry.

            const auto identity =
                active_buffers.rbegin()->second;

            auto& partition =
                partitions.at(identity);

            flush(identity, partition);

            ++pressure_flush_count;
        }
    }
};


MolecularSpool::MolecularSpool(
    const MolecularSpoolOptions& options
)
    : impl_(std::make_unique<Impl>())
{
    if (
        options.directory.empty()
        || !options.directory.is_absolute()
        || !options.buffer_memory_bytes
        || !options.partition_buffer_bytes
        || options.partition_buffer_bytes
            > options.buffer_memory_bytes
    ) {

        throw std::invalid_argument(
            "Invalid molecular spool configuration"
        );
    }

    impl_->options = options;

    // The parent must already exist.
    // Never reuse an existing spool directory.

    if (!fs::create_directory(options.directory)) {

        throw std::runtime_error(
            "Cannot exclusively create spool directory"
        );
    }

    fs::permissions(
        options.directory,
        fs::perms::owner_all,
        fs::perm_options::replace
    );
}


MolecularSpool::~MolecularSpool() = default;


void MolecularSpool::append(
    const PartitionIdentity& identity,
    const OutputBundle& bundle
)
{
    impl_->require_active();

    try {

        if (identity.empty()) {

            throw std::invalid_argument(
                "Empty molecular partition identity"
            );
        }

        auto [it, inserted] =
            impl_->partitions.try_emplace(identity);

        auto& partition = it->second;

        if (inserted) {

            partition.path =
                impl_->options.directory
                / (
                    "partition_"
                    + std::to_string(
                        impl_->partitions.size()
                    )
                    + ".spool"
                );
        }

        if (
            partition.replayed
            || partition.released
        ) {

            throw std::logic_error(
                "Cannot append to a retired molecular spool"
            );
        }

        const auto frame = encode_bundle(bundle);

        const auto size = frame.size();

        if (
            size >
                impl_->options.buffer_memory_bytes
        ) {

            // Preserve order by flushing any existing
            // data for this partition first.

            impl_->flush(identity, partition);

            impl_->append_disk(
                partition, frame
            );

            ++impl_->oversized_frames;

        } else {

            if (
                !partition.buffer.empty()
                && (
                    size >
                        impl_->options.partition_buffer_bytes
                    || partition.buffer.size() >
                        impl_->options.partition_buffer_bytes
                        - size
                )
            ) {

                impl_->flush(identity, partition);
            }

            impl_->reclaim(size);

            impl_->erase_buffer_index(
                identity, partition
            );

            partition.buffer.append(frame);

            impl_->buffered += size;

            impl_->active_buffers.emplace(
                partition.buffer.size(),
                identity
            );

            if (
                impl_->buffered
                > impl_->peak_buffered
            ) {

                impl_->peak_buffered =
                    impl_->buffered;
            }

            if (
                partition.buffer.size()
                >= impl_->options.partition_buffer_bytes
            ) {

                impl_->flush(identity, partition);
            }
        }

        ++partition.bundles;

        partition.encoded_bytes += size;

        ++impl_->total_bundles;

        impl_->total_encoded_bytes += size;

    } catch (...) {

        impl_->failed = true;

        throw;
    }
}


void MolecularSpool::replay(
    const PartitionIdentity& identity,
    const std::function<void(
        const OutputBundle&
    )>& consumer
)
{
    impl_->require_active();

    try {

        auto& partition =
            impl_->partitions.at(identity);

        if (
            partition.replayed
            || partition.released
        ) {

            throw std::logic_error(
                "Molecular spool was already replayed"
            );
        }

        std::uint64_t replayed = 0;

        if (partition.disk_bytes) {

            if (
                !fs::is_regular_file(partition.path)
                || fs::is_symlink(partition.path)
                || fs::file_size(partition.path)
                    != partition.disk_bytes
            ) {

                throw std::runtime_error(
                    "Missing or truncated molecular spool"
                );
            }

            std::ifstream stream(
                partition.path,
                std::ios::binary
            );

            if (!stream) {

                throw std::runtime_error(
                    "Cannot read molecular spool"
                );
            }

            OutputBundle bundle;

            while (
                read_spooled_bundle(
                    stream, bundle
                )
            ) {

                consumer(bundle);

                ++replayed;
            }

            impl_->total_disk_bytes_read +=
                partition.disk_bytes;
        }

        // Remaining memory frames always follow
        // any frames previously flushed to disk.

        std::string_view remaining(
            partition.buffer
        );

        while (!remaining.empty()) {

            if (
                remaining.size()
                < bundle_frame_header_bytes
            ) {

                throw std::runtime_error(
                    "Truncated in-memory spool header"
                );
            }

            std::uint32_t payload_length = 0;

            for (unsigned i = 0; i < 4; ++i) {

                payload_length |=
                    static_cast<std::uint32_t>(
                        static_cast<unsigned char>(
                            remaining[4 + i]
                        )
                    ) << (8 * i);
            }

            const auto frame_length =
                bundle_frame_header_bytes
                + static_cast<std::size_t>(
                    payload_length
                );

            if (
                frame_length > remaining.size()
            ) {

                throw std::runtime_error(
                    "Truncated in-memory molecular frame"
                );
            }

            const auto bundle =
                decode_bundle(
                    remaining.substr(
                        0, frame_length
                    )
                );

            consumer(bundle);

            ++replayed;

            remaining.remove_prefix(
                frame_length
            );
        }

        if (replayed != partition.bundles) {

            throw std::runtime_error(
                "Molecular spool replay count mismatch"
            );
        }

        partition.replayed = true;

        ++impl_->replayed_partitions;

        if (!partition.disk_bytes) {

            ++impl_->memory_only_partitions;
        }

    } catch (...) {

        impl_->failed = true;

        throw;
    }
}


void MolecularSpool::release(
    const PartitionIdentity& identity
)
{
    impl_->require_active();

    try {

        auto& partition =
            impl_->partitions.at(identity);

        if (
            !partition.replayed
            || partition.released
        ) {

            throw std::logic_error(
                "Cannot release unreplayed or released spool"
            );
        }

        if (partition.disk_bytes) {

            if (!fs::remove(partition.path)) {

                throw std::runtime_error(
                    "Cannot remove completed molecular spool"
                );
            }

            impl_->current_disk_bytes -=
                partition.disk_bytes;

            --impl_->current_spool_files;
        }

        impl_->clear_buffer(
            identity, partition
        );

        partition.released = true;

        ++impl_->released_partitions;

    } catch (...) {

        impl_->failed = true;

        throw;
    }
}


void MolecularSpool::finish()
{
    impl_->require_active();

    try {

        if (
            impl_->released_partitions
                != impl_->partitions.size()
            || impl_->buffered
            || !impl_->active_buffers.empty()
            || impl_->current_disk_bytes
            || impl_->current_spool_files
        ) {

            throw std::logic_error(
                "Cannot finish spool with unreleased partitions"
            );
        }

        // Deliberately do not use remove_all:
        // unexpected remaining files should cause failure.

        if (!fs::remove(impl_->options.directory)) {

            throw std::runtime_error(
                "Cannot remove completed spool directory"
            );
        }

        impl_->finished = true;

    } catch (...) {

        impl_->failed = true;

        throw;
    }
}


std::uint64_t MolecularSpool::bundles(
    const PartitionIdentity& identity
) const
{
    return impl_->partitions.at(identity).bundles;
}


std::size_t MolecularSpool::buffered_bytes()
    const noexcept
{
    return impl_->buffered;
}


std::size_t MolecularSpool::peak_buffered_bytes()
    const noexcept
{
    return impl_->peak_buffered;
}


std::size_t MolecularSpool::partition_count()
    const noexcept
{
    return impl_->partitions.size();
}


bool MolecularSpool::failed() const noexcept
{
    return impl_->failed;
}


nlohmann::json MolecularSpool::summary() const
{
    return {

        {"schema_version", 1},

        {"strategy", "buffered_spool"},

        {"failed", impl_->failed},

        {"finished", impl_->finished},

        {"partition_count",
            impl_->partitions.size()},

        {"bundles", impl_->total_bundles},

        {"encoded_bytes",
            impl_->total_encoded_bytes},

        {"buffer_memory_bytes",
            impl_->options.buffer_memory_bytes},

        {"partition_buffer_bytes",
            impl_->options.partition_buffer_bytes},

        {"buffered_bytes", impl_->buffered},

        {"peak_buffered_bytes",
            impl_->peak_buffered},

        {"disk_bytes_written",
            impl_->total_disk_bytes_written},

        {"disk_bytes_read",
            impl_->total_disk_bytes_read},

        {"current_disk_bytes",
            impl_->current_disk_bytes},

        {"peak_disk_bytes",
            impl_->peak_disk_bytes},

        {"flush_count",
            impl_->flush_count},

        {"pressure_flush_count",
            impl_->pressure_flush_count},

        {"oversized_frames",
            impl_->oversized_frames},

        {"spool_files_created",
            impl_->spool_files_created},

        {"current_spool_files",
            impl_->current_spool_files},

        {"peak_spool_files",
            impl_->peak_spool_files},

        {"replayed_partitions",
            impl_->replayed_partitions},

        {"released_partitions",
            impl_->released_partitions},

        {"memory_only_partitions",
            impl_->memory_only_partitions}
    };
}

} // namespace unidex
