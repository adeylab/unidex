#include <future>
#include "unidex/output_validation.hpp"

#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <linux/fs.h>
#include <sys/syscall.h>
#include <unistd.h>
#include "unidex/partition_manager.hpp"
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <limits>
#include <system_error>
#include <unistd.h>


#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace unidex {

namespace fs = std::filesystem;

namespace {

constexpr unsigned char bgzf_terminal_block[28] = {
    31,139,8,4,0,0,0,0,0,255,
    6,0,66,67,2,0,27,0,
    3,0,0,0,0,0,0,0,0,0
};

void append_bgzf_terminal_block(const fs::path& path)
{
    const int fd = ::open(
        path.c_str(),
        O_WRONLY | O_APPEND | O_CLOEXEC | O_NOFOLLOW
    );

    if (fd < 0)
        throw std::system_error(
            errno,
            std::generic_category(),
            "Cannot open BGZF output for finalization"
        );

    std::size_t offset = 0;

    try {

        while (offset < sizeof(bgzf_terminal_block)) {

            const auto written = ::write(
                fd,
                bgzf_terminal_block + offset,
                sizeof(bgzf_terminal_block) - offset
            );

            if (written < 0) {

                if (errno == EINTR)
                    continue;

                throw std::system_error(
                    errno,
                    std::generic_category(),
                    "Cannot append BGZF terminal block"
                );
            }

            if (!written)
                throw std::runtime_error(
                    "BGZF terminal write made no progress"
                );

            offset += static_cast<std::size_t>(written);
        }

    } catch (...) {

        ::close(fd);
        throw;
    }

    if (::close(fd) != 0)
        throw std::system_error(
            errno,
            std::generic_category(),
            "Cannot close finalized BGZF output"
        );
}

void verify_bgzf_terminal_block(const fs::path& path)
{
    std::ifstream input(path, std::ios::binary);

    if (!input)
        throw std::runtime_error(
            "Cannot open finalized BGZF output"
        );

    input.seekg(
        -static_cast<std::streamoff>(
            sizeof(bgzf_terminal_block)
        ),
        std::ios::end
    );

    unsigned char observed[sizeof(bgzf_terminal_block)] {};

    input.read(
        reinterpret_cast<char*>(observed),
        sizeof(observed)
    );

    if (!input
        || std::memcmp(
            observed,
            bgzf_terminal_block,
            sizeof(observed)
        ) != 0)
        throw std::runtime_error(
            "Missing or invalid BGZF terminal block"
        );
}


fs::path create_staging_directory(
    const fs::path& destination
)
{
    const auto parent =
        destination.parent_path();

    fs::create_directories(parent);

    auto pattern = (
        parent
        / (
            ".unidex-stage-"
            + destination.filename().string()
            + "-XXXXXX"
        )
    ).string();

    std::vector<char> buffer(
        pattern.begin(),
        pattern.end()
    );

    buffer.push_back('\0');

    const char* created =
        ::mkdtemp(buffer.data());

    if (!created) {

        throw std::runtime_error(
            "Cannot create private staging directory"
        );
    }

    return fs::path(created);
}


int rename_no_replace(
    const fs::path& source,
    const fs::path& destination
)
{
    const auto status = ::syscall(
        SYS_renameat2,
        AT_FDCWD,
        source.c_str(),
        AT_FDCWD,
        destination.c_str(),
        RENAME_NOREPLACE
    );

    return status == 0 ? 0 : errno;
}


bool unsupported_rename_flag(int error)
{
    return error == EINVAL
        || error == ENOSYS
        || error == EOPNOTSUPP;
}


PublicationBackend probe_publication_backend(
    const fs::path& staging,
    bool force_reserved
)
{
    const auto probe =
        staging / ".publication_probe";

    fs::create_directory(probe);

    try {

        const auto from = probe / "source";
        const auto to = probe / "destination";

        fs::create_directory(from);

        const auto sentinel = from / "sentinel.txt";

        {
            std::ofstream stream(sentinel);

            stream.exceptions(
                std::ios::badbit | std::ios::failbit
            );

            stream << "UniDex publication probe\n";
            stream.close();
        }

        if (!force_reserved) {

            const int result =
                rename_no_replace(from, to);

            if (result == 0) {

                // Verify that the backend actually honors
                // no-replace semantics.

                fs::create_directory(from);

                const int collision =
                    rename_no_replace(from, to);

                if (collision != EEXIST) {

                    throw std::runtime_error(
                        "Filesystem did not honor "
                        "RENAME_NOREPLACE"
                    );
                }

                fs::remove_all(probe);

                return PublicationBackend::NativeNoReplace;
            }

            if (!unsupported_rename_flag(result)) {

                throw std::runtime_error(
                    std::string("Publication probe failed: ")
                    + std::strerror(result)
                );
            }
        }

        // Test the alternative backend on the same filesystem.

        if (!fs::create_directory(to)) {

            throw std::runtime_error(
                "Cannot reserve publication probe directory"
            );
        }

        if (fs::create_directory(to)) {

            throw std::runtime_error(
                "Publication directory reservation "
                "did not detect an existing directory"
            );
        }

        const auto linked =
            to / "sentinel.txt";

        fs::create_hard_link(
            sentinel,
            linked
        );

        if (!fs::equivalent(sentinel, linked)) {

            throw std::runtime_error(
                "Publication hard-link verification failed"
            );
        }

        // Confirm that hard-link creation cannot replace
        // an existing file.

        std::error_code collision;

        fs::create_hard_link(
            sentinel,
            linked,
            collision
        );

        if (collision != std::errc::file_exists) {

            throw std::runtime_error(
                "Filesystem did not honor "
                "exclusive hard-link creation"
            );
        }

        fs::remove_all(probe);

        return PublicationBackend::ReservedDirectory;

    } catch (...) {

        std::error_code cleanup_error;

        fs::remove_all(
            probe,
            cleanup_error
        );

        throw;
    }
}


// Reserve the destination atomically and install files
// without replacement. The completion manifest is linked last.
//
// All staged files are retained if any operation fails.

void publish_reserved_directory(
    const fs::path& staging,
    const fs::path& destination
)
{
    const auto marker_name =
        "_unidex_output_manifest.json";

    const auto marker =
        staging / marker_name;

    std::vector<fs::path> files;

    for (
        const auto& entry :
        fs::directory_iterator(staging)
    ) {

        const auto status =
            entry.symlink_status();

        if (!fs::is_regular_file(status)) {

            throw std::runtime_error(
                "Unsupported staged publication entry: "
                + entry.path().string()
            );
        }

        if (entry.path().filename() != marker_name) {

            files.push_back(entry.path());
        }
    }

    if (
        !fs::is_regular_file(
            fs::symlink_status(marker)
        )
    ) {

        throw std::runtime_error(
            "Missing staged completion manifest"
        );
    }

    // mkdir provides exclusive destination reservation.
    // Never reuse an existing directory, even if empty.

    if (!fs::create_directory(destination)) {

        throw std::runtime_error(
            "Output directory already exists: "
            + destination.string()
        );
    }

    // Match the existing private staging-directory policy.
    fs::permissions(
        destination,
        fs::status(staging).permissions(),
        fs::perm_options::replace
    );

    for (const auto& path : files) {

        fs::create_hard_link(
            path,
            destination / path.filename()
        );
    }

    // Publication commit point. Do not perform potentially
    // throwing operations after this succeeds.

    fs::create_hard_link(
        marker,
        destination / marker_name
    );
}


} // anonymous namespace

PartitionManager::PartitionManager(
    const PartitionManagerOptions& options
)
    : options_(options)
{
    if (
        options_.output_directory.empty()
        || !options_.output_directory.is_absolute()
        || !options_.maximum_open_files
    ) {

        throw std::invalid_argument(
            "Invalid partition manager configuration"
        );
    }

    options_.output_directory =
        fs::weakly_canonical(
            options_.output_directory
        );

    if (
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
    );

    try {

        publication_backend_ =
            probe_publication_backend(
                staging_,
                options_.force_reserved_directory_publication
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

    } catch (...) {

        std::error_code cleanup_error;

        fs::remove_all(
            staging_,
            cleanup_error
        );

        throw;
    }
}

PartitionManager::~PartitionManager() = default;

void PartitionManager::register_mode(
    const std::string& mode,
    const UnifiedOutputOptions& options
)
{
    if (
        finalized_
        || failed_
        || !partitions_.empty()
    ) {

        throw std::logic_error(
            "Register modes before writing outputs"
        );
    }

    if (
        mode.empty()
        || !mode_options_.emplace(
            mode, options
        ).second
    ) {

        throw std::invalid_argument(
            "Empty or duplicate output mode"
        );
    }
}

void PartitionManager::write(
    const PartitionDestination& destination,
    const OutputBundle& bundle
)
{
    if (finalized_ || failed_ || parallel_fragment_writers_) {

        throw std::logic_error(
            "Partition manager is not writable"
        );
    }

    try {

        const auto& settings =
            mode_options_.at(destination.mode);

        if (
            destination.format != settings.format
            || destination.layout != settings.layout
        ) {

            throw std::invalid_argument(
                "Partition output options mismatch"
            );
        }

        for (const auto& path : destination.files) {

            if (
                path.parent_path()
                != options_.output_directory
            ) {

                throw std::invalid_argument(
                    "Output destination outside run directory"
                );
            }

            if (
                path.filename().string()
                    .starts_with("_unidex_")
            ) {

                throw std::invalid_argument(
                    "Reserved UniDex output filename"
                );
            }
        }

        registry_.register_destination(destination);

        auto it = partitions_.find(
            destination.identity
        );

        if (it == partitions_.end()) {

            const auto required =
                destination.files.size();

            if (
                required > options_.maximum_open_files
                || (
                    !spool_
                    && required >
                        options_.maximum_open_files - open_files_
                )
            ) {

                throw std::runtime_error(
                    "Maximum open output files exceeded; "
                    "shard management is not enabled"
                );
            }

            ActivePartition partition;

            partition.destination = destination;

            for (const auto& final : destination.files) {

                partition.staged_paths.push_back(
                    staging_ / final.filename()
                );
            }

            if (!spool_) {

                partition.writer =
                    std::make_unique<PartitionWriter>(
                        partition.staged_paths,
                        settings
                    );
            }

            it = partitions_.emplace(
                destination.identity,
                std::move(partition)
            ).first;

            if (!spool_) {

                open_files_ += required;

                if (open_files_ > peak_open_files_) {

                    peak_open_files_ = open_files_;
                }
            }
        }

        if (it->second.retired) {

            throw std::logic_error(
                "Cannot write to a retired output partition"
            );
        }

        auto& partition = it->second;

        if (partition.fragment_output) {

            throw std::logic_error(
                "Cannot mix record and fragment output"
            );
        }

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

        partition.records += paired ? 2 : 1;

    } catch (...) {

        failed_ = true;

        throw;
    }
}


void PartitionManager::write_fastq_fragment(
    const PartitionDestination& destination,
    const EncodedFastqBundle& fragment
)
{
    if (finalized_ || failed_ || parallel_fragment_writers_) {

        throw std::logic_error(
            "Partition manager is not writable"
        );
    }

    try {
        const auto& settings =
            mode_options_.at(destination.mode);

        if (
            destination.format != settings.format
            || destination.layout != settings.layout
        ) {

            throw std::invalid_argument(
                "Partition output options mismatch"
            );
        }

        for (const auto& path : destination.files) {

            if (
                path.parent_path()
                != options_.output_directory
            ) {

                throw std::invalid_argument(
                    "Output destination outside run directory"
                );
            }

            if (
                path.filename().string()
                    .starts_with("_unidex_")
            ) {

                throw std::invalid_argument(
                    "Reserved UniDex output filename"
                );
            }
        }


        validate_fastq_fragment_bundle(
            fragment,
            settings
        );

        // Fragment output bypasses molecular spooling.
        // The fragment is already fully encoded.

        const bool paired =
            settings.layout == OutputLayout::PairedEnd;

        const std::size_t required =
            paired ? 2 : 1;

        if (destination.files.size() != required) {

            throw std::invalid_argument(
                "FASTQ fragment destination file count mismatch"
            );
        }

        if (required > options_.maximum_open_files) {

            throw std::runtime_error(
                "Insufficient output file budget"
            );
        }

        registry_.register_destination(destination);

        auto it = partitions_.find(
            destination.identity
        );

        if (it == partitions_.end()) {

            ActivePartition partition;

            partition.destination = destination;

            partition.fragment_output = true;

            for (const auto& final : destination.files) {

                partition.staged_paths.push_back(
                    staging_ / final.filename()
                );
            }

            // New fragment destinations must create
            // their physical files exclusively.

            for (const auto& path : partition.staged_paths) {

                const int fd = ::open(
                    path.c_str(),
                    O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC,
                    0666
                );

                if (fd < 0) {

                    throw std::system_error(
                        errno,
                        std::generic_category(),
                        "Cannot create FASTQ fragment output: "
                        + path.string()
                    );
                }

                ++open_files_;

                if (open_files_ > peak_open_files_)
                    peak_open_files_ = open_files_;

                const int status = ::close(fd);

                const int saved_errno = errno;

                --open_files_;

                if (status != 0) {

                    throw std::system_error(
                        saved_errno,
                        std::generic_category(),
                        "Cannot close FASTQ fragment output"
                    );
                }
            }

            it = partitions_.emplace(
                destination.identity,
                std::move(partition)
            ).first;
        }

        auto& partition = it->second;

        if (
            partition.retired
            || partition.writer_closed
        ) {
            throw std::logic_error(
                "Cannot append to closed FASTQ partition"
            );
        }

        if (!partition.fragment_output) {

            throw std::logic_error(
                "Cannot mix record and fragment output"
            );
        }

        // Ensure counters can be updated before
        // performing any physical writes.

        const auto bundles = fragment.bundles();

        const auto records = fragment.records();

        if (
            bundles >
                std::numeric_limits<std::uint64_t>::max()
                    - partition.bundles
            || records >
                std::numeric_limits<std::uint64_t>::max()
                    - partition.records
        ) {
            throw std::overflow_error(
                "FASTQ partition count overflow"
            );
        }

        // No persistent output descriptors.
        //
        // Paired fragments are emitted by one manager
        // operation. A failure of either mate aborts
        // the complete unpublished run.

        const auto append =
            [&](const std::filesystem::path& path,
                const std::string& bytes) {

                if (
                    open_files_
                    >= options_.maximum_open_files
                ) {
                    throw std::runtime_error(
                        "Maximum open output files exceeded"
                    );
                }

                const int fd = ::open(
                    path.c_str(),
                    O_WRONLY | O_APPEND
                        | O_CLOEXEC | O_NOFOLLOW
                );

                if (fd < 0) {

                    throw std::system_error(
                        errno,
                        std::generic_category(),
                        "Cannot reopen FASTQ fragment output: "
                        + path.string()
                    );
                }

                ++open_files_;

                if (open_files_ > peak_open_files_)
                    peak_open_files_ = open_files_;

                try {

                    std::size_t offset = 0;

                    while (offset < bytes.size()) {

                        // Keep individual system calls
                        // comfortably below ssize_t limits.

                        const auto remaining =
                            bytes.size() - offset;

                        const auto count =
                            remaining > 64ULL * 1024 * 1024
                            ? 64ULL * 1024 * 1024
                            : remaining;

                        const auto written = ::write(
                            fd,
                            bytes.data() + offset,
                            count
                        );

                        if (written < 0) {

                            if (errno == EINTR)
                                continue;

                            throw std::system_error(
                                errno,
                                std::generic_category(),
                                "FASTQ fragment append failed"
                            );
                        }

                        if (!written) {

                            throw std::runtime_error(
                                "FASTQ fragment append made no progress"
                            );
                        }

                        offset +=
                            static_cast<std::size_t>(
                                written
                            );
                    }

                } catch (...) {

                    ::close(fd);

                    --open_files_;

                    throw;
                }

                const int status = ::close(fd);

                const int saved_errno = errno;

                --open_files_;

                if (status != 0) {

                    throw std::system_error(
                        saved_errno,
                        std::generic_category(),
                        "FASTQ fragment output close failed"
                    );
                }
            };

        append(
            partition.staged_paths.at(0),
            fragment.first.bytes
        );

        if (fragment.second) {

            append(
                partition.staged_paths.at(1),
                fragment.second->bytes
            );
        }

        partition.bundles += bundles;

        partition.records += records;

    } catch (...) {

        failed_ = true;

        throw;
    }
}

P08FastqRange PartitionManager::reserve_fastq_fragment(
    const PartitionDestination& destination,
    const EncodedFastqBundle& fragment
)
{
    if (finalized_ || failed_ || !parallel_fragment_writers_ || spool_) {

        throw std::logic_error(
            "Partition manager is not writable"
        );
    }

    try {
        const auto& settings =
            mode_options_.at(destination.mode);

        if (
            destination.format != settings.format
            || destination.layout != settings.layout
        ) {

            throw std::invalid_argument(
                "Partition output options mismatch"
            );
        }

        for (const auto& path : destination.files) {

            if (
                path.parent_path()
                != options_.output_directory
            ) {

                throw std::invalid_argument(
                    "Output destination outside run directory"
                );
            }

            if (
                path.filename().string()
                    .starts_with("_unidex_")
            ) {

                throw std::invalid_argument(
                    "Reserved UniDex output filename"
                );
            }
        }


        validate_fastq_fragment_bundle(
            fragment,
            settings
        );

        // Fragment output bypasses molecular spooling.
        // The fragment is already fully encoded.

        const bool paired =
            settings.layout == OutputLayout::PairedEnd;

        const std::size_t required =
            paired ? 2 : 1;

        if (destination.files.size() != required) {

            throw std::invalid_argument(
                "FASTQ fragment destination file count mismatch"
            );
        }

        if (required > options_.maximum_open_files) {

            throw std::runtime_error(
                "Insufficient output file budget"
            );
        }

        registry_.register_destination(destination);

        auto it = partitions_.find(
            destination.identity
        );

        if (it == partitions_.end()) {

            ActivePartition partition;

            partition.destination = destination;

            partition.fragment_output = true;

            for (const auto& final : destination.files) {

                partition.staged_paths.push_back(
                    staging_ / final.filename()
                );
            }

            // New fragment destinations must create
            // their physical files exclusively.

            for (const auto& path : partition.staged_paths) {

                const int fd = ::open(
                    path.c_str(),
                    O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC,
                    0666
                );

                if (fd < 0) {

                    throw std::system_error(
                        errno,
                        std::generic_category(),
                        "Cannot create FASTQ fragment output: "
                        + path.string()
                    );
                }

                ++open_files_;

                if (open_files_ > peak_open_files_)
                    peak_open_files_ = open_files_;

                const int status = ::close(fd);

                const int saved_errno = errno;

                --open_files_;

                if (status != 0) {

                    throw std::system_error(
                        saved_errno,
                        std::generic_category(),
                        "Cannot close FASTQ fragment output"
                    );
                }
            }

            it = partitions_.emplace(
                destination.identity,
                std::move(partition)
            ).first;
        }

        auto& partition = it->second;

        if (
            partition.retired
            || partition.writer_closed
        ) {
            throw std::logic_error(
                "Cannot append to closed FASTQ partition"
            );
        }

        if (!partition.fragment_output) {

            throw std::logic_error(
                "Cannot mix record and fragment output"
            );
        }

        // Ensure counters can be updated before
        // performing any physical writes.

        const auto bundles = fragment.bundles();

        const auto records = fragment.records();

        if (
            bundles >
                std::numeric_limits<std::uint64_t>::max()
                    - partition.bundles
            || records >
                std::numeric_limits<std::uint64_t>::max()
                    - partition.records
        ) {
            throw std::overflow_error(
                "FASTQ partition count overflow"
            );
        }

        P08FastqRange result;
        result.bundles = bundles;
        auto reserve_file = [&](std::size_t i,const EncodedFastqFragment& encoded) {
            auto& offset = partition.parallel_offsets[i];
            p08_check_offset(offset, encoded.bytes.size());
            P08FileRange range{partition.staged_paths.at(i), offset,
                encoded.bytes.size(), encoded.uncompressed_bytes, encoded.compressed};
            offset += range.bytes;
            return range;
        };
        result.first = reserve_file(0,fragment.first);
        if (fragment.second) result.second = reserve_file(1,*fragment.second);
        partition.parallel_ranges.push_back(result);
        partition.bundles += bundles;
        partition.records += records;
        return result;
    } catch (...) {
        failed_ = true;
        throw;
    }
}

void PartitionManager::begin_parallel_fragment_output(std::size_t writers)
{
    if (!writers || writers >= options_.maximum_open_files || finalized_ || failed_
        || spool_ || !partitions_.empty() || open_files_ || parallel_fragment_writers_)
        throw std::logic_error("Invalid parallel FASTQ writer initialization");
    parallel_fragment_writers_ = writers;
    // Conservative bound: at most one fd per writing worker and one
    // coordinator file-creation fd. No other physical output path may run.
    peak_open_files_ = std::max(peak_open_files_, writers + 1);
}


void PartitionManager::close_partition(
    const PartitionIdentity& identity,
    ActivePartition& partition
)
{
    if (partition.writer_closed) {
        return;
    }

    if (partition.fragment_output) {

        // Fragment members contain data only. Append
        // exactly one terminal BGZF member per file.
        const auto& settings =
            mode_options_.at(partition.destination.mode);

        if (settings.fastq.bgzf) {

            for (const auto& path : partition.staged_paths)
                append_bgzf_terminal_block(path);
        }

        partition.writer_closed = true;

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
)
{
    if (finalized_ || failed_) {

        throw std::logic_error(
            "Partition manager cannot retire outputs"
        );
    }

    try {

        const auto it = partitions_.find(identity);

        if (it == partitions_.end()) {

            throw std::invalid_argument(
                "Cannot retire unknown output partition"
            );
        }

        auto& partition = it->second;

        if (partition.retired) {

            return;
        }

        close_partition(identity, partition);

        partition.retired = true;

        ++retired_partitions_;

    } catch (...) {

        failed_ = true;

        throw;
    }
}


std::size_t
PartitionManager::retired_partition_count() const noexcept
{
    return retired_partitions_;
}


std::size_t
PartitionManager::peak_open_files() const noexcept
{
    return peak_open_files_;
}


void PartitionManager::finalize()
{
    if (finalized_) {
        return;
    }

    if (failed_) {

        throw std::runtime_error(
            "Cannot finalize failed partition manager"
        );
    }

    try {

        // Application workers have drained before finalization. Independent
        // direct CRAM handles may close in bounded waves while the shared
        // codec pool remains alive. Registry/count accounting stays serial.
        const auto close_workers = options_.cram_finalize_workers;
        if (!spool_ && close_workers > 1) {
            std::vector<PartitionWriter*> jobs;
            for (auto& [key, partition] : partitions_) {
                (void)key;
                if (!partition.writer_closed && !partition.fragment_output
                    && partition.destination.format == OutputFormat::Cram
                    && partition.writer) jobs.push_back(partition.writer.get());
            }
            if (jobs.size() > 1) {
                for (std::size_t i = 0; i < jobs.size(); i += close_workers) {
                    std::vector<std::future<void>> pending;
                    for (std::size_t j = i; j < jobs.size() && j-i < close_workers; ++j) {
                        auto* writer = jobs[j];
                        pending.emplace_back(std::async(std::launch::async, [writer] { writer->close(); }));
                    }
                    for (auto& future : pending) future.get();
                }
            }
        }
        for (auto& [key, partition] : partitions_) {
            // close() is idempotent; existing checks, destruction and
            // open-file accounting execute on the coordinator.
            close_partition(key, partition);
        }

        if (open_files_ != 0) {

            throw std::logic_error(
                "Output writers remain open after finalization"
            );
        }

        if (spool_) {

            spool_->finish();
        }

        finalized_ = true;

        const auto manifest_path =
            staging_ / "_unidex_output_manifest.json";

        std::ofstream manifest(manifest_path);

        manifest.exceptions(
            std::ios::badbit | std::ios::failbit
        );

        manifest << summary().dump(2) << '\n';

        manifest.close();

    } catch (...) {

        finalized_ = false;

        failed_ = true;

        throw;
    }
}


void PartitionManager::validate_outputs(std::size_t workers)
{
    if (!finalized_ || failed_ || published_)
        throw std::logic_error("Validate only finalized staged outputs");
    validated_ = false;
    try {
        std::vector<const P08FastqRange*> ranges;
        for (const auto& [key, partition] : partitions_) {
            (void)key;
            if (!parallel_fragment_writers_) {

                const auto& settings =
                    mode_options_.at(partition.destination.mode);

                if (partition.destination.format == OutputFormat::Fastq
                    && settings.fastq.bgzf) {

                    for (const auto& path : partition.staged_paths)
                        verify_bgzf_terminal_block(path);
                }

                const auto validation = validate_physical_output(partition.staged_paths,
                    partition.destination.format, partition.destination.layout, partition.bundles);
                if (validation.records != partition.records)
                    throw std::runtime_error("Independent output validation failed");
                continue;
            }
            const bool paired = partition.destination.layout == OutputLayout::PairedEnd;
            if (!partition.fragment_output || partition.destination.format != OutputFormat::Fastq
                || partition.staged_paths.size() != (paired ? 2u : 1u))
                throw std::logic_error("Unexpected parallel FASTQ partition state");
            std::array<std::uint64_t,2> offsets{};
            std::uint64_t bundles=0, records=0;
            for (const auto& range : partition.parallel_ranges) {
                if (!range.bundles || bool(range.second)!=paired)
                    throw std::logic_error("Invalid FASTQ range ledger");
                auto check = [&](const P08FileRange& r,std::size_t i){
                    if (r.path!=partition.staged_paths[i] || r.offset!=offsets[i] || !r.bytes || !r.text_bytes)
                        throw std::runtime_error("FASTQ range ledger gap or overlap");
                    p08_check_offset(r.offset,r.bytes);
                    offsets[i]+=r.bytes;
                };
                check(range.first,0);
                if (range.second) check(*range.second,1);
                bundles+=range.bundles;
                records+=range.bundles*(paired?2u:1u);
                ranges.push_back(&range);
            }
            if (bundles!=partition.bundles || records!=partition.records || offsets!=partition.parallel_offsets)
                throw std::runtime_error("FASTQ range ledger accounting mismatch");
            const auto& settings =
                mode_options_.at(partition.destination.mode);

            const std::uint64_t terminal_bytes =
                settings.fastq.bgzf
                    ? sizeof(bgzf_terminal_block)
                    : 0;

            for (std::size_t i=0;i<partition.staged_paths.size();++i) {

                const auto& path=partition.staged_paths[i];

                if (offsets[i] >
                    std::numeric_limits<std::uint64_t>::max()
                        - terminal_bytes)
                    throw std::overflow_error(
                        "FASTQ physical file size overflow"
                    );

                const auto expected =
                    offsets[i] + terminal_bytes;

                if (!fs::is_regular_file(path)
                    || fs::is_symlink(path)
                    || fs::file_size(path)!=expected)
                    throw std::runtime_error(
                        "Staged FASTQ physical file extent mismatch"
                    );

                if (settings.fastq.bgzf)
                    verify_bgzf_terminal_block(path);
            }
        }
        if (parallel_fragment_writers_)
            p08_validate_ranges(ranges, std::max<std::size_t>(1,std::min(workers,options_.maximum_open_files)));
        validated_ = true;
    } catch (...) {
        failed_ = true;
        throw;
    }
}

void PartitionManager::publish()
{
    if (published_) {
        return;
    }

    if (!finalized_ || failed_) {

        throw std::logic_error(
            "Publish only finalized outputs"
        );
    }

    if (!validated_) {

        throw std::logic_error(
            "Physical output validation is required "
            "before publication"
        );
    }

    const auto manifest_path =
        staging_ / "_unidex_output_manifest.json";

    // Prepare the final manifest before the
    // directory becomes visible at its final path.

    auto manifest = summary();

    manifest["status"] = "complete";

    manifest["published"] = true;

    for (auto& partition : manifest["partitions"]) {

        for (auto& file : partition["files"]) {

            file.erase("staged_path");
        }
    }

    manifest.erase("staging_directory");

    try {

        std::ofstream stream(manifest_path);

        stream.exceptions(
            std::ios::badbit | std::ios::failbit
        );

        stream << manifest.dump(2) << '\n';

        stream.close();

        if (
            publication_backend_
            == PublicationBackend::NativeNoReplace
        ) {

            const int error =
                rename_no_replace(
                    staging_,
                    options_.output_directory
                );

            if (error != 0) {

                throw std::runtime_error(
                    std::string("Atomic publication failed: ")
                    + std::strerror(error)
                );
            }

        } else {

            publish_reserved_directory(
                staging_,
                options_.output_directory
            );
        }

        published_ = true;

        // Hard-linked destination files remain intact
        // when the staged directory entries are removed.
        //
        // Cleanup failure must not invalidate a committed
        // output publication.

        if (
            publication_backend_
            == PublicationBackend::ReservedDirectory
        ) {

            std::error_code cleanup_error;

            fs::remove_all(
                staging_,
                cleanup_error
            );
        }

    } catch (...) {

        failed_ = true;

        // Best-effort correction of the staged
        // manifest if publication was unsuccessful.

        try {

            std::ofstream stream(manifest_path);

            stream << summary().dump(2) << '\n';

        } catch (...) {
        }

        throw;
    }
}

const char*
PartitionManager::publication_backend_name() const noexcept
{
    return publication_backend_
        == PublicationBackend::NativeNoReplace
        ? "native_no_replace"
        : "reserved_directory_hardlinks";
}


bool PartitionManager::published()
    const noexcept
{
    return published_;
}

bool PartitionManager::finalized()
    const noexcept
{
    return finalized_;
}

bool PartitionManager::failed()
    const noexcept
{
    return failed_;
}

std::size_t PartitionManager::open_files()
    const noexcept
{
    return open_files_;
}

std::size_t PartitionManager::partition_count()
    const noexcept
{
    return partitions_.size();
}

const fs::path&
PartitionManager::staging_directory()
    const noexcept
{
    return staging_;
}

nlohmann::json PartitionManager::summary() const
{
    using Json = nlohmann::json;

    Json partitions = Json::array();

    std::uint64_t bundles = 0;

    std::uint64_t records = 0;

    std::uint64_t bytes = 0;

    std::size_t files = 0;

    for (const auto& [key, partition] : partitions_) {

        Json paths = Json::array();

        for (
            std::size_t i = 0;
            i < partition.staged_paths.size();
            ++i
        ) {

            const auto& staged =
                published_
                ? partition.destination.files[i]
                : partition.staged_paths[i];

            std::uint64_t size = 0;

            if (fs::is_regular_file(staged)) {

                size = fs::file_size(staged);
            }

            bytes += size;

            ++files;

            paths.push_back({

                {"staged_path", staged.string()},

                {"final_path",
                    partition.destination.files[i]
                        .string()},

                {"size_bytes", size}
            });
        }

        const auto partition_bundles =
            partition.bundles;

        const auto partition_records =
            partition.records;

        bundles += partition_bundles;

        records += partition_records;

        partitions.push_back({

            {"identity", key},

            {"mode", partition.destination.mode},

            {"bundles", partition_bundles},

            {"records", partition_records},

            {"writer_closed",
                partition.writer_closed},

            {"retired", partition.retired},

            {"files", paths}
        });
    }

    return {

        {"schema_version", 1},

        {"status",
            failed_
            ? "failed"
            : published_
                ? "complete"
                : finalized_
                    ? "staged_complete"
                    : "writing"},

        {"published", published_},

        {"validated", validated_},

        {"publication_backend",
            publication_backend_name()},

        {"output_directory",
            options_.output_directory.string()},

        {"staging_directory", staging_.string()},

        {"writer_strategy",
            spool_ ? "buffered_spool" : "direct"},

        {"spool",
            spool_ ? spool_->summary() : Json(nullptr)},

        {"maximum_open_files",
            options_.maximum_open_files},

        {"open_files", open_files_},

        {"peak_open_files", peak_open_files_},

        {"retired_partition_count",
            retired_partitions_},

        {"partition_count", partitions_.size()},

        {"file_count", files},

        {"bundles_written", bundles},

        {"records_written", records},

        {"output_bytes", bytes},

        {"partitions", partitions}
    };
}

} // namespace unidex
