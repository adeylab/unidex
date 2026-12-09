#include "unidex/output_validation.hpp"

#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <linux/fs.h>
#include <sys/syscall.h>
#include <unistd.h>
#include "unidex/partition_manager.hpp"

#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace unidex {

namespace fs = std::filesystem;

namespace {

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

    staging_ = create_staging_directory(
        options_.output_directory
    );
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
    if (finalized_ || failed_) {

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
                path.filename()
                == "_unidex_output_manifest.json"
            ) {

                throw std::invalid_argument(
                    "Reserved output manifest filename"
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
                required >
                options_.maximum_open_files - open_files_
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

            partition.writer =
                std::make_unique<PartitionWriter>(
                    partition.staged_paths,
                    settings
                );

            it = partitions_.emplace(
                destination.identity,
                std::move(partition)
            ).first;

            open_files_ += required;
        }

        it->second.writer->write(bundle);

    } catch (...) {

        failed_ = true;

        throw;
    }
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

        for (auto& [key, partition] : partitions_) {

            (void)key;

            partition.writer->close();
        }

        open_files_ = 0;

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


void PartitionManager::validate_outputs() const
{
    if (!finalized_ || failed_) {

        throw std::logic_error(
            "Validate only finalized outputs"
        );
    }

    for (const auto& [key, partition] : partitions_) {

        (void)key;

        const auto& paths =
            published_
            ? partition.destination.files
            : partition.staged_paths;

        const auto validation =
            validate_physical_output(

                paths,

                partition.destination.format,

                partition.destination.layout,

                partition.writer->bundles_written()
            );

        if (
            validation.records
            != partition.writer->records_written()
        ) {

            throw std::runtime_error(
                "Independent output validation failed"
            );
        }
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

        // Atomic no-replace directory publication.

        const auto status = ::syscall(

            SYS_renameat2,

            AT_FDCWD,

            staging_.c_str(),

            AT_FDCWD,

            options_.output_directory.c_str(),

            RENAME_NOREPLACE
        );

        if (status != 0) {

            const int error = errno;

            throw std::runtime_error(

                std::string("Atomic publication failed: ")

                + std::strerror(error)
            );
        }

        published_ = true;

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
            partition.writer->bundles_written();

        const auto partition_records =
            partition.writer->records_written();

        bundles += partition_bundles;

        records += partition_records;

        partitions.push_back({

            {"identity", key},

            {"mode", partition.destination.mode},

            {"bundles", partition_bundles},

            {"records", partition_records},

            {"writer_closed",
                partition.writer->closed()},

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

        {"output_directory",
            options_.output_directory.string()},

        {"staging_directory", staging_.string()},

        {"maximum_open_files",
            options_.maximum_open_files},

        {"open_files", open_files_},

        {"partition_count", partitions_.size()},

        {"file_count", files},

        {"bundles_written", bundles},

        {"records_written", records},

        {"output_bytes", bytes},

        {"partitions", partitions}
    };
}

} // namespace unidex
