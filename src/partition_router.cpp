#include "unidex/partition_router.hpp"

#include <algorithm>
#include <set>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

bool safe_filename(const std::string& name)
{
    if (
        name.empty()
        || name == "."
        || name == ".."
        || name.size() > 255
    ) {

        return false;
    }

    for (unsigned char c : name) {

        if (
            c <= 32
            || c == 127
            || c == '/'
            || c == '\\'
        ) {

            return false;
        }
    }

    return true;
}

} // anonymous namespace


PartitionRouter::PartitionRouter(
    const std::string& run,
    const ResolvedMode& mode
)
    : run_(run),
      mode_(mode.name)
{
    const auto& config = mode.configuration;

    const auto& output = config.at("output");

    const auto& reads = config.at("output_reads");

    const auto format =
        output.at("format").get<std::string>();

    if (format == "fastq") {

        format_ = OutputFormat::Fastq;

        const auto compression =
            output.at("fastq").value(
                "compression",
                std::string("gzip")
            );

        if (
            compression != "gzip"
            && compression != "bgzf"
            && compression != "none"
        ) {
            throw std::invalid_argument(
                "Unsupported FASTQ compression"
            );
        }

        gzip_ = compression != "none";

    } else if (format == "bam") {

        format_ = OutputFormat::Bam;

    } else if (format == "cram") {

        format_ = OutputFormat::Cram;

    } else {

        throw std::invalid_argument(
            "Unsupported output format: " + format
        );
    }

    if (
        reads.contains("R1")
        && reads.contains("R2")
        && reads.size() == 2
    ) {

        layout_ = OutputLayout::PairedEnd;

    } else if (
        reads.contains("R1")
        && reads.size() == 1
    ) {

        layout_ = OutputLayout::SingleEnd;

    } else {

        throw std::invalid_argument(
            "Unsupported output read layout"
        );
    }

    directory_ =
        output.at("directory")
            .get<std::string>();

    if (
        directory_.empty()
        || !directory_.is_absolute()
    ) {

        throw std::invalid_argument(
            "Resolved output directory must be absolute"
        );
    }

    directory_ =
        std::filesystem::weakly_canonical(
            directory_
        );

    partition_roles_ = output.value(
        "partition_by",
        std::vector<std::string>{"mode"}
    );

    partition_separator_ = "-";

    std::set<std::string> allowed = {

        "run",
        "mode",
        "partition",
        "read",
        "extension"
    };

    std::set<std::string> seen;

    for (const auto& role : partition_roles_) {

        if (!seen.insert(role).second) {

            throw std::invalid_argument(
                "Duplicate partition role: " + role
            );
        }

        if (role == "mode") {
            continue;
        }

        if (
            role != "sample"
            && !mode.barcodes.contains(role)
            && !(role.starts_with("sample.") && mode.tier_annotations.contains(role.substr(7)))
        ) {

            throw std::invalid_argument(
                "Unknown partition role: " + role
            );
        }

        if (!allowed.insert(role).second) {

            throw std::invalid_argument(
                "Partition role conflicts with "
                "reserved filename placeholder: "
                + role
            );
        }
    }

    filename_template_.emplace(

        output.at("filename_template")
            .get<std::string>(),

        allowed
    );

    if (
        format_ == OutputFormat::Fastq
        && layout_ == OutputLayout::PairedEnd
        && !filename_template_->contains("read")
    ) {

        throw std::invalid_argument(
            "Paired FASTQ output requires "
            "{read} in filename template"
        );
    }

    if (!filename_template_->contains("extension")) {

        throw std::invalid_argument(
            "Filename template requires {extension}"
        );
    }
}


PartitionDestination PartitionRouter::route(
    const AssembledOutput& assembled
) const
{
    if (assembled.mode != mode_) {

        throw std::invalid_argument(
            "Output mode does not match partition router"
        );
    }

    if (
        assembled.partition_key.size()
            != partition_roles_.size()
        || assembled.partition_values.size()
            != partition_roles_.size()
    ) {

        throw std::invalid_argument(
            "Unexpected partition key structure"
        );
    }

    if (
        assembled.bundle.second.has_value()
        != (layout_ == OutputLayout::PairedEnd)
    ) {

        throw std::invalid_argument(
            "Output bundle layout mismatch"
        );
    }

    PartitionDestination result;

    // Always scope logical partitions by mode,
    // even when mode is omitted from filenames.

    result.identity = {mode_};

    result.identity.insert(
        result.identity.end(),
        assembled.partition_key.begin(),
        assembled.partition_key.end()
    );

    result.mode = mode_;

    result.format = format_;

    result.layout = layout_;

    std::vector<std::string> values;

    std::map<std::string, std::string>
        template_values = {

            {"run", run_},

            {"mode", mode_}
        };

    for (const auto& role : partition_roles_) {

        const auto& value =
            assembled.partition_values.at(role);

        if (
            role == "mode"
            && value != mode_
        ) {

            throw std::invalid_argument(
                "Inconsistent partition mode"
            );
        }

        values.push_back(value);

        template_values[role] = value;
    }

    template_values["partition"] =
        values.empty()
        ? "all"
        : join_output_values(
            values,
            partition_separator_
        );

    std::string extension;

    switch (format_) {

        case OutputFormat::Fastq:

            extension =
                gzip_ ? "fastq.gz" : "fastq";

            break;

        case OutputFormat::Bam:

            extension = "bam";

            break;

        case OutputFormat::Cram:

            extension = "cram";

            break;
    }

    template_values["extension"] = extension;

    const auto add_file =
        [&](const std::string& read) {

        template_values["read"] = read;

        const auto filename =
            filename_template_->render(
                template_values
            );

        if (!safe_filename(filename)) {

            throw std::invalid_argument(
                "Unsafe output filename: " + filename
            );
        }

        const auto path =
            directory_ / filename;

        if (
            std::find(
                result.files.begin(),
                result.files.end(),
                path
            ) != result.files.end()
        ) {

            throw std::invalid_argument(
                "Output filename collision within partition"
            );
        }

        result.files.push_back(path);
    };

    if (format_ == OutputFormat::Fastq) {

        add_file("R1");

        if (layout_ == OutputLayout::PairedEnd) {

            add_file("R2");
        }

    } else {

        add_file(
            layout_ == OutputLayout::PairedEnd
            ? "paired"
            : "R1"
        );
    }

    return result;
}


OutputFormat PartitionRouter::format()
    const noexcept
{
    return format_;
}


OutputLayout PartitionRouter::layout()
    const noexcept
{
    return layout_;
}


void PartitionRegistry::register_destination(
    const PartitionDestination& destination
)
{
    if (
        destination.identity.empty()
        || destination.files.empty()
    ) {

        throw std::invalid_argument(
            "Empty partition destination"
        );
    }

    const auto existing =
        destinations_.find(
            destination.identity
        );

    if (existing != destinations_.end()) {

        const auto& previous =
            existing->second;

        if (
            previous.files != destination.files
            || previous.mode != destination.mode
            || previous.format != destination.format
            || previous.layout != destination.layout
        ) {

            throw std::invalid_argument(
                "Partition identity maps to "
                "inconsistent output destinations"
            );
        }

        return;
    }

    // Validate every path before mutating registry state.

    std::set<std::filesystem::path> unique_files;

    for (const auto& path : destination.files) {

        if (!unique_files.insert(path).second) {

            throw std::invalid_argument(
                "Duplicate path within destination"
            );
        }

        const auto owner = file_owners_.find(path);

        if (owner != file_owners_.end()) {

            throw std::invalid_argument(
                "Output filename already owned "
                "by a different partition: "
                + path.string()
            );
        }
    }

    destinations_.emplace(
        destination.identity,
        destination
    );

    for (const auto& path : destination.files) {

        file_owners_.emplace(
            path,
            destination.identity
        );
    }
}


std::size_t PartitionRegistry::partition_count()
    const noexcept
{
    return destinations_.size();
}


std::size_t PartitionRegistry::file_count()
    const noexcept
{
    return file_owners_.size();
}


const std::map<
    PartitionIdentity,
    PartitionDestination
>& PartitionRegistry::destinations()
    const noexcept
{
    return destinations_;
}

} // namespace unidex
