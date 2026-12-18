#include "unidex/output_compiler.hpp"

#include <stdexcept>
#include <vector>

namespace unidex {

namespace {

using Json = nlohmann::json;

std::set<std::string> enumerate_role(
    const ResolvedMode& mode,
    const BarcodeRepresentationResolver& resolver,
    const OutputCompilerOptions& options,
    const std::string& name,
    BarcodeRepresentation representation
)
{
    resolver.validate_representation(
        name, representation
    );

    if (
        representation ==
        BarcodeRepresentation::ObservedSequence
    ) {

        throw std::invalid_argument(
            "Cannot enumerate observed barcode values"
        );
    }

    const auto& role =
        mode.barcodes.at(name);

    std::set<std::string> values;

    if (role.source_type != "sequence") {

        const auto it =
            options.metadata_values.find(name);

        if (
            it == options.metadata_values.end()
            || it->second.empty()
        ) {

            throw std::invalid_argument(
                "Missing metadata values for RG role: "
                + name
            );
        }

        for (const auto& value : it->second) {

            AssignedBarcode assigned;

            assigned.role = name;

            assigned.metadata = true;

            assigned.matching_sequence = value;

            assigned.observed_sequence = value;

            values.insert(
                resolver.represent(
                    assigned, representation
                )
            );
        }

    } else {

        if (!role.whitelist) {

            throw std::invalid_argument(
                "Missing whitelist for RG role: "
                + name
            );
        }

        for (
            const auto& entry :
            role.whitelist->entries
        ) {

            AssignedBarcode assigned;

            assigned.role = name;

            assigned.matching_sequence =
                entry.matching_sequence;

            values.insert(
                resolver.represent(
                    assigned, representation
                )
            );
        }
    }

    return values;
}

void validate_header_value(
    const std::string& value
)
{
    if (value.empty()) {

        throw std::invalid_argument(
            "Empty RG header value"
        );
    }

    for (unsigned char c : value) {

        if (c <= 32 || c >= 127) {

            throw std::invalid_argument(
                "Unsafe RG header value: " + value
            );
        }
    }
}

std::map<std::string, std::string>
compile_read_groups(
    const ResolvedMode& mode,
    const OutputCompilerOptions& options
)
{
    const auto& config = mode.configuration;

    const auto tags =
        config.at("output").value(
            "alignment_tags",
            Json::object()
        );

    std::map<std::string, std::string> groups;

    if (!tags.contains("RG")) {
        if (parse_alignment_tag_retention(config.at("output")).includes("RG")) {
            if (options.input_read_groups.size() > options.maximum_read_groups)
                throw std::invalid_argument("Too many inherited input read groups");
            for (const auto& rg : options.input_read_groups) {
                validate_header_value(rg);
                groups.emplace(rg, rg);
            }
        }
        return groups;
    }

    const auto& binding = tags.at("RG");

    const auto source =
        binding.at("source").get<std::string>();

    if (source == "constant") {

        const auto value =
            binding.at("value")
                .get<std::string>();

        validate_header_value(value);

        groups.emplace(value, value);

        return groups;
    }

    std::vector<std::string> roles;

    if (source == "barcode") {

        roles.push_back(
            binding.at("id").get<std::string>()
        );

    } else if (
        source == "barcode_combination"
    ) {

        roles = binding.at("barcodes")
            .get<std::vector<std::string>>();

    } else {

        throw std::invalid_argument(
            "Unsupported RG source: " + source
        );
    }

    if (roles.empty()) {

        throw std::invalid_argument(
            "Empty RG barcode combination"
        );
    }

    BarcodeRepresentationResolver resolver(mode);

    const auto separator = binding.value(
        "separator",
        config.at("read_names").value(
            "barcode_separator",
            std::string("")
        )
    );

    std::vector<std::string> combinations = {""};

    bool first = true;

    for (const auto& role : roles) {

        const auto representation =
            binding.contains("representation")
            ? parse_barcode_representation(
                binding.at("representation")
                    .get<std::string>()
              )
            : resolver.default_representation(role);

        const auto values =
            enumerate_role(
                mode,
                resolver,
                options,
                role,
                representation
            );

        if (
            values.empty()
            || combinations.size() >
                options.maximum_read_groups
                / values.size()
        ) {

            throw std::runtime_error(
                "RG header exceeds configured limit"
            );
        }

        std::vector<std::string> expanded;

        expanded.reserve(
            combinations.size()
            * values.size()
        );

        for (const auto& prefix : combinations) {

            for (const auto& value : values) {

                expanded.push_back(

                    first
                    ? value
                    : prefix + separator + value
                );
            }
        }

        combinations = std::move(expanded);

        first = false;
    }

    for (const auto& value : combinations) {

        validate_header_value(value);

        if (
            !groups.emplace(value, value).second
        ) {

            throw std::invalid_argument(
                "Formatted RG combination collision: "
                + value
            );
        }
    }

    return groups;
}

} // anonymous namespace

UnifiedOutputOptions compile_output_options(
    const ResolvedMode& mode,
    const OutputCompilerOptions& options
)
{
    if (
        options.writer_threads < 1
        || !options.maximum_read_groups
    ) {

        throw std::invalid_argument(
            "Invalid output compiler limits"
        );
    }

    const auto& config = mode.configuration;

    const auto& output = config.at("output");

    // Reuse the assembler's configuration
    // and layout validation.
    OutputAssembler assembler(
        "output_compilation", mode
    );

    UnifiedOutputOptions result;

    result.layout = assembler.layout();

    const auto format =
        output.at("format").get<std::string>();

    if (format == "fastq") {

        result.format = OutputFormat::Fastq;

        const auto& settings =
            output.at("fastq");

        const auto compression =
            settings.value(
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

        result.fastq.compressed =
            compression != "none";

        result.fastq.bgzf =
            compression == "bgzf";

        result.fastq.compression_level =
            settings.value(
                "compression_level", 2
            );

        if (
            result.fastq.compression_level < 0
            || result.fastq.compression_level > 9
        ) {

            throw std::invalid_argument(
                "Current gzip writer supports "
                "compression levels 0 through 9"
            );
        }

        return result;
    }

    if (format == "bam") {

        result.format = OutputFormat::Bam;

        result.alignment.format =
            AlignmentOutputFormat::Bam;

    } else if (format == "cram") {

        result.format = OutputFormat::Cram;

        result.alignment.format =
            AlignmentOutputFormat::Cram;

        const auto& cram =
            output.at("cram");

        if (
            !cram.value("reference_free", true)
            || (
                cram.contains("reference")
                && !cram.at("reference").is_null()
            )
        ) {

            throw std::invalid_argument(
                "Only reference-free CRAM "
                "output is currently supported"
            );
        }

    } else {

        throw std::invalid_argument(
            "Unsupported physical output format"
        );
    }

    result.alignment.compression_level =
        output.at(format).value(
            "compression_level", 2
        );

    if (
        result.alignment.compression_level < 0
        || result.alignment.compression_level > 9
    ) {

        throw std::invalid_argument(
            "Invalid alignment compression level"
        );
    }

    result.alignment.threads =
        options.writer_threads;

    result.alignment.read_groups =
        compile_read_groups(mode, options);

    return result;
}

} // namespace unidex
