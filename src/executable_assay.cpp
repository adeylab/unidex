#include "unidex/profiling.hpp"
#include "unidex/executable_assay.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

const ReadComponent& find_definition(
    const CompiledStream& stream,
    const std::string& id
)
{
    for (
        const auto& component
        : stream.parser->components()
    ) {

        if (component.id == id) {

            return component;
        }
    }

    throw std::invalid_argument(
        "Unknown component: "
        + stream.name + "." + id
    );
}


const CompiledStream& find_stream(
    const CompiledAssayDefinition& definition,
    const std::string& name
)
{
    for (const auto& stream : definition.streams) {

        if (stream.name == name) {

            return stream;
        }
    }

    throw std::invalid_argument(
        "Unknown compiled stream: " + name
    );
}


const ParsedComponent& find_parsed_component(
    const ReadParseResult& result,
    const std::string& id
)
{
    for (const auto& component : result.components) {

        if (component.id == id) {

            return component;
        }
    }

    throw std::logic_error(
        "Assigned architecture lacks component: "
        + id
    );
}


AssayStatus translate_parse_status(
    ReadParseStatus status
)
{
    switch (status) {

        case ReadParseStatus::Assigned:

            return AssayStatus::Assigned;

        case ReadParseStatus::NoValidArchitecture:

            return AssayStatus::InvalidArchitecture;

        case ReadParseStatus::AmbiguousBarcode:

            return AssayStatus::AmbiguousBarcode;

        case ReadParseStatus::AmbiguousBoundary:

            return AssayStatus::AmbiguousBoundary;

        case ReadParseStatus::ComplexityLimit:

            return AssayStatus::ComplexityLimit;
    }

    throw std::logic_error(
        "Unknown read parse status"
    );
}


void validate_definition(
    const CompiledAssayDefinition& definition
)
{
    if (
        definition.name.empty()
        || definition.streams.empty()
        || definition.output_reads.empty()
    ) {

        throw std::invalid_argument(
            "Incomplete executable assay definition"
        );
    }

    std::set<std::string> streams;

    std::set<std::string> roles;

    std::set<std::string> outputs;

    std::set<
        std::pair<std::string, std::string>
    > bound_components;

    for (const auto& stream : definition.streams) {

        if (
            stream.name.empty()
            || !stream.parser
            || !streams.insert(stream.name).second
        ) {

            throw std::invalid_argument(
                "Invalid or duplicate compiled stream"
            );
        }
    }

    for (
        const auto& binding
        : definition.barcode_bindings
    ) {

        if (
            binding.role.empty()
            || !roles.insert(binding.role).second
        ) {

            throw std::invalid_argument(
                "Invalid or duplicate barcode role"
            );
        }

        const auto& stream =
            find_stream(
                definition,
                binding.stream
            );

        const auto& component =
            find_definition(
                stream,
                binding.component
            );

        if (
            component.type
                != ReadComponentType::Barcode
            || !component.barcode_matcher
        ) {

            throw std::invalid_argument(
                "Barcode binding references "
                "a non-barcode component"
            );
        }

        if (
            !bound_components.emplace(
                binding.stream,
                binding.component
            ).second
        ) {

            throw std::invalid_argument(
                "Duplicate barcode component binding"
            );
        }
    }

    // Every sequence barcode component must
    // have an explicit role binding.

    for (const auto& stream : definition.streams) {

        for (
            const auto& component
            : stream.parser->components()
        ) {

            if (
                component.type
                    == ReadComponentType::Barcode
                && !bound_components.contains({
                    stream.name,
                    component.id
                })
            ) {

                throw std::invalid_argument(
                    "Unbound barcode component: "
                    + stream.name
                    + "."
                    + component.id
                );
            }
        }
    }

    for (
        const auto& binding
        : definition.metadata_barcodes
    ) {

        if (
            binding.role.empty()
            || !roles.insert(binding.role).second
        ) {

            throw std::invalid_argument(
                "Invalid or duplicate metadata role"
            );
        }

        (void) find_stream(
            definition,
            binding.stream
        );

        if (binding.tag != "RG") {

            throw std::invalid_argument(
                "Unsupported metadata barcode tag: "
                + binding.tag
            );
        }

        if (binding.allowed_values.contains("")) {

            throw std::invalid_argument(
                "Empty allowed metadata value"
            );
        }
    }

    for (
        const auto& output
        : definition.output_reads
    ) {

        if (
            output.name.empty()
            || !output.trimmer
            || !outputs.insert(output.name).second
        ) {

            throw std::invalid_argument(
                "Invalid or duplicate output read"
            );
        }

        const auto& stream =
            find_stream(
                definition,
                output.stream
            );

        const auto& component =
            find_definition(
                stream,
                output.component
            );

        if (
            component.type
            != ReadComponentType::Insert
        ) {

            throw std::invalid_argument(
                "Initial executable assay supports "
                "insert-based output reads only"
            );
        }

        if (
            component.equivalence
                != ComponentEquivalence::Automatic
            && component.equivalence
                != ComponentEquivalence::ObservedInterval
        ) {

            throw std::invalid_argument(
                "Output insert requires interval "
                "equivalence checking"
            );
        }
    }
}


} // anonymous namespace


ExecutableAssay::ExecutableAssay(
    CompiledAssayDefinition definition
)
    : definition_(std::move(definition))
{
    validate_definition(definition_);
}


template <typename RecordLookup>
AssayResult ExecutableAssay::process_impl(
    std::uint64_t ordinal,
    const std::string& identity,
    const RecordLookup& lookup
) const
{
    UNIDEX_PROFILE_SCOPE(AssayTotal);

    AssayResult result;

    result.ordinal = ordinal;

    result.identity = identity;

    // 1. Check all required physical streams.

    for (const auto& stream : definition_.streams) {

        if (!lookup(stream.name)) {

            result.status =
                AssayStatus::MissingStream;

            result.failed_stream =
                stream.name;

            return result;
        }
    }

    // 2. Validate metadata-based barcode roles.

    std::map<std::string, AssignedBarcode>
        assignments;

    for (
        const auto& binding
        : definition_.metadata_barcodes
    ) {

        const auto& record =
            *lookup(binding.stream);

        const auto& value =
            record.read_group;

        if (!value || value->empty()) {

            result.status =
                AssayStatus::MissingMetadata;

            result.failed_stream =
                binding.stream;

            result.failed_component =
                binding.role;

            return result;
        }

        if (
            !binding.allowed_values.empty()
            && !binding.allowed_values.contains(*value)
        ) {

            result.status =
                AssayStatus::UnrecognizedMetadata;

            result.failed_stream =
                binding.stream;

            result.failed_component =
                binding.role;

            return result;
        }

        AssignedBarcode assignment;

        assignment.role = binding.role;

        assignment.stream = binding.stream;

        assignment.observed_sequence = *value;

        assignment.matching_sequence = *value;

        assignment.metadata = true;

        assignments.emplace(
            binding.role,
            std::move(assignment)
        );
    }

    // 3. Parse the complete required architecture
    // independently for every configured stream.

    for (const auto& stream : definition_.streams) {

        const auto& record =
            *lookup(stream.name);

        auto parsed =
            stream.parser->parse(
                record.sequence
            );

        const auto status =
            parsed.status;

        const auto failed_component =
            parsed.failed_component;

        result.stream_results.emplace(
            stream.name,
            std::move(parsed)
        );

        if (status != ReadParseStatus::Assigned) {

            result.status =
                translate_parse_status(status);

            result.failed_stream =
                stream.name;

            result.failed_component =
                failed_component.value_or("");

            return result;
        }
    }

    // 4. Materialize the recognized barcode roles.

    for (
        const auto& binding
        : definition_.barcode_bindings
    ) {

        const auto& parsed =
            result.stream_results.at(
                binding.stream
            );

        const auto& component =
            find_parsed_component(
                parsed,
                binding.component
            );

        const auto& stream =
            find_stream(
                definition_,
                binding.stream
            );

        const auto& definition =
            find_definition(
                stream,
                binding.component
            );

        const auto& record =
            *lookup(binding.stream);

        if (
            !component.barcode
            || !component.barcode->assigned()
            || !component.barcode->barcode_index
        ) {

            throw std::logic_error(
                "Assigned architecture contains "
                "an unassigned barcode"
            );
        }

        AssignedBarcode assignment;

        assignment.role =
            binding.role;

        assignment.stream =
            binding.stream;

        assignment.observed_sequence =
            record.sequence.substr(
                component.begin,
                component.length()
            );

        assignment.barcode_index =
            component.barcode->barcode_index;

        assignment.matching_sequence =
            definition.barcode_matcher->sequence(
                *assignment.barcode_index
            );

        assignment.distance =
            *component.barcode->distance;

        assignments.emplace(
            binding.role,
            std::move(assignment)
        );
    }

    // 5. Trim and extract all configured output reads.
    //
    // Keep output local until every required
    // output read has passed.

    std::map<std::string, SequencingRecord>
        retained_reads;

    for (
        const auto& output
        : definition_.output_reads
    ) {

        const auto& record =
            *lookup(output.stream);

        const auto& parsed =
            result.stream_results.at(output.stream);

        const auto& component =
            find_parsed_component(
                parsed,
                output.component
            );

        auto trimmed =
            output.trimmer->trim(
                record,
                {
                    component.begin,
                    component.end
                }
            );

        result.trim_results.emplace(
            output.name,
            trimmed
        );

        if (!trimmed.passed()) {

            result.status =
                AssayStatus::TrimmingFailed;

            result.failed_stream =
                output.stream;

            result.failed_component =
                output.component;

            return result;
        }

        retained_reads.emplace(
            output.name,
            extract_trimmed_record(
                record,
                trimmed
            )
        );
    }

    // 6. Publish successful biological assignment
    // only after every required operation passes.

    result.barcodes =
        std::move(assignments);

    result.output_reads =
        std::move(retained_reads);

    result.status =
        AssayStatus::Assigned;

    return result;
}


AssayResult ExecutableAssay::process(
    const SequencingBundle& bundle
) const
{
    const auto lookup = [&bundle](
        const std::string& name
    ) -> const SequencingRecord* {

        const auto found = bundle.streams.find(name);

        return found == bundle.streams.end()
            ? nullptr
            : &found->second;
    };

    return process_impl(
        bundle.ordinal,
        bundle.identity,
        lookup
    );
}


AssayResult ExecutableAssay::process(
    const SequencingBundleView& bundle
) const
{
    const auto lookup = [&bundle](
        const std::string& name
    ) -> const SequencingRecord* {

        return bundle.find(name);
    };

    return process_impl(
        bundle.global_ordinal().value_or(
            bundle.group_ordinal()
        ),
        bundle.identity(),
        lookup
    );
}


const CompiledAssayDefinition&
ExecutableAssay::definition() const noexcept
{
    return definition_;
}


const char* assay_status_name(
    AssayStatus status
) noexcept
{
    switch (status) {

        case AssayStatus::Assigned:
            return "assigned";

        case AssayStatus::MissingStream:
            return "missing_stream";

        case AssayStatus::InvalidArchitecture:
            return "invalid_architecture";

        case AssayStatus::AmbiguousBarcode:
            return "ambiguous_barcode";

        case AssayStatus::AmbiguousBoundary:
            return "ambiguous_boundary";

        case AssayStatus::ComplexityLimit:
            return "complexity_limit";

        case AssayStatus::MissingMetadata:
            return "missing_metadata";

        case AssayStatus::UnrecognizedMetadata:
            return "unrecognized_metadata";

        case AssayStatus::TrimmingFailed:
            return "trimming_failed";
    }

    return "unknown";
}

} // namespace unidex
