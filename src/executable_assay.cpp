#include "unidex/profiling.hpp"
#include "unidex/executable_assay.hpp"
#include "unidex/p08_transition_cache.hpp"

#include <algorithm>
#include <array>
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


// Compiled component ordinals are the normal execution path.
const ParsedComponent& indexed_parsed_component(
    const ReadParseResult& result,
    std::size_t ordinal,
    const std::string& expected_id
)
{
    if (ordinal < result.components.size()) {
        const auto& component = result.components[ordinal];
        if (component.id == expected_id)
            return component;
    }

    // Preserve the existing lookup and error semantics if a parser
    // implementation does not return components in compiled order.
    return find_parsed_component(result, expected_id);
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


 // Recycle the nodes for the fixed, compiled set of result fields. The
 // complete string keys are preserved; no hash-based identity shortcuts.
template<class Map, class Value>
typename Map::mapped_type& put_result(
    Map& target, Map* spare, const std::string& key, Value&& value)
{
    if (spare) {
        auto node = spare->extract(key);
        if (!node.empty()) {
            node.mapped() = std::forward<Value>(value);
            auto inserted = target.insert(std::move(node));
            if (!inserted.inserted)
                throw std::logic_error("Duplicate recycled assay field");
            return inserted.position->second;
        }
    }
    auto inserted = target.emplace(key, std::forward<Value>(value));
    if (!inserted.second) throw std::logic_error("Duplicate assay field");
    return inserted.first->second;
}

template<class Map>
void recycle_result_map(Map& spare, Map& active)
{
    spare.merge(active);
    if (!active.empty()) throw std::logic_error("Assay workspace field collision");
}

// Partially prepared assignments and reads must not be exposed on failure.
// Return their nodes to the workspace even on an early return.
template<class Map>
struct ReturnResultNodes {
    Map& active;
    Map* spare;
    ~ReturnResultNodes() {
        if (spare) spare->merge(active);
    }
};

} // anonymous namespace


ExecutableAssay::ExecutableAssay(
    CompiledAssayDefinition definition
)
    : definition_(std::move(definition))
{
    validate_definition(definition_);
    const auto stream_index = [&](const std::string& name) {
        const auto& stream = find_stream(definition_, name);
        return static_cast<std::size_t>(&stream - definition_.streams.data());
    };
    for (const auto& binding : definition_.metadata_barcodes)
        metadata_streams_.push_back(stream_index(binding.stream));
    for (const auto& binding : definition_.barcode_bindings) {
        const auto si = stream_index(binding.stream);
        barcode_streams_.push_back(si);
        const auto& stream = definition_.streams[si];
        const auto& component = find_definition(stream, binding.component);
        barcode_components_.push_back(static_cast<std::size_t>(
            &component - stream.parser->components().data()));
    }
    for (const auto& output : definition_.output_reads) {
        const auto si = stream_index(output.stream);
        output_streams_.push_back(si);
        const auto& stream = definition_.streams[si];
        const auto& component = find_definition(stream, output.component);
        output_components_.push_back(static_cast<std::size_t>(
            &component - stream.parser->components().data()));
    }
}


template <typename RecordLookup>
void ExecutableAssay::process_impl(
    std::uint64_t ordinal,
    const std::string& identity,
    const RecordLookup& lookup,
    AssayResult& result,
    AssayResult* spare,
    bool indexed
) const
{
    UNIDEX_PROFILE_SCOPE(AssayTotal);

    result.active_stream_results = 0;
    result.active_barcodes = 0;
    result.active_trims = 0;
    result.active_reads = 0;
    if (indexed) {
        const auto output_count = definition_.output_reads.size();
        if (result.indexed_trims.size() != output_count)
            result.indexed_trims.resize(output_count);
        if (result.indexed_reads.size() != output_count)
            result.indexed_reads.resize(output_count);
        const auto barcode_count = definition_.metadata_barcodes.size()
            + definition_.barcode_bindings.size();
        if (result.indexed_barcodes.size() != barcode_count)
            result.indexed_barcodes.resize(barcode_count);
        if (result.indexed_stream_results.size() != definition_.streams.size())
            result.indexed_stream_results.resize(definition_.streams.size());
    }
    if (spare) {
        // Also clear legacy nodes when switching a workspace to indexed mode.
        recycle_result_map(spare->stream_results, result.stream_results);
        recycle_result_map(spare->barcodes, result.barcodes);
        recycle_result_map(spare->trim_results, result.trim_results);
        recycle_result_map(spare->output_reads, result.output_reads);
    }
    result.status = AssayStatus::InvalidArchitecture;
    result.failed_stream.clear();
    result.failed_component.clear();
    result.ordinal = ordinal;

    result.identity = identity;

    // 1. Check all required physical streams.

    // Resolve each physical stream once; no per-binding name lookup.
    std::array<const SequencingRecord*, 8> inline_records{};
    std::vector<const SequencingRecord*> extra_records;

    std::array<const ReadParseResult*, 8> inline_parsed{};
    std::vector<const ReadParseResult*> extra_parsed;
    const auto count = definition_.streams.size();
    if (count > inline_records.size()) {
        extra_records.resize(count);
        extra_parsed.resize(count);
    }

    auto* records = count <= inline_records.size()
        ? inline_records.data() : extra_records.data();

    auto* parsed_streams = count <= inline_parsed.size()
        ? inline_parsed.data() : extra_parsed.data();
    for (std::size_t si=0; si<count; ++si) {
        const auto& stream=definition_.streams[si];
        records[si]=lookup(stream.name);
        if (!records[si]) {

            result.status =
                AssayStatus::MissingStream;

            result.failed_stream =
                stream.name;

            return;
        }
    }

    // 2. Validate metadata-based barcode roles.

    std::map<std::string, AssignedBarcode>
        assignments;
    ReturnResultNodes assignment_return{assignments, spare ? &spare->barcodes : nullptr};

    for (std::size_t bi=0; bi<definition_.metadata_barcodes.size(); ++bi) {
        const auto& binding=definition_.metadata_barcodes[bi];
        const auto& record = *records[metadata_streams_[bi]];

        const auto& value =
            record.read_group;

        if (!value || value->empty()) {

            result.status =
                AssayStatus::MissingMetadata;

            result.failed_stream =
                binding.stream;

            result.failed_component =
                binding.role;

            return;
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

            return;
        }

        AssignedBarcode temporary;
        auto& assignment = indexed ? result.indexed_barcodes[bi] : temporary;
        assignment.barcode_index.reset();
        assignment.distance = 0;

        assignment.role = binding.role;

        assignment.stream = binding.stream;

        assignment.observed_sequence = *value;

        assignment.matching_sequence = *value;

        assignment.metadata = true;

        if (!indexed)
            put_result(assignments, spare ? &spare->barcodes : nullptr,
                binding.role, std::move(assignment));
    }

    // 3. Parse the complete required architecture
    // independently for every configured stream.

    for (std::size_t si=0; si<count; ++si) {
        const auto& stream=definition_.streams[si];
        const auto& record = *records[si];

        const auto& parsed = [&]() -> const ReadParseResult& {
            if (indexed) {
                auto& slot = result.indexed_stream_results[si];
                if (slot.first != stream.name)
                    slot.first = stream.name;
                if (const auto* cached = p08memo::prefix(stream.parser, record.sequence))
                    slot.second = *cached;
                else
                    slot.second = stream.parser->parse(record.sequence);
                ++result.active_stream_results;
                return slot.second;
            }
            if (spare) {
                if (const auto* cached=p08memo::prefix(stream.parser,record.sequence))
                    return put_result(result.stream_results,&spare->stream_results,stream.name,*cached);
            }
            return put_result(result.stream_results,spare ? &spare->stream_results : nullptr,
                stream.name,stream.parser->parse(record.sequence));
        }();
        parsed_streams[si] = &parsed;

        const auto status=parsed.status;
        const auto& failed_component=parsed.failed_component;

        if (status != ReadParseStatus::Assigned) {

            result.status =
                translate_parse_status(status);

            result.failed_stream =
                stream.name;

            result.failed_component =
                failed_component.value_or("");

            return;
        }
    }

    // 4. Materialize the recognized barcode roles.

    for (std::size_t bi=0; bi<definition_.barcode_bindings.size(); ++bi) {
        const auto& binding=definition_.barcode_bindings[bi];

        const auto si=barcode_streams_[bi];

        const auto& parsed = *parsed_streams[si];

        const auto& component =
            indexed_parsed_component(
                parsed,
                barcode_components_[bi],
                binding.component
            );
        const auto& stream=definition_.streams[si];
        const auto& definition=stream.parser->components()[barcode_components_[bi]];
        const auto& record=*records[si];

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

        AssignedBarcode temporary;
        auto& assignment = indexed
            ? result.indexed_barcodes[definition_.metadata_barcodes.size() + bi]
            : temporary;
        assignment.metadata = false;

        assignment.role =
            binding.role;

        assignment.stream =
            binding.stream;

        assignment.observed_sequence.assign(
            record.sequence, component.begin, component.length());

        assignment.barcode_index =
            component.barcode->barcode_index;

        assignment.matching_sequence =
            definition.barcode_matcher->sequence(
                *assignment.barcode_index
            );

        assignment.distance =
            *component.barcode->distance;

        if (!indexed)
            put_result(assignments, spare ? &spare->barcodes : nullptr,
                binding.role, std::move(assignment));
    }

    // 5. Trim and extract all configured output reads.
    //
    // Keep output local until every required
    // output read has passed.

    std::map<std::string, SequencingRecord>
        retained_reads;
    ReturnResultNodes retained_return{retained_reads, spare ? &spare->output_reads : nullptr};

    for (std::size_t oi=0; oi<definition_.output_reads.size(); ++oi) {
        const auto& output=definition_.output_reads[oi];
        const auto& record=*records[output_streams_[oi]];

        const auto& parsed =
            *parsed_streams[output_streams_[oi]];

        const auto& component =
            indexed_parsed_component(
                parsed,
                output_components_[oi],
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

        const auto& saved_trim = [&]() -> const ReadTrimResult& {
            if (indexed) {
                auto& slot = result.indexed_trims[oi];
                slot.first = output.name;
                slot.second = std::move(trimmed);
                ++result.active_trims;
                return slot.second;
            }
            return put_result(result.trim_results,
                spare ? &spare->trim_results : nullptr, output.name, std::move(trimmed));
        }();

        if (!saved_trim.passed()) {

            result.status =
                AssayStatus::TrimmingFailed;

            result.failed_stream =
                output.stream;

            result.failed_component =
                output.component;

            return;
        }

        if (indexed) {
            auto& slot = result.indexed_reads[oi];
            slot.first = output.name;
            extract_trimmed_record_into(record, saved_trim, slot.second);
        } else {
            put_result(retained_reads, spare ? &spare->output_reads : nullptr,
                output.name, extract_trimmed_record(record, saved_trim));
        }
    }

    // 6. Publish successful biological assignment
    // only after every required operation passes.

    if (indexed)
        result.active_barcodes = result.indexed_barcodes.size();
    else
        result.barcodes.swap(assignments);
    if (indexed)
        result.active_reads = result.indexed_reads.size();
    else
        result.output_reads.swap(retained_reads);

    result.status =
        AssayStatus::Assigned;

    return;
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

    AssayResult result;
    process_impl(bundle.ordinal, bundle.identity, lookup, result, nullptr);
    return result;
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

    AssayResult result;
    process_impl(bundle.global_ordinal().value_or(bundle.group_ordinal()),
        bundle.identity(), lookup, result, nullptr);
    return result;
}


AssayResult& ExecutableAssay::process_reusable(
    const SequencingBundleView& bundle, AssayWorkspace& workspace
) const
{
    const auto lookup = [&bundle](const std::string& name) {
        return bundle.find(name);
    };
    p08memo::Scope memo_scope;
    process_impl(bundle.global_ordinal().value_or(bundle.group_ordinal()),
        bundle.identity(), lookup, workspace.result, &workspace.spare);
    return workspace.result;
}

AssayResult& ExecutableAssay::process_indexed(
    const SequencingBundleView& bundle, AssayWorkspace& workspace
) const
{
    const auto lookup = [&bundle](const std::string& name) {
        return bundle.find(name);
    };
    p08memo::Scope memo_scope;
    process_impl(bundle.global_ordinal().value_or(bundle.group_ordinal()),
        bundle.identity(), lookup, workspace.result, &workspace.spare, true);
    return workspace.result;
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
