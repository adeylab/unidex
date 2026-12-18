#include "unidex/output_assembler.hpp"
#include "unidex/tier_output_annotations.hpp"

#include <algorithm>
#include <set>
#include <stdexcept>
#include <utility>

namespace unidex {

namespace {

using Json = nlohmann::json;

void require_unique(
    const std::vector<std::string>& values,
    const std::string& context
)
{
    const std::set<std::string> unique(
        values.begin(), values.end()
    );

    if (unique.size() != values.size()) {
        throw std::invalid_argument(
            "Duplicate values in " + context
        );
    }
}

bool valid_tag(const std::string& tag)
{
    const auto alpha = [](char c) {
        return
            (c >= 'A' && c <= 'Z')
            || (c >= 'a' && c <= 'z');
    };

    return tag.size() == 2
        && alpha(tag[0])
        && (
            alpha(tag[1])
            || (tag[1] >= '0' && tag[1] <= '9')
        );
}

std::string name_pattern(
    const Json& names
)
{
    const auto style = names.value(
        "style", std::string("legacy")
    );

    if (style == "custom") {
        return names.at("template")
            .get<std::string>();
    }

    if (style != "legacy") {
        throw std::invalid_argument(
            "Unsupported read naming style: " + style
        );
    }

    const auto separator = names.value(
        "metadata_separator",
        std::string(":")
    );

    return "{barcodes}"
        + separator
        + "{counter}";
}

} // anonymous namespace


OutputAssembler::OutputAssembler(
    const std::string& run,
    const ResolvedMode& mode
)
    : run_(run),
      mode_(mode.name),
      resolver_(mode),
      annotation_(mode),
      tier_annotations_(mode.tier_annotations)
{
    const auto& config = mode.configuration;

    const auto& names = config.at("read_names");

    const auto& output = config.at("output");
    retain_input_tags_ = parse_alignment_tag_retention(output);

    auto tier_output = compile_tier_output_annotations(mode);
    annotation_roles_ = std::move(tier_output.roles);
    annotation_separator_ = std::move(tier_output.separator);

    const auto& reads = config.at("output_reads");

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
            "Output assembler requires R1 or R1/R2"
        );
    }


    barcode_order_ = names.value(
        "barcode_order",
        std::vector<std::string>{}
    );

    if (barcode_order_.empty()) {
        throw std::invalid_argument(
            "Explicit barcode_order is required"
        );
    }

    require_unique(
        barcode_order_,
        "read_names.barcode_order"
    );

    for (const auto& role : barcode_order_) {

        if (!resolver_.has_role(role)) {
            throw std::invalid_argument(
                "Unknown naming barcode: " + role
            );
        }
    }

    // Map iteration establishes a stable order
    // for all corrected molecular identities.

    for (const auto& [role, definition] : mode.barcodes) {

        (void)definition;

        identity_roles_.push_back(role);
    }

    barcode_separator_ = names.value(
        "barcode_separator",
        std::string("")
    );

    counter_scope_ = parse_counter_scope(
        names.value(
            "counter_scope",
            std::string("mode")
        )
    );

    if (
        names.contains("metadata_order")
        && !names.at("metadata_order").empty()
    ) {

        throw std::invalid_argument(
            "Read-name metadata_order is not supported yet"
        );
    }

    name_template_.emplace(

        name_pattern(names),

        std::set<std::string>{
            "barcodes",
            "counter",
            "original_name",
            "mode",
            "run",
            "sample"
        }
    );

    if (!name_template_->contains("counter")) {
        throw std::invalid_argument(
            "Read name must include {counter}"
        );
    }

    if (
        names.value("preserve_original_name", false)
        && !name_template_->contains("original_name")
    ) {

        throw std::invalid_argument(
            "Original name preservation requires "
            "{original_name} in the template"
        );
    }

    if (
        counter_scope_ ==
            CounterScope::BarcodeCombination
    ) {

        if (!name_template_->contains("barcodes")) {

            throw std::invalid_argument(
                "Combination counters require "
                "{barcodes} in read names"
            );
        }

        if (
            std::set<std::string>(
                barcode_order_.begin(),
                barcode_order_.end()
            )
            !=
            std::set<std::string>(
                identity_roles_.begin(),
                identity_roles_.end()
            )
        ) {

            throw std::invalid_argument(
                "Combination counters require all "
                "molecular roles in read names"
            );
        }
    }

    partition_roles_ = output.value(
        "partition_by",
        std::vector<std::string>{"mode"}
    );

    require_unique(
        partition_roles_,
        "output.partition_by"
    );

    for (const auto& role : partition_roles_) {

        if (role.starts_with("sample.") && tier_annotations_.contains(role.substr(7))) {
            continue;
        }
        if (role == "sample") {

            if (!annotation_.enabled()) {
                throw std::invalid_argument(
                    "Sample partitioning requires annotations"
                );
            }

            continue;
        }

        if (
            role != "mode"
            && !resolver_.has_role(role)
        ) {

            throw std::invalid_argument(
                "Unsupported partition role: " + role
            );
        }

        if (
            role != "mode"
            && resolver_.default_representation(role)
                == BarcodeRepresentation::ObservedSequence
        ) {

            throw std::invalid_argument(
                "Observed barcode sequences cannot "
                "define output partitions"
            );
        }
    }

    const auto bindings = output.value(
        "alignment_tags",
        Json::object()
    );

    for (const auto& [tag, definition] : bindings.items()) {

        if (!valid_tag(tag)) {
            throw std::invalid_argument(
                "Invalid alignment tag: " + tag
            );
        }

        TagBinding binding;

        binding.tag = tag;

        const auto source =
            definition.at("source")
                .get<std::string>();

        if (source == "constant") {

            binding.source = TagSource::Constant;

            binding.constant =
                definition.at("value")
                    .get<std::string>();

        } else if (
            source == "sample"
            || source == "annotation"
        ) {

            if (
                !annotation_.enabled()
                || tag == "RG"
            ) {
                throw std::invalid_argument(
                    "Sample tag requires annotations "
                    "and cannot use RG"
                );
            }

            binding.source = TagSource::Sample;

        } else if (source.starts_with("sample.")) {
            binding.source = TagSource::TierSample;
            binding.tier_role = source.substr(7);

        } else if (source == "barcode") {

            binding.source = TagSource::Barcode;

            binding.roles = {
                definition.at("id")
                    .get<std::string>()
            };

        } else if (source == "barcode_combination") {

            binding.source =
                TagSource::BarcodeCombination;

            binding.roles =
                definition.at("barcodes")
                    .get<std::vector<std::string>>();

            if (binding.roles.empty()) {
                throw std::invalid_argument(
                    "Empty barcode combination tag"
                );
            }

            require_unique(
                binding.roles,
                "alignment tag " + tag
            );

            binding.separator = definition.value(
                "separator",
                barcode_separator_
            );

        } else {

            throw std::invalid_argument(
                "Unsupported alignment tag source: "
                + source
            );
        }

        if (definition.contains("representation")) {

            binding.representation =
                parse_barcode_representation(
                    definition.at("representation")
                        .get<std::string>()
                );
        }

        for (const auto& role : binding.roles) {

            if (!resolver_.has_role(role)) {
                throw std::invalid_argument(
                    "Unknown tag barcode role: "
                    + role
                );
            }

            const auto representation =
                binding.representation.value_or(
                    resolver_.default_representation(
                        role
                    )
                );

            resolver_.validate_representation(
                role,
                representation
            );

            if (
                tag == "RG"
                && representation ==
                    BarcodeRepresentation::ObservedSequence
            ) {

                throw std::invalid_argument(
                    "RG cannot depend on observed errors"
                );
            }
        }

        tags_.push_back(std::move(binding));
    }
}


std::string OutputAssembler::render_tag(
    const TagBinding& binding,
    const AssayResult& result
) const
{
    if (binding.source == TagSource::Constant) {
        return binding.constant;
    }

    std::vector<std::string> values;

    values.reserve(binding.roles.size());

    for (const auto& role : binding.roles) {

        const auto& barcode =
            result.barcode_at(role);

        const auto representation =
            binding.representation.value_or(
                resolver_.default_representation(role)
            );

        values.push_back(
            resolver_.represent(
                barcode,
                representation
            )
        );
    }

    return join_output_values(
        values,
        binding.separator
    );
}


PreparedOutput OutputAssembler::prepare(const AssayResult& result) const
{
    return prepare_impl(result, nullptr);
}

PreparedOutput OutputAssembler::prepare_moving_reads(AssayResult& result) const
{
    return prepare_impl(result, &result);
}

bool OutputAssembler::stable_barcode_metadata() const
{
    for (const auto& role : identity_roles_)
        if (resolver_.default_representation(role) == BarcodeRepresentation::ObservedSequence)
            return false;
    for (const auto& tag : tags_)
        if (tag.representation == BarcodeRepresentation::ObservedSequence)
            return false;
    return true;
}

PreparedOutput OutputAssembler::prepare_metadata(const AssayResult& result) const
{
    if (!stable_barcode_metadata())
        throw std::logic_error("Observed barcode representation is not a stable output plan");
    return prepare_impl(result, nullptr, true);
}

PreparedOutput OutputAssembler::prepare_impl(
    const AssayResult& result, AssayResult* movable, bool metadata_only
) const
{
    if (!result.assigned()) {
        throw std::invalid_argument(
            "Cannot assemble unassigned result"
        );
    }

    const auto expected_reads =
        layout_ == OutputLayout::PairedEnd
        ? std::size_t{2}
        : std::size_t{1};

    if (
        result.output_read_count()
        != expected_reads
    ) {

        throw std::invalid_argument(
            "Unexpected output read count"
        );
    }

    PreparedOutput prepared;

    auto& assembled = prepared.assembled;

    if (!metadata_only) prepared.original_name = result.identity;

    assembled.mode = mode_;

    assembled.sample = annotation_.assign(result);
    for (const auto& [role, lookup] : tier_annotations_) {
        std::string sample = "unassigned";
        const auto* barcode = result.find_barcode(role);
        if (barcode) {
            const auto found = lookup.find(resolver_.identity(*barcode));
            if (found != lookup.end()) sample = found->second;
        }
        assembled.tier_samples.emplace(role, std::move(sample));
    }

    assembled.barcode_identity =
        barcode_combination_key(
            result,
            resolver_,
            identity_roles_
        );

    prepared.formatted_barcodes =
        format_barcode_combination(
            result,
            resolver_,
            barcode_order_,
            barcode_separator_
        );

    prepared.counter_key =
        OutputCounterManager::make_key(
            counter_scope_,
            mode_,
            assembled.barcode_identity
        );

    for (const auto& role : partition_roles_) {

        if (role == "mode") {

            assembled.partition_key.push_back(
                mode_
            );

            assembled.partition_values.emplace(
                role, mode_
            );

        } else if (role == "sample") {

            assembled.partition_key.push_back(
                assembled.sample
            );

            assembled.partition_values.emplace(
                role, assembled.sample
            );

        } else if (role.starts_with("sample.") && tier_annotations_.contains(role.substr(7))) {
            const auto& sample = assembled.tier_samples.at(role.substr(7));
            assembled.partition_key.push_back(sample);
            assembled.partition_values.emplace(role, sample);
        } else {

            const auto& barcode =
                result.barcode_at(role);

            assembled.partition_key.push_back(
                resolver_.identity(barcode)
            );

            assembled.partition_values.emplace(
                role,
                resolver_.represent(barcode)
            );
        }
    }

    std::optional<std::string> read_group;

    std::map<std::string, std::string> tags;

    for (const auto& binding : tags_) {

        auto value =
            binding.source == TagSource::Sample
            ? assembled.sample
            : binding.source == TagSource::TierSample
                ? assembled.tier_samples.at(binding.tier_role)
                : render_tag(binding, result);

        if (binding.tag == "RG") {

            if (value.empty()) {
                throw std::invalid_argument(
                    "Empty output read group"
                );
            }

            read_group = std::move(value);

        } else {

            tags.emplace(
                binding.tag,
                std::move(value)
            );
        }
    }

    const auto make_record =
        [&](const std::string& read,
            OutputMate mate) {

        const auto& retained =
            result.output_read_at(read);

        OutputRecord record;


        if (metadata_only) {
            // Read presence/layout is still validated. Sequence, quality,
            // and dynamic read names are validated on every emitted record.
        } else if (movable) {
            auto& source = movable->output_read_at(read);
            record.sequence = std::move(source.sequence);
            record.qualities = std::move(source.qualities);
        } else {
            record.sequence = retained.sequence;
            record.qualities = retained.qualities;
        }

        record.mate = mate;

        record.read_group = read_group;

        record.string_tags = tags;

        if (retain_input_tags_.enabled() && !metadata_only) {
            if (!record.read_group && retain_input_tags_.includes("RG"))
                record.read_group = retained.read_group;
            if (retained.inherited_tags) {
                InheritedAlignmentTags selected;
                for (const auto& tag : *retained.inherited_tags)
                    if (retain_input_tags_.includes(tag.name)
                        && !tags.contains(tag.name))
                        selected.push_back(tag);
                if (!selected.empty())
                    record.inherited_tags = std::make_shared<const InheritedAlignmentTags>(
                        std::move(selected));
            }
        }


        return record;
    };

    if (layout_ == OutputLayout::PairedEnd) {

        assembled.bundle.first =
            make_record(
                "R1",
                OutputMate::First
            );

        assembled.bundle.second =
            make_record(
                "R2",
                OutputMate::Second
            );

    } else {

        assembled.bundle.first =
            make_record(
                "R1",
                OutputMate::Single
            );
    }

    return prepared;
}


std::string OutputAssembler::render_output_name(const PreparedOutput& prepared,
    std::uint64_t counter, std::string_view original_name) const
{
    if (!counter) throw std::invalid_argument("Output counter must be one-based");
    const auto& assembled=prepared.assembled;
    const auto counter_text = std::to_string(counter);
    auto name = name_template_->render_lookup(
        [&](std::string_view key) -> std::string_view {
            if (key == "barcodes") return prepared.formatted_barcodes;
            if (key == "counter") return counter_text;
            if (key == "original_name") return original_name;
            if (key == "mode") return mode_;
            if (key == "run") return run_;
            if (key == "sample") return assembled.sample;
            throw std::logic_error("Unknown compiled output name placeholder");
        });

    for (const auto& role : annotation_roles_) {
        name += annotation_separator_;
        name += assembled.tier_samples.at(role);
    }

    return name;
}

AssembledOutput OutputAssembler::finalize(
    PreparedOutput prepared,
    std::uint64_t counter
) const
{
    if (!counter) {
        throw std::invalid_argument(
            "Output counter must be one-based"
        );
    }

    auto& assembled = prepared.assembled;

    if (assembled.mode != mode_) {
        throw std::invalid_argument(
            "Prepared output belongs to a different mode"
        );
    }

    const bool paired =
        layout_ == OutputLayout::PairedEnd;

    if (
        assembled.bundle.second.has_value()
        != paired
    ) {
        throw std::invalid_argument(
            "Prepared output layout mismatch"
        );
    }

    assembled.counter = counter;

    auto name = render_output_name(prepared, counter, prepared.original_name);

    assembled.bundle.first.name = name;

    validate_output_record(
        assembled.bundle.first
    );

    if (assembled.bundle.second) {

        assembled.bundle.second->name =
            std::move(name);

        validate_output_record(
            *assembled.bundle.second
        );
    }

    return std::move(assembled);
}


AssembledOutput OutputAssembler::assemble(
    const AssayResult& result,
    OutputCounterManager& counters
) const
{
    auto prepared = prepare(result);

    const auto counter =
        counters.peek_next(
            prepared.counter_key
        );

    auto key =
        std::move(prepared.counter_key);

    auto assembled =
        finalize(
            std::move(prepared),
            counter
        );

    // Preserve original behavior: consume a counter
    // only after successful output validation.

    if (counters.next(key) != counter) {

        throw std::logic_error(
            "Output counter changed unexpectedly"
        );
    }

    return assembled;
}


OutputLayout OutputAssembler::layout()
    const noexcept
{
    return layout_;
}


const std::vector<std::string>&
OutputAssembler::barcode_order()
    const noexcept
{
    return barcode_order_;
}


const std::vector<std::string>&
OutputAssembler::partition_roles()
    const noexcept
{
    return partition_roles_;
}

} // namespace unidex
