#pragma once

#include "unidex/barcode_combination.hpp"
#include "unidex/alignment_tag_retention.hpp"
#include "unidex/sample_annotation.hpp"
#include "unidex/output_counter.hpp"
#include "unidex/output_template.hpp"
#include "unidex/unified_output_writer.hpp"

#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace unidex {

struct AssembledOutput {

    OutputBundle bundle;

    std::string sample;

    std::string mode;

    BarcodeCombinationKey barcode_identity;

    std::vector<std::string> partition_key;

    std::map<std::string, std::string>
        partition_values;

    std::uint64_t counter = 0;

    // One label per annotated molecular role; never a Cartesian expansion.
    std::map<std::string, std::string> tier_samples;
};

// Output preparation is independent of global counters.
//
// Prepared records have not yet received their final names.
// They must not be passed to a writer before finalization.

struct PreparedOutput {

    AssembledOutput assembled;

    OutputCounterManager::Key counter_key;

    std::string formatted_barcodes;

    std::string original_name;
};


class OutputAssembler {

public:

    OutputAssembler(
        const std::string& run,
        const ResolvedMode& mode
    );

    // Counter-independent molecular output preparation.
    // Safe for concurrent calls on an immutable assembler.

    PreparedOutput prepare(
        const AssayResult& result
    ) const;

    // QC must observe the retained reads before this ownership transfer.
    PreparedOutput prepare_moving_reads(AssayResult& result) const;

    // Only valid for compiled stable-identity FASTQ plans. This object has
    // no retained sequence and must never be passed to a record writer.
    bool stable_barcode_metadata() const;
    PreparedOutput prepare_metadata(const AssayResult& result) const;
    std::string render_output_name(const PreparedOutput& prepared,
        std::uint64_t counter, std::string_view original_name) const;
    CounterScope counter_scope() const noexcept { return counter_scope_; }

    // Assign final names and validate completed records.
    // Does not modify global counter state.

    AssembledOutput finalize(
        PreparedOutput prepared,
        std::uint64_t counter
    ) const;

    // Compatibility interface preserving existing
    // counter validation and commitment semantics.

    AssembledOutput assemble(
        const AssayResult& result,
        OutputCounterManager& counters
    ) const;

    OutputLayout layout() const noexcept;

    const std::vector<std::string>&
    barcode_order() const noexcept;

    const std::vector<std::string>&
    partition_roles() const noexcept;

private:

    PreparedOutput prepare_impl(const AssayResult& result, AssayResult* movable, bool metadata_only = false) const;

    enum class TagSource {
        Barcode,
        BarcodeCombination,
        Constant,
        Sample,
        TierSample
    };

    struct TagBinding {

        std::string tag;

        TagSource source;

        std::vector<std::string> roles;

        std::optional<BarcodeRepresentation>
            representation;

        std::string separator;

        std::string constant;
        std::string tier_role;
    };

    std::string render_tag(
        const TagBinding& binding,
        const AssayResult& result
    ) const;

    std::string run_;
    std::string mode_;

    BarcodeRepresentationResolver resolver_;

    SampleAnnotation annotation_;

    TierAnnotationMap tier_annotations_;
    std::vector<std::string> annotation_roles_;
    std::string annotation_separator_;

    OutputLayout layout_ =
        OutputLayout::SingleEnd;

    CounterScope counter_scope_ =
        CounterScope::Mode;

    std::vector<std::string> barcode_order_;

    // All molecular barcode roles, independent
    // of the roles selected for display.
    std::vector<std::string> identity_roles_;

    std::vector<std::string> partition_roles_;

    std::string barcode_separator_;

    std::optional<OutputTemplate> name_template_;

    std::vector<TagBinding> tags_;
    AlignmentTagRetention retain_input_tags_;
};

} // namespace unidex
