#pragma once

#include "unidex/barcode_combination.hpp"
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
};

class OutputAssembler {

public:

    OutputAssembler(
        const std::string& run,
        const ResolvedMode& mode
    );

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

    enum class TagSource {
        Barcode,
        BarcodeCombination,
        Constant,
        Sample
    };

    struct TagBinding {

        std::string tag;

        TagSource source;

        std::vector<std::string> roles;

        std::optional<BarcodeRepresentation>
            representation;

        std::string separator;

        std::string constant;
    };

    std::string render_tag(
        const TagBinding& binding,
        const AssayResult& result
    ) const;

    std::string run_;
    std::string mode_;

    BarcodeRepresentationResolver resolver_;

    SampleAnnotation annotation_;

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
};

} // namespace unidex
