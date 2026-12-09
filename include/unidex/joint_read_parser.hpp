#pragma once

#include "unidex/adaptive_barcode_matcher.hpp"
#include "unidex/adapter_matcher.hpp"

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace unidex {

enum class ReadComponentType {
    Barcode,
    Adapter,
    Umi,
    Discard,
    Insert
};


enum class ComponentEquivalence {

    // Barcode: corrected identity
    // UMI: extracted sequence
    // Insert: observed interval
    // Adapter/discard: ignore

    Automatic,

    Ignore,

    ObservedSequence,

    ObservedInterval
};


struct ReadComponent {

    std::string id;

    ReadComponentType type =
        ReadComponentType::Discard;

    std::shared_ptr<const AdaptiveBarcodeMatcher>
        barcode_matcher;

    std::shared_ptr<const AdapterMatcher>
        adapter_matcher;

    // Allowed observed barcode lengths.

    std::vector<std::size_t> observed_lengths;

    // Fixed-length UMI or discarded component.

    std::size_t fixed_length = 0;

    // Minimum raw insert length.
    // Final length filtering follows trimming.

    std::size_t minimum_length = 0;

    ComponentEquivalence equivalence =
        ComponentEquivalence::Automatic;
};


struct ParsedComponent {

    std::string id;

    ReadComponentType type =
        ReadComponentType::Discard;

    std::size_t begin = 0;

    std::size_t end = 0;

    std::size_t distance = 0;

    std::optional<BarcodeMatch> barcode;

    std::optional<AdapterMatch> adapter;

    std::size_t length() const noexcept
    {
        return end - begin;
    }
};


enum class ReadParseStatus {

    Assigned,

    NoValidArchitecture,

    AmbiguousBarcode,

    AmbiguousBoundary,

    ComplexityLimit
};


struct ReadParseResult {

    bool used_exact_fast_path = false;


    ReadParseStatus status =
        ReadParseStatus::NoValidArchitecture;

    std::optional<std::size_t> total_distance;

    // Populated for successful assignments only.

    std::vector<ParsedComponent> components;

    // Diagnostic representative count, not the
    // number of distinct alignment paths.

    std::size_t optimal_endpoint_count = 0;

    std::size_t candidate_extensions = 0;

    std::size_t dominated_extensions = 0;

    std::size_t equivalent_extensions = 0;

    std::size_t maximum_active_states = 0;

    // First component for which no viable
    // architecture remains.

    std::optional<std::string> failed_component;

    bool assigned() const noexcept
    {
        return status == ReadParseStatus::Assigned;
    }
};


struct JointParserOptions {

    std::size_t maximum_candidate_extensions =
        100000;

    bool require_complete_consumption = true;
};


class JointReadParser {

public:

    
    // Full dynamic programming implementation.
    // Retained for regression testing and fallback.

    ReadParseResult parse_full(
        std::string_view read,
        std::size_t start = 0
    ) const;

explicit JointReadParser(
        std::vector<ReadComponent> components,
        const JointParserOptions& options = {}
    );

    ReadParseResult parse(
        std::string_view read,
        std::size_t start = 0
    ) const;

    const std::vector<ReadComponent>&
        components() const noexcept;

private:

    std::vector<ReadComponent> components_;

    JointParserOptions options_;
};


const char* read_parse_status_name(
    ReadParseStatus status
) noexcept;


const char* read_component_type_name(
    ReadComponentType type
) noexcept;

} // namespace unidex
