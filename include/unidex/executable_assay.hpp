#pragma once

#include "unidex/joint_read_parser.hpp"
#include "unidex/read_trimmer.hpp"
#include "unidex/sequencing_bundle.hpp"
#include "unidex/sequencing_batch.hpp"

#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <vector>
#include <utility>
#include <stdexcept>

namespace unidex {

struct CompiledStream {

    std::string name;

    std::shared_ptr<const JointReadParser> parser;
};


struct CompiledBarcodeBinding {

    std::string role;

    std::string stream;

    std::string component;
};


struct CompiledMetadataBarcode {

    std::string role;

    std::string stream;

    // Initial implementation supports RG.

    std::string tag = "RG";

    // Empty means no whitelist restriction.

    std::set<std::string> allowed_values;
};


struct CompiledOutputRead {

    std::string name;

    std::string stream;

    std::string component;

    std::shared_ptr<const ReadTrimmer> trimmer;
};


struct CompiledAssayDefinition {

    std::string name;

    std::vector<CompiledStream> streams;

    std::vector<CompiledBarcodeBinding>
        barcode_bindings;

    std::vector<CompiledMetadataBarcode>
        metadata_barcodes;

    std::vector<CompiledOutputRead>
        output_reads;
};


struct AssignedBarcode {

    std::string role;

    std::string stream;

    std::string observed_sequence;

    std::string matching_sequence;

    std::optional<std::uint32_t> barcode_index;

    std::size_t distance = 0;

    bool metadata = false;
};


enum class AssayStatus {

    Assigned,

    MissingStream,

    InvalidArchitecture,

    AmbiguousBarcode,

    AmbiguousBoundary,

    ComplexityLimit,

    MissingMetadata,

    UnrecognizedMetadata,

    TrimmingFailed
};


struct AssayResult {

    AssayStatus status =
        AssayStatus::InvalidArchitecture;

    std::uint64_t ordinal = 0;

    std::string identity;

    std::string failed_stream;

    std::string failed_component;

    std::map<std::string, ReadParseResult>
        stream_results;

    // Internal indexed path: only the prefix [0, active_stream_results)
    // is visible. Unvisited slots survive for reuse, never as observations.
    // Named stream_results remains the representation of the legacy API.
    std::vector<std::pair<std::string, ReadParseResult>> indexed_stream_results;
    std::size_t active_stream_results = 0;

    template<class Visitor>
    void visit_stream_results(Visitor&& visit) const
    {
        for (const auto& [name, parsed] : stream_results)
            visit(name, parsed);
        for (std::size_t i = 0; i < active_stream_results; ++i) {
            const auto& [name, parsed] = indexed_stream_results[i];
            visit(name, parsed);
        }
    }

    std::map<std::string, AssignedBarcode>
        barcodes;

    // Indexed slots are published only after the entire assay succeeds.
    // Legacy API continues to populate the named map instead.
    std::vector<AssignedBarcode> indexed_barcodes;
    std::size_t active_barcodes = 0;

    template<class Visitor>
    void visit_barcodes(Visitor&& visit) const
    {
        for (const auto& [role, barcode] : barcodes)
            visit(role, barcode);
        for (std::size_t i = 0; i < active_barcodes; ++i)
            visit(indexed_barcodes[i].role, indexed_barcodes[i]);
    }

    const AssignedBarcode* find_barcode(const std::string& role) const
    {
        if (active_barcodes) {
            for (std::size_t i = 0; i < active_barcodes; ++i)
                if (indexed_barcodes[i].role == role)
                    return &indexed_barcodes[i];
            return nullptr;
        }
        const auto found = barcodes.find(role);
        return found == barcodes.end() ? nullptr : &found->second;
    }

    const AssignedBarcode& barcode_at(const std::string& role) const
    {
        if (const auto* barcode = find_barcode(role)) return *barcode;
        throw std::out_of_range("Assay barcode role not found: " + role);
    }

    std::map<std::string, ReadTrimResult>
        trim_results;

    std::map<std::string, SequencingRecord>
        output_reads;


    // Trims are visible as attempted; retained reads only after success.
    std::vector<std::pair<std::string, ReadTrimResult>> indexed_trims;
    std::vector<std::pair<std::string, SequencingRecord>> indexed_reads;
    std::size_t active_trims = 0;
    std::size_t active_reads = 0;

    template<class Visitor>
    void visit_trims(Visitor&& visit) const {
        for (const auto& [name, trim] : trim_results) visit(name, trim);
        for (std::size_t i = 0; i < active_trims; ++i)
            visit(indexed_trims[i].first, indexed_trims[i].second);
    }
    template<class Visitor>
    void visit_output_reads(Visitor&& visit) const {
        for (const auto& [name, record] : output_reads) visit(name, record);
        for (std::size_t i = 0; i < active_reads; ++i)
            visit(indexed_reads[i].first, indexed_reads[i].second);
    }
    std::size_t output_read_count() const noexcept {
        return output_reads.size() + active_reads;
    }
    const SequencingRecord& output_read_at(const std::string& name) const {
        for (std::size_t i = 0; i < active_reads; ++i)
            if (indexed_reads[i].first == name) return indexed_reads[i].second;
        return output_reads.at(name);
    }
    SequencingRecord& output_read_at(const std::string& name) {
        for (std::size_t i = 0; i < active_reads; ++i)
            if (indexed_reads[i].first == name) return indexed_reads[i].second;
        return output_reads.at(name);
    }

    bool assigned() const noexcept
    {
        return status == AssayStatus::Assigned;
    }
};


 // One workspace per mode per processing worker. The returned result is
 // valid until this workspace is evaluated again.
struct AssayWorkspace {
    AssayResult result;
    AssayResult spare;
};

class ExecutableAssay {

public:

    explicit ExecutableAssay(
        CompiledAssayDefinition definition
    );

    AssayResult process(
        const SequencingBundle& bundle
    ) const;

    AssayResult process(
        const SequencingBundleView& bundle
    ) const;

    AssayResult& process_reusable(
        const SequencingBundleView& bundle,
        AssayWorkspace& workspace
    ) const;

    // Internal processing path. Consume stream observations through
    // visit_stream_results; all other result fields retain their semantics.
    AssayResult& process_indexed(
        const SequencingBundleView& bundle,
        AssayWorkspace& workspace
    ) const;

    const CompiledAssayDefinition&
        definition() const noexcept;

private:

    template <typename RecordLookup>
    void process_impl(
        std::uint64_t ordinal,
        const std::string& identity,
        const RecordLookup& lookup,
        AssayResult& result,
        AssayResult* spare,
        bool indexed = false
    ) const;

    CompiledAssayDefinition definition_;
    std::vector<std::size_t> metadata_streams_, barcode_streams_,
        barcode_components_, output_streams_, output_components_;
};


const char* assay_status_name(
    AssayStatus status
) noexcept;

} // namespace unidex
