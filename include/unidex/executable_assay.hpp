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

    std::map<std::string, AssignedBarcode>
        barcodes;

    std::map<std::string, ReadTrimResult>
        trim_results;

    std::map<std::string, SequencingRecord>
        output_reads;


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

    const CompiledAssayDefinition&
        definition() const noexcept;

private:

    template <typename RecordLookup>
    void process_impl(
        std::uint64_t ordinal,
        const std::string& identity,
        const RecordLookup& lookup,
        AssayResult& result,
        AssayResult* spare
    ) const;

    CompiledAssayDefinition definition_;
    std::vector<std::size_t> metadata_streams_, barcode_streams_,
        barcode_components_, output_streams_;
};


const char* assay_status_name(
    AssayStatus status
) noexcept;

} // namespace unidex
