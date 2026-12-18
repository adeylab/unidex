#pragma once

#include "unidex/executable_assay.hpp"
#include "unidex/sequencing_bundle.hpp"
#include "unidex/sequencing_batch.hpp"

#include <nlohmann/json.hpp>

#include <array>
#include <cstdint>
#include <map>
#include <string>

namespace unidex {

using QcCount = std::uint64_t;

using QcHistogram =
    std::map<std::size_t, QcCount>;

using QcCounts =
    std::map<std::string, QcCount>;


struct SequenceQc {

    QcCount records = 0;

    QcCount bases = 0;

    QcCount records_missing_qualities = 0;

    QcCount quality_bases = 0;

    QcCount quality_sum = 0;

    QcCount q20_bases = 0;

    QcCount q30_bases = 0;

    QcHistogram lengths;

    std::array<QcCount, 256> qualities{};

    void observe(
        const SequencingRecord& record,
        bool collect_lengths,
        bool collect_qualities
    );

    void merge(const SequenceQc& other);

    nlohmann::json summary() const;
};


struct BarcodeQc {

    QcCount recognized = 0;

    QcCount exact = 0;

    QcCount corrected = 0;

    QcCount metadata = 0;

    QcHistogram distances;

    QcCounts representation;

    void observe(
        const AssignedBarcode& barcode,
        bool collect_counts,
        bool collect_corrections,
        bool collect_distances
    );

    void merge(const BarcodeQc& other);

    nlohmann::json summary() const;
};


struct ComponentQc {

    QcCount recognized = 0;

    QcHistogram distances;

    QcHistogram positions;

    QcHistogram observed_lengths;

    QcHistogram adapter_variants;

    QcCount partial_matches = 0;

    void merge(const ComponentQc& other);

    nlohmann::json summary() const;
};


struct TrimOperationQc {

    QcCount events = 0;

    QcCount bases_removed = 0;

    QcHistogram distances;

    QcHistogram removed_lengths;

    void merge(const TrimOperationQc& other);

    nlohmann::json summary() const;
};


struct TrimQc {

    QcCount attempted = 0;

    QcCounts outcomes;

    QcHistogram original_lengths;

    QcHistogram retained_lengths;

    std::map<std::string, TrimOperationQc>
        operations;

    void merge(const TrimQc& other);

    nlohmann::json summary() const;
};


class RunInputQc {

public:

    explicit RunInputQc(
        const nlohmann::json& settings
    );

    void observe(
        const SequencingBundle& bundle
    );

    void merge(const RunInputQc& other);

    void observe(
        const SequencingBundleView& bundle
    );

    nlohmann::json summary() const;

private:

    bool enabled_;

    bool lengths_;

    bool qualities_;

    QcCount bundles_ = 0;

    std::map<std::string, SequenceQc>
        streams_;
};


class ModeQc {

public:

    explicit ModeQc(
        const nlohmann::json& settings
    );

    void observe_evaluation(
        const AssayResult& result
    );

    void observe_emission(
        const AssayResult& result
    );

    void merge(const ModeQc& other);

    nlohmann::json summary() const;

private:

    bool enabled_;

    bool barcode_counts_;

    bool corrections_;

    bool barcode_distances_;

    bool adapter_matches_;

    bool adapter_distances_;

    bool adapter_positions_;

    bool trim_statistics_;

    bool failure_reasons_;

    bool lengths_;

    bool qualities_;

    QcCount evaluated_ = 0;

    QcCount matched_ = 0;

    QcCount emitted_ = 0;

    QcCounts outcomes_;

    QcCount exact_fast_path_streams_ = 0;

    std::map<std::string, QcCounts>
        stream_outcomes_;

    std::map<
        std::string,
        std::map<std::string, QcCounts>
    > failures_;

    std::map<std::string, BarcodeQc>
        matched_barcodes_;

    std::map<std::string, BarcodeQc>
        emitted_barcodes_;

    std::map<
        std::string,
        std::map<std::string, ComponentQc>
    > adapters_;

    std::map<std::string, TrimQc>
        trimming_;

    std::map<std::string, SequenceQc>
        outputs_;
};

} // namespace unidex
