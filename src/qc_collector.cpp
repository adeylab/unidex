#include "unidex/qc_collector.hpp"
#include <stdexcept>
#include <tuple>

namespace unidex {

namespace {

using Json = nlohmann::json;


Json histogram(const QcHistogram& values)
{
    Json result = Json::object();

    for (const auto& [value, count] : values) {

        result[std::to_string(value)] = count;
    }

    return result;
}


template <typename T>
Json summarize_map(
    const std::map<std::string, T>& values
)
{
    Json result = Json::object();

    for (const auto& [key, value] : values) {

        result[key] = value.summary();
    }

    return result;
}

} // anonymous namespace


void SequenceQc::observe(
    const SequencingRecord& record,
    bool collect_lengths,
    bool collect_qualities
)
{
    ++records;

    bases += record.sequence.size();

    if (collect_lengths) {

        ++lengths[record.sequence.size()];
    }

    if (!record.qualities) {

        ++records_missing_qualities;

        return;
    }

    if (!collect_qualities) {

        return;
    }

    for (const auto q : *record.qualities) {

        ++qualities[q];

        ++quality_bases;

        quality_sum += q;

        q20_bases += q >= 20;

        q30_bases += q >= 30;
    }
}


Json SequenceQc::summary() const
{
    Json quality_histogram = Json::object();

    for (
        std::size_t q = 0;
        q < qualities.size();
        ++q
    ) {

        if (qualities[q]) {

            quality_histogram[
                std::to_string(q)
            ] = qualities[q];
        }
    }

    return {

        {"records", records},

        {"bases", bases},

        {"mean_length",
            records
            ? Json(double(bases) / records)
            : Json(nullptr)},

        {"length_histogram",
            histogram(lengths)},

        {"records_missing_qualities",
            records_missing_qualities},

        {"quality_bases", quality_bases},

        {"quality_sum", quality_sum},

        {"mean_quality",
            quality_bases
            ? Json(double(quality_sum) / quality_bases)
            : Json(nullptr)},

        {"q20_bases", q20_bases},

        {"q30_bases", q30_bases},

        {"q20_fraction",
            quality_bases
            ? Json(double(q20_bases) / quality_bases)
            : Json(nullptr)},

        {"q30_fraction",
            quality_bases
            ? Json(double(q30_bases) / quality_bases)
            : Json(nullptr)},

        {"quality_histogram",
            quality_histogram}
    };
}


void BarcodeQc::observe(
    const AssignedBarcode& barcode,
    bool collect_counts,
    bool collect_corrections,
    bool collect_distances
)
{
    ++recognized;

    if (barcode.metadata) {

        ++metadata;

    } else {

        if (collect_corrections) {

            if (barcode.distance == 0) {

                ++exact;

            } else {

                ++corrected;
            }
        }

        if (collect_distances) {

            ++distances[barcode.distance];
        }
    }

    if (collect_counts) {

        // Matching orientation, independent of read
        // name or configured display representation.

        ++representation[
            barcode.matching_sequence
        ];
    }
}


Json BarcodeQc::summary() const
{
    return {

        {"recognized", recognized},

        {"exact", exact},

        {"corrected", corrected},

        {"metadata", metadata},

        {"distance_histogram",
            histogram(distances)},

        {"representation",
            representation},

        {"representation_orientation",
            "matching_sequence"}
    };
}


Json ComponentQc::summary() const
{
    return {

        {"recognized", recognized},

        {"distance_histogram",
            histogram(distances)},

        {"start_position_histogram",
            histogram(positions)},

        {"observed_length_histogram",
            histogram(observed_lengths)},

        {"adapter_variant_counts",
            histogram(adapter_variants)},

        {"partial_matches", partial_matches}
    };
}


Json TrimOperationQc::summary() const
{
    return {

        {"events", events},

        {"bases_removed", bases_removed},

        {"distance_histogram",
            histogram(distances)},

        {"removed_length_histogram",
            histogram(removed_lengths)}
    };
}


Json TrimQc::summary() const
{
    return {

        {"attempted", attempted},

        {"outcomes", outcomes},

        {"original_length_histogram",
            histogram(original_lengths)},

        {"retained_length_histogram",
            histogram(retained_lengths)},

        {"operations",
            summarize_map(operations)}
    };
}


RunInputQc::RunInputQc(
    const Json& settings
)
    : enabled_(
        settings.value("enabled", true)
      ),
      lengths_(
        settings.value(
            "read_length_histograms", true
        )
      ),
      qualities_(
        settings.value(
            "quality_statistics", true
        )
      )
{
}


void RunInputQc::observe(
    const SequencingBundle& bundle
)
{
    if (!enabled_) {

        return;
    }

    ++bundles_;

    for (
        const auto& [stream, record]
        : bundle.streams
    ) {

        streams_[stream].observe(
            record,
            lengths_,
            qualities_
        );
    }
}


Json RunInputQc::summary() const
{
    return {

        {"enabled", enabled_},

        {"population",
            "all_consumed_input_bundles"},

        {"bundles", bundles_},

        {"collect_lengths", lengths_},

        {"collect_qualities", qualities_},

        {"streams",
            summarize_map(streams_)}
    };
}


ModeQc::ModeQc(
    const Json& settings
)
    : enabled_(
        settings.value("enabled", true)
      ),
      barcode_counts_(
        settings.value("barcode_counts", true)
      ),
      corrections_(
        settings.value(
            "barcode_correction_statistics", true
        )
      ),
      barcode_distances_(
        settings.value(
            "barcode_distance_histograms", true
        )
      ),
      adapter_matches_(
        settings.value(
            "adapter_match_statistics", true
        )
      ),
      adapter_distances_(
        settings.value(
            "adapter_distance_histograms", true
        )
      ),
      adapter_positions_(
        settings.value(
            "adapter_position_histograms", true
        )
      ),
      trim_statistics_(
        settings.value(
            "residual_adapter_statistics", true
        )
      ),
      failure_reasons_(
        settings.value(
            "failure_reasons", true
        )
      ),
      lengths_(
        settings.value(
            "read_length_histograms", true
        )
      ),
      qualities_(
        settings.value(
            "quality_statistics", true
        )
      )
{
}


void ModeQc::observe_evaluation(
    const AssayResult& result
)
{
    if (!enabled_) {

        return;
    }

    ++evaluated_;

    const std::string outcome =
        assay_status_name(result.status);

    ++outcomes_[outcome];

    if (
        !result.assigned()
        && failure_reasons_
    ) {

        const auto stream =
            result.failed_stream.empty()
            ? "unspecified"
            : result.failed_stream;

        const auto component =
            result.failed_component.empty()
            ? "unspecified"
            : result.failed_component;

        ++failures_[stream][component][outcome];
    }

    for (
        const auto& [stream, parsed]
        : result.stream_results
    ) {

        ++stream_outcomes_[stream][
            read_parse_status_name(parsed.status)
        ];

        exact_fast_path_streams_ +=
            parsed.used_exact_fast_path;

        if (!parsed.assigned()) {

            continue;
        }

        if (
            !adapter_matches_
            && !adapter_distances_
            && !adapter_positions_
        ) {

            continue;
        }

        for (
            const auto& component
            : parsed.components
        ) {

            if (!component.adapter) {

                continue;
            }

            auto& qc =
                adapters_[stream][component.id];

            ++qc.recognized;

            ++qc.observed_lengths[
                component.length()
            ];

            ++qc.adapter_variants[
                component.adapter->adapter_index
            ];

            qc.partial_matches +=
                component.adapter->partial;

            if (adapter_distances_) {

                ++qc.distances[
                    component.distance
                ];
            }

            if (adapter_positions_) {

                ++qc.positions[
                    component.begin
                ];
            }
        }
    }

    for (
        const auto& [read, trim]
        : result.trim_results
    ) {

        auto& qc = trimming_[read];

        ++qc.attempted;

        ++qc.outcomes[
            trim_status_name(trim.status)
        ];

        if (lengths_) {

            ++qc.original_lengths[
                trim.original.length()
            ];

            ++qc.retained_lengths[
                trim.retained.length()
            ];
        }

        if (trim_statistics_) {

            for (const auto& event : trim.events) {

                auto& operation =
                    qc.operations[event.operation];

                ++operation.events;

                const auto removed =
                    event.bases_removed();

                operation.bases_removed +=
                    removed;

                ++operation.removed_lengths[
                    removed
                ];

                if (event.matching_distance) {

                    ++operation.distances[
                        *event.matching_distance
                    ];
                }
            }
        }
    }

    if (!result.assigned()) {

        return;
    }

    ++matched_;

    for (
        const auto& [role, barcode]
        : result.barcodes
    ) {

        matched_barcodes_[role].observe(
            barcode,
            barcode_counts_,
            corrections_,
            barcode_distances_
        );
    }
}


void ModeQc::observe_emission(
    const AssayResult& result
)
{
    if (!enabled_) {

        return;
    }

    ++emitted_;

    for (
        const auto& [role, barcode]
        : result.barcodes
    ) {

        emitted_barcodes_[role].observe(
            barcode,
            barcode_counts_,
            corrections_,
            barcode_distances_
        );
    }

    for (
        const auto& [read, record]
        : result.output_reads
    ) {

        outputs_[read].observe(
            record,
            lengths_,
            qualities_
        );
    }
}


Json ModeQc::summary() const
{
    Json adapters = Json::object();

    for (
        const auto& [stream, components]
        : adapters_
    ) {

        adapters[stream] =
            summarize_map(components);
    }

    return {

        {"enabled", enabled_},

        {"evaluated", evaluated_},

        {"matched", matched_},

        {"emitted", emitted_},

        {"outcomes", outcomes_},

        {"stream_outcomes", stream_outcomes_},

        {"component_failures", failures_},

        {"exact_fast_path_streams",
            exact_fast_path_streams_},

        {"barcode_statistics", {

            {"matched",
                summarize_map(matched_barcodes_)},

            {"emitted",
                summarize_map(emitted_barcodes_)},

            {"collection_settings", {

                {"representation", barcode_counts_},

                {"correction_counts", corrections_},

                {"distance_histograms",
                    barcode_distances_}
            }}
        }},

        {"adapter_statistics", adapters},

        {"trimming_statistics",
            summarize_map(trimming_)},

        {"output_reads",
            summarize_map(outputs_)},

        {"interpretation", {

            {"barcodes",
                "Complete successful assay assignments"},

            {"adapters",
                "Successfully parsed stream architectures"},

            {"trimming",
                "Attempted output-read trimming operations"},

            {"output_reads",
                "Emitted assay results only"},

            {"component_failures",
                "Reported failure locations, not independent component rejection probabilities"}
        }}
    };
}


namespace {

// Merge maps containing additive integer counters.

template <typename Map>
void add_counts(Map& target, const Map& source)
{
    for (const auto& [key, value] : source)
        target[key] += value;
}


// Merge maps containing QC accumulators.

template <typename Map>
void merge_qc_map(Map& target, const Map& source)
{
    for (const auto& [key, value] : source)
        target[key].merge(value);
}


// Merge maps containing maps of integer counters.

template <typename Map>
void merge_nested_counts(
    Map& target,
    const Map& source
)
{
    for (const auto& [key, counts] : source)
        add_counts(target[key], counts);
}

} // anonymous namespace


void SequenceQc::merge(const SequenceQc& other)
{
    records += other.records;
    bases += other.bases;

    records_missing_qualities +=
        other.records_missing_qualities;

    quality_bases += other.quality_bases;
    quality_sum += other.quality_sum;

    q20_bases += other.q20_bases;
    q30_bases += other.q30_bases;

    add_counts(lengths, other.lengths);

    for (std::size_t i = 0; i < qualities.size(); ++i)
        qualities[i] += other.qualities[i];
}


void BarcodeQc::merge(const BarcodeQc& other)
{
    recognized += other.recognized;

    exact += other.exact;
    corrected += other.corrected;
    metadata += other.metadata;

    add_counts(distances, other.distances);

    add_counts(
        representation,
        other.representation
    );
}


void ComponentQc::merge(const ComponentQc& other)
{
    recognized += other.recognized;

    partial_matches += other.partial_matches;

    add_counts(distances, other.distances);
    add_counts(positions, other.positions);

    add_counts(
        observed_lengths,
        other.observed_lengths
    );

    add_counts(
        adapter_variants,
        other.adapter_variants
    );
}


void TrimOperationQc::merge(
    const TrimOperationQc& other
)
{
    events += other.events;
    bases_removed += other.bases_removed;

    add_counts(distances, other.distances);

    add_counts(
        removed_lengths,
        other.removed_lengths
    );
}


void TrimQc::merge(const TrimQc& other)
{
    attempted += other.attempted;

    add_counts(outcomes, other.outcomes);

    add_counts(
        original_lengths,
        other.original_lengths
    );

    add_counts(
        retained_lengths,
        other.retained_lengths
    );

    merge_qc_map(
        operations,
        other.operations
    );
}


void RunInputQc::observe(
    const SequencingBundleView& bundle
)
{
    if (!enabled_)
        return;

    ++bundles_;

    const auto& layout = bundle.layout();

    for (StreamId id = 0; id < layout.size(); ++id) {

        streams_[layout.name(id)].observe(
            bundle.record(id),
            lengths_,
            qualities_
        );
    }
}


void RunInputQc::merge(const RunInputQc& other)
{
    if (
        std::tie(enabled_, lengths_, qualities_)
        != std::tie(
            other.enabled_,
            other.lengths_,
            other.qualities_
        )
    ) {
        throw std::invalid_argument(
            "Cannot merge incompatible input QC settings"
        );
    }

    bundles_ += other.bundles_;

    merge_qc_map(streams_, other.streams_);
}


void ModeQc::merge(const ModeQc& other)
{
    const auto settings = [](const ModeQc& q) {

        return std::tie(
            q.enabled_,
            q.barcode_counts_,
            q.corrections_,
            q.barcode_distances_,
            q.adapter_matches_,
            q.adapter_distances_,
            q.adapter_positions_,
            q.trim_statistics_,
            q.failure_reasons_,
            q.lengths_,
            q.qualities_
        );
    };

    if (settings(*this) != settings(other)) {

        throw std::invalid_argument(
            "Cannot merge incompatible mode QC settings"
        );
    }

    evaluated_ += other.evaluated_;
    matched_ += other.matched_;
    emitted_ += other.emitted_;

    exact_fast_path_streams_ +=
        other.exact_fast_path_streams_;

    add_counts(outcomes_, other.outcomes_);

    merge_nested_counts(
        stream_outcomes_,
        other.stream_outcomes_
    );

    for (
        const auto& [stream, components]
        : other.failures_
    ) {

        merge_nested_counts(
            failures_[stream],
            components
        );
    }

    merge_qc_map(
        matched_barcodes_,
        other.matched_barcodes_
    );

    merge_qc_map(
        emitted_barcodes_,
        other.emitted_barcodes_
    );

    for (
        const auto& [stream, components]
        : other.adapters_
    ) {

        merge_qc_map(
            adapters_[stream],
            components
        );
    }

    merge_qc_map(trimming_, other.trimming_);

    merge_qc_map(outputs_, other.outputs_);
}


} // namespace unidex
