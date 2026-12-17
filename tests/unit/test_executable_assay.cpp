#include <catch2/catch_test_macros.hpp>

#include "unidex/executable_assay.hpp"

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace unidex;


ReadComponent bc(
    const std::string& id,
    const std::string& reference,
    std::vector<std::size_t> lengths
)
{
    AdaptiveMatcherOptions options;

    options.matching = {
        BarcodeDistanceMetric::Edit,
        1
    };

    ReadComponent component;

    component.id = id;

    component.type =
        ReadComponentType::Barcode;

    component.observed_lengths =
        std::move(lengths);

    component.barcode_matcher =
        std::make_shared<AdaptiveBarcodeMatcher>(
            std::vector<std::string>{reference},
            options
        );

    return component;
}


ReadComponent ad(
    const std::string& id,
    const std::string& reference
)
{
    AdapterMatcherOptions options;

    options.maximum_distance = 1;

    options.minimum_overlap =
        reference.size();

    ReadComponent component;

    component.id = id;

    component.type =
        ReadComponentType::Adapter;

    component.adapter_matcher =
        std::make_shared<AdapterMatcher>(
            std::vector<std::string>{reference},
            options
        );

    return component;
}


ReadComponent ins()
{
    ReadComponent component;

    component.id = "insert";

    component.type =
        ReadComponentType::Insert;

    component.minimum_length = 1;

    return component;
}


std::shared_ptr<const JointReadParser>
make_parser(
    std::vector<ReadComponent> components
)
{
    return std::make_shared<JointReadParser>(
        std::move(components)
    );
}


std::shared_ptr<const ReadTrimmer>
make_trimmer(
    std::size_t minimum = 1,
    std::size_t trim_3prime = 0
)
{
    ReadTrimOptions options;

    options.minimum_length = minimum;

    options.trim_3prime = trim_3prime;

    return std::make_shared<ReadTrimmer>(
        options
    );
}


SequencingRecord record(
    const std::string& sequence
)
{
    SequencingRecord result;

    result.name = "physical_read";

    result.sequence = sequence;

    result.ordinal = 1;

    result.qualities.emplace();

    for (
        std::size_t i = 0;
        i < sequence.size();
        ++i
    ) {

        result.qualities->push_back(
            static_cast<std::uint8_t>(i % 41)
        );
    }

    return result;
}


const std::string prefix =
    "AAGCAGAAGACGGCATACGAGAT";

const std::string ligation =
    "ACGTTAAGAC";

const std::string internal =
    "GTGACTGGAGTTCAGAGTGTGCTCTTCCGATCT";

const std::string tn5 =
    "GAACCGCG";

const std::string mosaic =
    "AGATGTGTATAAGAGATAG";

const std::string genomic =
    "CTGACTGACCTGCTACGATGTCCTAGTCCATCGTACGTCC";


CompiledAssayDefinition ultima_definition()
{
    CompiledAssayDefinition definition;

    definition.name =
        "synthetic_ultima";

    definition.streams.push_back({

        "R1",

        make_parser({

            ad("prefix", prefix),

            bc("ligation", ligation, {9, 10, 11}),

            ad("internal", internal),

            bc("tn5", tn5, {7, 8, 9}),

            ad("mosaic", mosaic),

            ins()
        })
    });

    definition.barcode_bindings = {

        {"LIG", "R1", "ligation"},

        {"TN5", "R1", "tn5"}
    };

    definition.metadata_barcodes = {

        {"PCR", "R1", "RG", {"Z0018", "Z0042"}}
    };

    definition.output_reads = {

        {"R1", "R1", "insert", make_trimmer(25, 10)}
    };

    return definition;
}


SequencingBundle ultima_bundle()
{
    SequencingBundle bundle;

    bundle.ordinal = 1;

    bundle.identity = "physical_read";

    auto observed_ligation =
        ligation;

    observed_ligation.erase(4, 1);

    auto r1 = record(

        prefix

        + observed_ligation

        + internal

        + tn5

        + mosaic

        + genomic
    );

    r1.read_group = "Z0018";

    r1.alignment_flags = 4;

    bundle.streams.emplace(
        "R1",
        std::move(r1)
    );

    return bundle;
}


CompiledAssayDefinition illumina_definition()
{
    CompiledAssayDefinition definition;

    definition.name =
        "synthetic_illumina";

    definition.streams = {

        {
            "I1",

            make_parser({

                bc("i7", "ACGTACGTAC", {10})
            })
        },

        {
            "I2",

            make_parser({

                bc("i5", "GATTACAGAT", {10})
            })
        },

        {
            "R1",

            make_parser({ins()})
        },

        {
            "R2",

            make_parser({

                bc("tn5", tn5, {7, 8, 9}),

                ad("mosaic", mosaic),

                ins()
            })
        }
    };

    definition.barcode_bindings = {

        {"index1", "I1", "i7"},

        {"index2", "I2", "i5"},

        {"index3", "R2", "tn5"}
    };

    definition.output_reads = {

        {"R1", "R1", "insert", make_trimmer(25)},

        {"R2", "R2", "insert", make_trimmer(25)}
    };

    return definition;
}


SequencingBundle illumina_bundle()
{
    SequencingBundle bundle;

    bundle.ordinal = 1;

    bundle.identity = "physical_read";

    bundle.streams = {

        {"I1", record("ACGTACGTAA")},

        {"I2", record("GATTACAGAT")},

        {"R1", record(genomic)},

        {"R2", record(tn5 + mosaic + genomic)}
    };

    return bundle;
}

} // anonymous namespace


TEST_CASE(
    "Complete Ultima assay produces all assigned barcode roles",
    "[assay][ultima]"
)
{
    ExecutableAssay assay(
        ultima_definition()
    );

    const auto bundle =
        ultima_bundle();

    const auto result =
        assay.process(bundle);

    REQUIRE(result.assigned());

    REQUIRE(result.barcodes.size() == 3);

    REQUIRE(result.output_reads.size() == 1);

    REQUIRE(
        result.barcodes.at("PCR").matching_sequence
        == "Z0018"
    );

    REQUIRE(result.barcodes.at("PCR").metadata);

    REQUIRE(
        result.barcodes.at("LIG").matching_sequence
        == ligation
    );

    REQUIRE(
        result.barcodes.at("LIG").distance == 1
    );

    REQUIRE(
        result.barcodes.at("LIG")
            .observed_sequence.size() == 9
    );

    REQUIRE(
        result.barcodes.at("TN5").matching_sequence
        == tn5
    );

    REQUIRE(
        result.barcodes.at("TN5").distance == 0
    );

    REQUIRE(
        result.output_reads.at("R1").sequence
        == genomic.substr(
            0, genomic.size() - 10
        )
    );

    const auto& retained =
        result.trim_results.at("R1").retained;

    const auto& original =
        bundle.streams.at("R1");

    const auto& output =
        result.output_reads.at("R1");

    REQUIRE(
        output.qualities->size()
        == output.sequence.size()
    );

    REQUIRE(
        output.qualities->front()
        == original.qualities->at(retained.begin)
    );
}


TEST_CASE(
    "Ultima metadata requirements are enforced",
    "[assay][ultima]"
)
{
    ExecutableAssay assay(
        ultima_definition()
    );

    auto bundle =
        ultima_bundle();

    SECTION("Missing read group") {

        bundle.streams.at("R1")
            .read_group.reset();

        const auto result =
            assay.process(bundle);

        REQUIRE(
            result.status
            == AssayStatus::MissingMetadata
        );

        REQUIRE(result.barcodes.empty());

        REQUIRE(result.output_reads.empty());
    }

    SECTION("Unrecognized read group") {

        bundle.streams.at("R1")
            .read_group = "Z9999";

        const auto result =
            assay.process(bundle);

        REQUIRE(
            result.status
            == AssayStatus::UnrecognizedMetadata
        );

        REQUIRE(result.barcodes.empty());

        REQUIRE(result.output_reads.empty());
    }
}


TEST_CASE(
    "Complete Illumina assay combines all four physical streams",
    "[assay][illumina]"
)
{
    ExecutableAssay assay(
        illumina_definition()
    );

    const auto result =
        assay.process(
            illumina_bundle()
        );

    REQUIRE(result.assigned());

    REQUIRE(result.stream_results.size() == 4);

    REQUIRE(result.barcodes.size() == 3);

    REQUIRE(result.output_reads.size() == 2);

    REQUIRE(
        result.barcodes.at("index1")
            .matching_sequence
        == "ACGTACGTAC"
    );

    REQUIRE(
        result.barcodes.at("index1").distance
        == 1
    );

    REQUIRE(
        result.barcodes.at("index2").distance
        == 0
    );

    REQUIRE(
        result.barcodes.at("index3")
            .matching_sequence
        == tn5
    );

    REQUIRE(
        result.output_reads.at("R1").sequence
        == genomic
    );

    REQUIRE(
        result.output_reads.at("R2").sequence
        == genomic
    );
}


TEST_CASE(
    "Illumina assay requires every physical stream",
    "[assay][illumina]"
)
{
    ExecutableAssay assay(
        illumina_definition()
    );

    auto bundle =
        illumina_bundle();

    bundle.streams.erase("I2");

    const auto result =
        assay.process(bundle);

    REQUIRE(
        result.status
        == AssayStatus::MissingStream
    );

    REQUIRE(result.failed_stream == "I2");

    REQUIRE(result.barcodes.empty());

    REQUIRE(result.output_reads.empty());
}


TEST_CASE(
    "Invalid index read prevents complete assignment",
    "[assay][illumina]"
)
{
    ExecutableAssay assay(
        illumina_definition()
    );

    auto bundle =
        illumina_bundle();

    bundle.streams.at("I2") =
        record("CCCCCCCCCC");

    const auto result =
        assay.process(bundle);

    REQUIRE(
        result.status
        == AssayStatus::InvalidArchitecture
    );

    REQUIRE(result.failed_stream == "I2");

    REQUIRE(result.barcodes.empty());

    REQUIRE(result.output_reads.empty());
}


TEST_CASE(
    "Missing required mosaic end prevents assignment",
    "[assay][illumina]"
)
{
    ExecutableAssay assay(
        illumina_definition()
    );

    auto bundle =
        illumina_bundle();

    bundle.streams.at("R2") =
        record(tn5 + genomic);

    const auto result =
        assay.process(bundle);

    REQUIRE(
        result.status
        == AssayStatus::InvalidArchitecture
    );

    REQUIRE(result.failed_stream == "R2");

    REQUIRE(result.output_reads.empty());
}


TEST_CASE(
    "Failed second mate trimming does not publish a partial pair",
    "[assay][illumina]"
)
{
    ExecutableAssay assay(
        illumina_definition()
    );

    auto bundle =
        illumina_bundle();

    bundle.streams.at("R2") =
        record(tn5 + mosaic + "ACGT");

    const auto result =
        assay.process(bundle);

    REQUIRE(
        result.status
        == AssayStatus::TrimmingFailed
    );

    REQUIRE(result.failed_stream == "R2");

    REQUIRE(result.trim_results.size() == 2);

    REQUIRE(
        result.trim_results.at("R1").passed()
    );

    REQUIRE(
        result.trim_results.at("R2").status
        == TrimStatus::TooShort
    );

    REQUIRE(result.barcodes.empty());

    REQUIRE(result.output_reads.empty());
}


TEST_CASE(
    "Executable assay rejects unsupported definitions",
    "[assay]"
)
{
    auto definition =
        ultima_definition();

    SECTION("Unknown output component") {

        definition.output_reads[0].component =
            "nonexistent";
    }

    SECTION("Unsupported metadata tag") {

        definition.metadata_barcodes[0].tag =
            "XY";
    }

    SECTION("Duplicate barcode role") {

        definition.barcode_bindings[0].role =
            "PCR";
    }

    SECTION("Unbound barcode component") {

        definition.barcode_bindings.pop_back();
    }

    SECTION("Unknown stream") {

        definition.output_reads[0].stream =
            "R2";
    }

    REQUIRE_THROWS(
        ExecutableAssay{definition}
    );
}


#include "unidex/sequencing_batch.hpp"
#include "unidex/qc_collector.hpp"

#include <algorithm>

namespace {

void require_record_equivalence(
    const SequencingRecord& a,
    const SequencingRecord& b
)
{
    REQUIRE(a.ordinal == b.ordinal);
    REQUIRE(a.name == b.name);
    REQUIRE(a.header_comment == b.header_comment);
    REQUIRE(a.sequence == b.sequence);
    REQUIRE(a.qualities == b.qualities);
    REQUIRE(a.read_group == b.read_group);
    REQUIRE(a.alignment_flags == b.alignment_flags);
}


void require_assay_equivalence(
    const AssayResult& a,
    const AssayResult& b
)
{
    REQUIRE(a.status == b.status);
    REQUIRE(a.ordinal == b.ordinal);
    REQUIRE(a.identity == b.identity);

    REQUIRE(a.failed_stream == b.failed_stream);
    REQUIRE(a.failed_component == b.failed_component);

    REQUIRE(a.barcodes.size() == b.barcodes.size());

    for (const auto& [role, x] : a.barcodes) {

        const auto& y = b.barcodes.at(role);

        REQUIRE(x.role == y.role);
        REQUIRE(x.stream == y.stream);

        REQUIRE(
            x.observed_sequence
            == y.observed_sequence
        );

        REQUIRE(
            x.matching_sequence
            == y.matching_sequence
        );

        REQUIRE(x.barcode_index == y.barcode_index);
        REQUIRE(x.distance == y.distance);
        REQUIRE(x.metadata == y.metadata);
    }

    REQUIRE(
        a.stream_results.size()
        == b.stream_results.size()
    );

    for (const auto& [stream, x] : a.stream_results) {

        const auto& y = b.stream_results.at(stream);

        REQUIRE(x.status == y.status);

        REQUIRE(
            x.total_distance == y.total_distance
        );

        REQUIRE(
            x.used_exact_fast_path
            == y.used_exact_fast_path
        );

        REQUIRE(
            x.failed_component == y.failed_component
        );

        REQUIRE(
            x.optimal_endpoint_count
            == y.optimal_endpoint_count
        );

        REQUIRE(
            x.candidate_extensions
            == y.candidate_extensions
        );

        REQUIRE(
            x.dominated_extensions
            == y.dominated_extensions
        );

        REQUIRE(
            x.equivalent_extensions
            == y.equivalent_extensions
        );

        REQUIRE(
            x.maximum_active_states
            == y.maximum_active_states
        );

        REQUIRE(
            x.components.size() == y.components.size()
        );

        for (
            std::size_t i = 0;
            i < x.components.size();
            ++i
        ) {

            const auto& u = x.components[i];
            const auto& v = y.components[i];

            REQUIRE(u.id == v.id);
            REQUIRE(u.type == v.type);

            REQUIRE(u.begin == v.begin);
            REQUIRE(u.end == v.end);

            REQUIRE(u.distance == v.distance);

            REQUIRE(
                u.barcode.has_value()
                == v.barcode.has_value()
            );

            if (u.barcode) {

                REQUIRE(*u.barcode == *v.barcode);
                REQUIRE(
                    u.barcode->status
                    == v.barcode->status
                );

                REQUIRE(
                    u.barcode->barcode_index
                    == v.barcode->barcode_index
                );

                REQUIRE(
                    u.barcode->distance
                    == v.barcode->distance
                );
            }

            REQUIRE(
                u.adapter.has_value()
                == v.adapter.has_value()
            );

            if (u.adapter) {

                REQUIRE(*u.adapter == *v.adapter);
                REQUIRE(
                    u.adapter->adapter_index
                    == v.adapter->adapter_index
                );

                REQUIRE(
                    u.adapter->partial
                    == v.adapter->partial
                );
            }
        }
    }

    REQUIRE(
        a.trim_results.size()
        == b.trim_results.size()
    );

    for (const auto& [name, x] : a.trim_results) {

        const auto& y = b.trim_results.at(name);

        REQUIRE(x.status == y.status);

        REQUIRE(x.original == y.original);
        REQUIRE(x.retained == y.retained);

        REQUIRE(x.events.size() == y.events.size());

        for (
            std::size_t i = 0;
            i < x.events.size();
            ++i
        ) {

            const auto& u = x.events[i];
            const auto& v = y.events[i];

            REQUIRE(u.operation == v.operation);
            REQUIRE(u.before == v.before);
            REQUIRE(u.after == v.after);

            REQUIRE(
                u.matching_distance
                == v.matching_distance
            );
        }
    }

    REQUIRE(
        a.output_reads.size() == b.output_reads.size()
    );

    for (const auto& [name, record] : a.output_reads) {

        require_record_equivalence(
            record,
            b.output_reads.at(name)
        );
    }
}


void compare_batch_assay(
    const ExecutableAssay& assay,
    const SequencingBundle& bundle
)
{
    std::vector<std::string> names;

    for (const auto& [name, record] : bundle.streams) {

        (void)record;

        names.push_back(name);
    }

    // Deliberately use an order different from the
    // existing std::map iteration order.

    std::reverse(names.begin(), names.end());

    const auto layout =
        std::make_shared<const BatchStreamLayout>(
            std::move(names)
        );

    SequencingBatch batch(layout, 4);

    SequencingBatchPosition position;

    position.input_group_index = 2;
    position.batch_ordinal = 3;
    position.first_group_ordinal = 1;
    position.first_global_ordinal = bundle.ordinal;

    batch.reset(position);

    batch.identity_slot(0) = bundle.identity;

    for (
        StreamId id = 0;
        id < layout->size();
        ++id
    ) {

        batch.slot(id, 0) =
            bundle.streams.at(layout->name(id));
    }

    batch.seal(1);

    const auto reference = assay.process(bundle);

    const auto candidate = assay.process(batch.view(0));

    require_assay_equivalence(
        reference,
        candidate
    );

    AssayWorkspace legacy_workspace;
    AssayWorkspace indexed_workspace;
    const auto& legacy = assay.process_reusable(batch.view(0), legacy_workspace);
    const auto& indexed = assay.process_indexed(batch.view(0), indexed_workspace);
    REQUIRE(indexed.stream_results.empty());
    auto named = indexed;
    named.indexed_stream_results.clear();
    named.active_stream_results = 0;
    indexed.visit_stream_results([&](const auto& name, const auto& parsed) {
        REQUIRE(named.stream_results.emplace(name, parsed).second);
    });
    REQUIRE(indexed.barcodes.empty());
    named.indexed_barcodes.clear();
    named.active_barcodes = 0;
    indexed.visit_barcodes([&](const auto& role, const auto& barcode) {
        REQUIRE(named.barcodes.emplace(role, barcode).second);
        REQUIRE(indexed.find_barcode(role) == &barcode);
        REQUIRE(&indexed.barcode_at(role) == &barcode);
    });
    REQUIRE(indexed.find_barcode("__missing_role__") == nullptr);
    REQUIRE(indexed.trim_results.empty());
    REQUIRE(indexed.output_reads.empty());
    named.indexed_trims.clear();
    named.active_trims = 0;
    named.indexed_reads.clear();
    named.active_reads = 0;
    indexed.visit_trims([&](const auto& name, const auto& trim) {
        REQUIRE(named.trim_results.emplace(name, trim).second);
    });
    indexed.visit_output_reads([&](const auto& name, const auto& record) {
        REQUIRE(named.output_reads.emplace(name, record).second);
        REQUIRE(&indexed.output_read_at(name) == &record);
    });
    REQUIRE(indexed.output_read_count() == named.output_reads.size());
    require_assay_equivalence(legacy, named);

    ModeQc qc_reference(nlohmann::json::object());

    ModeQc qc_candidate(nlohmann::json::object());

    qc_reference.observe_evaluation(reference);
    qc_candidate.observe_evaluation(indexed);

    if (reference.assigned()) {

        qc_reference.observe_emission(reference);
        qc_candidate.observe_emission(indexed);
    }

    REQUIRE(
        qc_reference.summary()
        == qc_candidate.summary()
    );
}

} // namespace


TEST_CASE(
    "Ultima molecular processing is identical through batch views",
    "[assay][batch][differential]"
)
{
    ExecutableAssay assay(ultima_definition());

    auto bundle = ultima_bundle();

    bundle.ordinal = 1001;

    SECTION("Successful assignment") {

        REQUIRE(assay.process(bundle).assigned());
    }

    SECTION("Missing metadata") {

        bundle.streams.at("R1").read_group.reset();
    }

    SECTION("Unrecognized metadata") {

        bundle.streams.at("R1").read_group = "Z9999";
    }

    SECTION("Invalid molecular architecture") {

        bundle.streams.at("R1") = record("AAAAAA");

        bundle.streams.at("R1").read_group = "Z0018";
    }

    compare_batch_assay(assay, bundle);
}


TEST_CASE(
    "Illumina molecular processing is identical through batch views",
    "[assay][batch][differential]"
)
{
    ExecutableAssay assay(illumina_definition());

    auto bundle = illumina_bundle();

    bundle.ordinal = 10001;

    SECTION("Successful assignment") {

        REQUIRE(assay.process(bundle).assigned());
    }

    SECTION("Missing physical stream") {

        bundle.streams.erase("I2");
    }

    SECTION("Invalid index") {

        bundle.streams.at("I2") =
            record("CCCCCCCCCC");
    }

    SECTION("Missing required adapter") {

        bundle.streams.at("R2") =
            record(tn5 + genomic);
    }

    SECTION("Failed output trimming") {

        bundle.streams.at("R2") =
            record(tn5 + mosaic + "ACGT");
    }

    SECTION("Additional unused physical stream") {

        bundle.streams["unused"] =
            record("ACGT");
    }

    compare_batch_assay(assay, bundle);
}


TEST_CASE(
    "Fixed post-barcode trimming is preserved by batch views",
    "[assay][batch][differential]"
)
{
    auto definition = illumina_definition();

    for (auto& stream : definition.streams) {

        if (stream.name == "R2") {

            stream.parser = make_parser({
                bc("tn5", tn5, {7, 8, 9}),
                ins()
            });
        }
    }

    for (auto& output : definition.output_reads) {

        if (output.name == "R2") {

            ReadTrimOptions options;

            options.minimum_length = 25;
            options.trim_5prime = 20;

            output.trimmer =
                std::make_shared<ReadTrimmer>(
                    options
                );
        }
    }

    ExecutableAssay assay(std::move(definition));

    auto bundle = illumina_bundle();

    bundle.streams.at("R2") =
        record(
            tn5
            + std::string(20, 'A')
            + genomic
        );

    const auto reference = assay.process(bundle);

    REQUIRE(reference.assigned());

    REQUIRE(
        reference.output_reads.at("R2").sequence
        == genomic
    );

    compare_batch_assay(assay, bundle);
}


TEST_CASE(
    "Worker-local QC reduction reproduces sequential QC",
    "[qc][batch][differential]"
)
{
    ExecutableAssay ultima(ultima_definition());

    ExecutableAssay illumina(illumina_definition());

    nlohmann::json settings =
        nlohmann::json::object();

    SECTION("Complete QC") {
    }

    SECTION("Selected QC statistics disabled") {

        settings["quality_statistics"] = false;
        settings["barcode_counts"] = false;
        settings["adapter_position_histograms"] = false;
        settings["residual_adapter_statistics"] = false;
    }

    SECTION("All QC disabled") {

        settings["enabled"] = false;
    }

    RunInputQc input_reference(settings);

    ModeQc ultima_reference(settings);
    ModeQc illumina_reference(settings);

    constexpr std::size_t workers = 7;

    std::vector<RunInputQc> input_local;

    std::vector<ModeQc> ultima_local;
    std::vector<ModeQc> illumina_local;

    for (std::size_t w = 0; w < workers; ++w) {

        input_local.emplace_back(settings);

        ultima_local.emplace_back(settings);
        illumina_local.emplace_back(settings);
    }

    std::vector<AssayWorkspace> ultima_workspaces(workers);
    std::vector<AssayWorkspace> illumina_workspaces(workers);
    std::vector<AssayWorkspace> ultima_legacy(workers);
    std::vector<AssayWorkspace> illumina_legacy(workers);

    for (std::size_t i = 0; i < 500; ++i) {

        const bool use_ultima = i % 2 == 0;

        auto bundle = use_ultima
            ? ultima_bundle()
            : illumina_bundle();

        bundle.ordinal = i + 1;

        if (use_ultima) {

            if (i % 11 == 0) {

                bundle.streams.at("R1")
                    .read_group.reset();
            }

            if (i % 13 == 0) {

                bundle.streams.at("R1")
                    .qualities.reset();
            }

            if (i % 17 == 0) {

                bundle.streams.at("R1") =
                    record("AAAAAA");

                bundle.streams.at("R1")
                    .read_group = "Z0018";
            }

        } else {

            if (i % 11 == 0) {

                bundle.streams.at("I2") =
                    record("CCCCCCCCCC");
            }

            if (i % 13 == 0) {

                bundle.streams.at("R1")
                    .qualities.reset();
            }

            if (i % 17 == 0) {

                bundle.streams.at("R2") =
                    record(tn5 + mosaic + "ACGT");
            }
        }

        const auto result = use_ultima
            ? ultima.process(bundle)
            : illumina.process(bundle);

        const auto worker = i % workers;

        input_reference.observe(bundle);

        // Populate a reusable-style batch and exercise
        // direct input QC observation through its view.

        std::vector<std::string> names;

        for (const auto& [name, record] : bundle.streams) {

            (void)record;

            names.push_back(name);
        }

        auto layout =
            std::make_shared<const BatchStreamLayout>(
                std::move(names)
            );

        SequencingBatch batch(layout, 1);

        SequencingBatchPosition position;

        position.first_global_ordinal =
            bundle.ordinal;

        batch.reset(position);

        batch.identity_slot(0) = bundle.identity;

        for (
            StreamId id = 0;
            id < layout->size();
            ++id
        ) {

            batch.slot(id, 0) =
                bundle.streams.at(layout->name(id));
        }

        batch.seal(1);

        input_local[worker].observe(batch.view(0));

        auto& reference = use_ultima
            ? ultima_reference
            : illumina_reference;

        auto& local = use_ultima
            ? ultima_local[worker]
            : illumina_local[worker];

        const auto& assay = use_ultima ? ultima : illumina;
        auto& indexed_ws = use_ultima ? ultima_workspaces[worker] : illumina_workspaces[worker];
        auto& legacy_ws = use_ultima ? ultima_legacy[worker] : illumina_legacy[worker];
        const auto& legacy = assay.process_reusable(batch.view(0), legacy_ws);
        const auto& indexed = assay.process_indexed(batch.view(0), indexed_ws);
        REQUIRE(indexed.stream_results.empty());
        auto named = indexed;
        named.indexed_stream_results.clear();
        named.active_stream_results = 0;
        indexed.visit_stream_results([&](const auto& name, const auto& parsed) {
            REQUIRE(named.stream_results.emplace(name, parsed).second);
        });
        REQUIRE(indexed.barcodes.empty());
        named.indexed_barcodes.clear();
        named.active_barcodes = 0;
        indexed.visit_barcodes([&](const auto& role, const auto& barcode) {
            REQUIRE(named.barcodes.emplace(role, barcode).second);
            REQUIRE(indexed.find_barcode(role) == &barcode);
            REQUIRE(&indexed.barcode_at(role) == &barcode);
        });
        REQUIRE(indexed.find_barcode("__missing_role__") == nullptr);
        REQUIRE(indexed.trim_results.empty());
        REQUIRE(indexed.output_reads.empty());
        named.indexed_trims.clear();
        named.active_trims = 0;
        named.indexed_reads.clear();
        named.active_reads = 0;
        indexed.visit_trims([&](const auto& name, const auto& trim) {
            REQUIRE(named.trim_results.emplace(name, trim).second);
        });
        indexed.visit_output_reads([&](const auto& name, const auto& record) {
            REQUIRE(named.output_reads.emplace(name, record).second);
            REQUIRE(&indexed.output_read_at(name) == &record);
        });
        REQUIRE(indexed.output_read_count() == named.output_reads.size());
        require_assay_equivalence(legacy, named);

        reference.observe_evaluation(result);
        local.observe_evaluation(indexed);

        // Deliberately do not emit every assigned
        // result: test separate evaluation/emission
        // accounting.

        if (result.assigned() && i % 5 != 0) {

            reference.observe_emission(result);
            local.observe_emission(indexed);
        }
    }

    RunInputQc input_reduced(settings);

    ModeQc ultima_reduced(settings);
    ModeQc illumina_reduced(settings);

    // Reverse the merge order relative to observation.

    for (std::size_t w = workers; w > 0; --w) {

        input_reduced.merge(input_local[w - 1]);

        ultima_reduced.merge(ultima_local[w - 1]);

        illumina_reduced.merge(illumina_local[w - 1]);
    }

    REQUIRE(
        input_reference.summary()
        == input_reduced.summary()
    );

    REQUIRE(
        ultima_reference.summary()
        == ultima_reduced.summary()
    );

    REQUIRE(
        illumina_reference.summary()
        == illumina_reduced.summary()
    );
}


TEST_CASE(
    "QC reduction rejects incompatible collection settings",
    "[qc][batch]"
)
{
    const auto enabled =
        nlohmann::json::object();

    const nlohmann::json disabled = {
        {"enabled", false}
    };

    const nlohmann::json no_qualities = {
        {"quality_statistics", false}
    };

    RunInputQc input(enabled);

    const RunInputQc input_disabled(disabled);

    const RunInputQc input_no_qualities(no_qualities);

    REQUIRE_THROWS(input.merge(input_disabled));

    REQUIRE_THROWS(input.merge(input_no_qualities));

    ModeQc mode(enabled);

    const ModeQc mode_disabled(disabled);

    const ModeQc mode_no_qualities(no_qualities);

    REQUIRE_THROWS(mode.merge(mode_disabled));

    REQUIRE_THROWS(mode.merge(mode_no_qualities));
}
