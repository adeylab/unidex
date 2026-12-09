#include "unidex/input_preflight.hpp"

#include "unidex/alignment_reader.hpp"
#include "unidex/sequencing_bundle.hpp"

#include <htslib/sam.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <map>
#include <set>
#include <stdexcept>
#include <thread>
#include <vector>

namespace unidex {

namespace {

using Json = nlohmann::json;


struct StreamStatistics {

    std::uint64_t records = 0;

    std::uint64_t bases = 0;

    std::uint64_t quality_bases = 0;

    std::uint64_t quality_sum = 0;

    std::uint64_t missing_qualities = 0;

    std::uint64_t missing_rg = 0;

    std::uint64_t empty_sequences = 0;

    std::uint64_t mapped = 0;

    std::uint64_t paired = 0;

    std::uint64_t secondary = 0;

    std::uint64_t supplementary = 0;

    std::uint64_t reverse_flagged = 0;

    std::map<std::string, std::uint64_t> rg_counts;

    std::map<std::size_t, std::uint64_t> lengths;


    void add(const SequencingRecord& record)
    {
        ++records;

        const auto length =
            record.sequence.size();

        bases += length;

        ++lengths[length];

        if (length == 0) {
            ++empty_sequences;
        }

        if (record.qualities) {

            quality_bases +=
                record.qualities->size();

            for (const auto q : *record.qualities) {
                quality_sum += q;
            }

        } else {
            ++missing_qualities;
        }

        if (record.read_group) {

            ++rg_counts[*record.read_group];

        } else {

            ++missing_rg;
        }

        const auto flags =
            record.alignment_flags;

        if (!(flags & BAM_FUNMAP)) {
            ++mapped;
        }

        if (flags & BAM_FPAIRED) {
            ++paired;
        }

        if (flags & BAM_FSECONDARY) {
            ++secondary;
        }

        if (flags & BAM_FSUPPLEMENTARY) {
            ++supplementary;
        }

        if (flags & BAM_FREVERSE) {
            ++reverse_flagged;
        }
    }


    Json summary(bool alignment) const
    {
        Json result = {

            {"records", records},

            {"bases", bases},

            {"missing_quality_records",
                missing_qualities},

            {"empty_sequence_records",
                empty_sequences},

            {"mean_read_length",
                records
                ? Json(double(bases) / records)
                : Json(nullptr)},

            {"minimum_read_length",
                lengths.empty()
                ? Json(nullptr)
                : Json(lengths.begin()->first)},

            {"maximum_read_length",
                lengths.empty()
                ? Json(nullptr)
                : Json(lengths.rbegin()->first)},

            {"mean_base_quality",
                quality_bases
                ? Json(double(quality_sum) / quality_bases)
                : Json(nullptr)}
        };

        if (alignment) {

            result["read_groups"] = rg_counts;

            result["missing_rg_records"] = missing_rg;

            result["mapped_records"] = mapped;

            result["paired_records"] = paired;

            result["secondary_records"] = secondary;

            result["supplementary_records"] =
                supplementary;

            result["reverse_flag_records"] =
                reverse_flagged;
        }

        return result;
    }
};


struct AlignmentPolicy {

    bool require_unaligned = false;

    bool require_rg = false;

    bool validate_rg_header = false;

    bool single_end = false;

    bool include_secondary = false;

    bool include_supplementary = false;

    AlignmentReaderOptions options;
};


AlignmentPolicy alignment_policy(
    const MergedRun& run
)
{
    AlignmentPolicy policy;

    bool first = true;

    for (const auto& mode : run.modes) {

        const auto& input =
            mode.configuration.at("input");

        const auto alignment =
            input.value("alignment", Json::object());

        const auto reference =
            alignment.value("reference", Json(nullptr));

        if (!reference.is_null()) {

            std::filesystem::path path =
                reference.get<std::string>();

            if (path.is_relative()) {

                path = run.installation_root / path;
            }

            path = path.lexically_normal();

            if (!policy.options.reference.empty()
                && policy.options.reference != path) {

                throw std::runtime_error(
                    "Incompatible alignment references"
                );
            }

            policy.options.reference = path;
        }

        policy.require_unaligned |=
            alignment.value("require_unaligned", false);

        policy.single_end |=
            input.value(
                "layout", std::string("")
            ) == "single_end";

        const bool secondary =
            alignment.value("include_secondary", false);

        const bool supplementary =
            alignment.value("include_supplementary", false);

        if (!first &&
            (secondary != policy.include_secondary ||
             supplementary != policy.include_supplementary)) {

            throw std::runtime_error(
                "Incompatible alignment filtering policies"
            );
        }

        policy.include_secondary = secondary;

        policy.include_supplementary = supplementary;

        first = false;

        const auto barcodes =
            mode.configuration.value(
                "barcodes", Json::object()
            );

        for (const auto& [role, barcode] : barcodes.items()) {

            const auto source =
                barcode.value("source", Json::object());

            if (
                source.value(
                    "type", std::string("")
                ) == "alignment_tag"

                && source.value(
                    "tag", std::string("")
                ) == "RG"
            ) {

                policy.require_rg = true;

                policy.validate_rg_header |=
                    source.value(
                        "validate_against_manifest",
                        false
                    );
            }
        }
    }

    // One decoding thread per preflight worker.
    policy.options.threads = 1;

    return policy;
}


Json inspect_group(
    const InputGroup& group,
    const std::string& format,
    std::uint64_t limit,
    const AlignmentPolicy& policy
)
{
    Json result = {

        {"id", group.id},

        {"input_bytes", group.total_bytes()},

        {"sampled_bundles", 0},

        {"reached_eof", false},

        {"streams", Json::object()},

        {"header_read_groups", Json::array()},

        {"errors", Json::array()},

        {"warnings", Json::array()}
    };

    try {

        if (format == "fastq") {

            BundleReader reader(
                group.stream_specs()
            );

            SequencingBundle bundle;

            std::map<std::string, StreamStatistics> stats;

            for (const auto& file : group.files) {
                stats.try_emplace(file.stream.name);
            }

            std::uint64_t count = 0;

            while (count < limit) {

                if (!reader.next(bundle)) {

                    result["reached_eof"] = true;

                    break;
                }

                ++count;

                result["sampled_bundles"] = count;

                for (
                    const auto& [name, record]
                    : bundle.streams
                ) {

                    stats.at(name).add(record);
                }
            }

            for (const auto& [name, s] : stats) {

                result["streams"][name] =
                    s.summary(false);
            }

        } else {

            if (group.files.size() != 1) {

                throw std::runtime_error(
                    "Expected one alignment file per group"
                );
            }

            const auto& file =
                group.files.front();

            AlignmentReader reader(
                file.stream.path,
                policy.options
            );

            const auto header_groups =
                reader.header_read_groups();

            result["header_read_groups"] =
                header_groups;

            const std::set<std::string> declared(
                header_groups.begin(),
                header_groups.end()
            );

            std::optional<std::string> expected_rg;

            if (
                group.ultima_metadata.is_object()
                && group.ultima_metadata.contains(
                    "observed_ultima_id"
                )
                && group.ultima_metadata.at(
                    "observed_ultima_id"
                ).is_string()
            ) {

                expected_rg =
                    group.ultima_metadata.at(
                        "observed_ultima_id"
                    ).get<std::string>();

                result["expected_read_group"] =
                    *expected_rg;

                if (!declared.contains(*expected_rg)) {

                    result["errors"].push_back(

                        "Expected Ultima RG absent "
                        "from header: "
                        + *expected_rg
                    );
                }
            }

            StreamStatistics stats;

            StreamStatistics eligible_stats;

            std::uint64_t filtered_records = 0;

            SequencingRecord record;

            std::uint64_t count = 0;

            while (count < limit) {

                if (!reader.next(record)) {

                    result["reached_eof"] = true;

                    break;
                }

                ++count;

                result["sampled_bundles"] = count;

                stats.add(record);

                const auto flags =
                    record.alignment_flags;

                const bool excluded =
                    (
                        !policy.include_secondary
                        && (flags & BAM_FSECONDARY)
                    )
                    || (
                        !policy.include_supplementary
                        && (flags & BAM_FSUPPLEMENTARY)
                    );

                if (excluded) {

                    ++filtered_records;

                    continue;
                }

                eligible_stats.add(record);
            }

            result["streams"][file.stream.name] =
                stats.summary(true);

            result["eligible_streams"] = {
                {
                    file.stream.name,
                    eligible_stats.summary(true)
                }
            };

            result["alignment_filtered_records"] =
                filtered_records;

            if (expected_rg) {

                if (eligible_stats.missing_rg) {

                    result["errors"].push_back(
                        "Eligible Ultima records "
                        "lack expected RG tags"
                    );
                }

                for (
                    const auto& [rg, n]
                    : eligible_stats.rg_counts
                ) {

                    if (rg != *expected_rg) {

                        result["errors"].push_back(

                            "Observed Ultima RG "
                            + rg
                            + " differs from expected "
                            + *expected_rg
                        );
                    }
                }
            }

            if (policy.require_rg && eligible_stats.missing_rg) {

                result["errors"].push_back(
                    "Sampled records lack required RG tags"
                );
            }

            if (policy.validate_rg_header) {

                for (
                    const auto& [rg, n]
                    : eligible_stats.rg_counts
                ) {

                    if (!declared.contains(rg)) {

                        result["errors"].push_back(
                            "Observed RG absent from header: "
                            + rg
                        );
                    }
                }
            }

            if (policy.require_unaligned && eligible_stats.mapped) {

                result["errors"].push_back(
                    "Mapped eligible records observed in "
                    "unaligned input"
                );
            }

            if (policy.single_end && eligible_stats.paired) {

                result["errors"].push_back(
                    "Paired records observed in "
                    "single-end input"
                );
            }

            if (!policy.include_secondary && stats.secondary) {

                result["warnings"].push_back(
                    "Secondary records observed; "
                    "execution must exclude them"
                );
            }

            if (
                !policy.include_supplementary
                && stats.supplementary
            ) {

                result["warnings"].push_back(
                    "Supplementary records observed; "
                    "execution must exclude them"
                );
            }

            if (stats.missing_qualities) {

                result["warnings"].push_back(
                    "Sampled records lack base qualities"
                );
            }

            if (stats.empty_sequences) {

                result["warnings"].push_back(
                    "Sampled records have empty sequences"
                );
            }

            if (stats.rg_counts.size() > 1) {

                result["warnings"].push_back(
                    "Multiple RG identities observed in one file"
                );
            }

            if (stats.reverse_flagged) {

                result["warnings"].push_back(
                    "Reverse-flagged alignment records observed"
                );
            }
        }

        if (result["sampled_bundles"] == 0) {

            result["warnings"].push_back(
                "No sequencing records observed"
            );
        }

        // Compare physical and vendor record counts
        // whenever this preflight reaches EOF.

        if (group.ultima_metadata.is_object()) {

            const auto vendor_reads =
                group.ultima_metadata.value(
                    "vendor_total_reads",
                    Json(nullptr)
                );

            result["vendor_total_reads"] =
                vendor_reads;

            const auto sampled =
                result.at("sampled_bundles")
                    .get<std::uint64_t>();

            const bool eof =
                result.at("reached_eof")
                    .get<bool>();

            if (vendor_reads.is_null()) {

                result["read_count_validation"] =
                    "vendor_count_unavailable";

            } else {

                const auto expected =
                    vendor_reads.get<std::uint64_t>();

                if (eof) {

                    if (sampled == expected) {

                        result["read_count_validation"] =
                            "exact_match";

                    } else {

                        result["read_count_validation"] =
                            "mismatch";

                        result["errors"].push_back(
                            "Physical CRAM record count "
                            "differs from vendor total_reads"
                        );
                    }

                } else if (sampled > expected) {

                    result["read_count_validation"] =
                        "mismatch";

                    result["errors"].push_back(
                        "Sampled records already exceed "
                        "vendor total_reads"
                    );

                } else {

                    result["read_count_validation"] =
                        "sample_only";
                }
            }
        }

    } catch (const std::exception& error) {

        result["errors"].push_back(error.what());
    }

    result["passed"] =
        result["errors"].empty();

    return result;
}


}  // anonymous namespace


nlohmann::json preflight_input(
    const MergedRun& run,
    const InputManifest& manifest,
    const InputPreflightOptions& options
)
{
    using Clock = std::chrono::steady_clock;

    const auto start = Clock::now();

    if (
        options.records_per_group == 0
        || options.workers == 0
    ) {

        throw std::runtime_error(
            "Preflight record and worker counts "
            "must be positive"
        );
    }

    const auto policy =
        alignment_policy(run);

    const auto count =
        options.max_groups == 0
        ? manifest.groups.size()
        : std::min(
            options.max_groups,
            manifest.groups.size()
        );

    const auto workers =
        std::min(options.workers, count);

    std::vector<Json> results(count);

    std::atomic<std::size_t> next_group{0};

    std::vector<std::jthread> threads;

    for (
        std::size_t worker = 0;
        worker < workers;
        ++worker
    ) {

        threads.emplace_back([&]() {

            while (true) {

                const auto i =
                    next_group.fetch_add(1);

                if (i >= count) {
                    return;
                }

                results[i] = inspect_group(
                    manifest.groups[i],
                    manifest.format,
                    options.records_per_group,
                    policy
                );
            }
        });
    }

    for (auto& thread : threads) {
        thread.join();
    }

    std::uint64_t sampled = 0;

    std::size_t failed = 0;

    std::size_t empty = 0;

    std::size_t warnings = 0;

    std::map<std::string, std::uint64_t> rg_counts;

    std::map<std::string, std::uint64_t> rg_files;

    for (const auto& group : results) {

        const auto n =
            group.at("sampled_bundles")
                .get<std::uint64_t>();

        sampled += n;

        if (!group.at("passed").get<bool>()) {
            ++failed;
        }

        if (
            n == 0
            && group.at("reached_eof") == true
        ) {
            ++empty;
        }

        warnings += group.at("warnings").size();

        std::set<std::string> group_rg;

        for (
            const auto& [name, stream]
            : group.at("streams").items()
        ) {

            if (!stream.contains("read_groups")) {
                continue;
            }

            for (
                const auto& [rg, n]
                : stream.at("read_groups").items()
            ) {

                rg_counts[rg] +=
                    n.get<std::uint64_t>();

                group_rg.insert(rg);
            }
        }

        for (const auto& rg : group_rg) {
            ++rg_files[rg];
        }
    }

    const double elapsed =
        std::chrono::duration<double>(
            Clock::now() - start
        ).count();

    return {

        {"preflight_schema_version", 1},

        {"run", manifest.run},

        {"passed", failed == 0},

        {"execution_ready", false},

        {"scope", "sampled_physical_input"},

        {"manifest_group_count",
            manifest.groups.size()},

        {"inspected_group_count", count},

        {"all_groups_inspected",
            count == manifest.groups.size()},

        {"records_per_group_limit",
            options.records_per_group},

        {"workers", workers},

        {"sampled_bundles", sampled},

        {"failed_groups", failed},

        {"empty_groups", empty},

        {"warning_count", warnings},

        {"observed_rg_sample_counts", rg_counts},

        {"observed_rg_group_counts", rg_files},

        {"elapsed_seconds", elapsed},

        {"groups", results}
    };
}

}  // namespace unidex
