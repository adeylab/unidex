#pragma once
#include "unidex/serial_execution.hpp"
#include "unidex/calibration_selector.hpp"
#include "unidex/input_discovery.hpp"
#include "unidex/input_preflight.hpp"
#include "unidex/resolved_configuration.hpp"
#include "unidex/configuration_validation.hpp"
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace unidex {
namespace calibration_detail {
using Json = nlohmann::json;
namespace fs = std::filesystem;
inline Json allocation_json(const ExecutionAllocation& a) {
    return Json::array({a.reader_teams,a.bgzf_input_codec_workers,a.application_workers,a.writer_threads});
}
inline ExecutionAllocation parse_allocation(const std::string& text) {
    std::array<std::size_t,4> a{};
    std::size_t start=0;
    for (std::size_t i=0;i<4;++i) {
        auto end=text.find(',',start);
        if ((i==3)!=(end==std::string::npos)) throw std::invalid_argument("--allocation requires four comma-separated integers");
        if (end==std::string::npos) end=text.size();
        auto r=std::from_chars(text.data()+start,text.data()+end,a[i]);
        if (r.ec!=std::errc{} || r.ptr!=text.data()+end) throw std::invalid_argument("Invalid --allocation integer");
        start=end+1;
    }
    return {a[0],a[1],a[2],a[3]};
}
struct Scratch {
    fs::path path;
    explicit Scratch(const fs::path& parent) {
        fs::create_directories(parent);
        auto name=(parent/".unidex-calibration-XXXXXX").string();
        std::vector<char> buf(name.begin(),name.end());buf.push_back(0);
        auto* p=::mkdtemp(buf.data());
        if (!p) throw std::runtime_error("Cannot create private calibration directory");
        path=p;
    }
    Scratch(const Scratch&)=delete;
    Scratch& operator=(const Scratch&)=delete;
    void clean() { if (!path.empty()) { fs::remove_all(path);path.clear(); } }
    ~Scratch() { if (!path.empty()) { std::error_code ec;fs::remove_all(path,ec);if(ec) std::cerr<<"Calibration cleanup failed: "<<path<<": "<<ec.message()<<'\n'; } }
};
inline bool legacy_override() {
    for (auto key:{"UNIDEX_P11_READER_TEAMS","UNIDEX_P11_INPUT_CODEC_WORKERS","UNIDEX_P11_APPLICATION_WORKERS","UNIDEX_P11_WRITER_THREADS","UNIDEX_P08_READER_TEAMS","UNIDEX_P08_WRITER_THREADS"})
        if(std::getenv(key)) return true;
    return false;
}
}
inline nlohmann::json execute_with_calibration(MergedRun run, std::uint64_t production_cap,
    bool skip, bool only, const std::string& manual, ProgressReporter* progress = nullptr) {
    using namespace calibration_detail;
    using Clock=std::chrono::steady_clock;
    const auto begin=Clock::now();
    if (run.modes.empty()) throw std::runtime_error("Empty run");
    std::size_t requested=0;
    // Check the original configuration before applying a scheduler-imposed ceiling.
    {
        const auto resolved=resolve_configuration(run);
        const auto validation=validate_configuration(resolved);
        if(!validation.passed()) throw std::runtime_error(validation.summary().dump(2));
        requested=resolved.modes.front().configuration.at("processing").at("threads").get<std::size_t>();
    }
    const auto budget=detect_resource_budget(requested);
    const auto effective=budget.effective_threads();
    if (!effective) throw std::runtime_error("Empty effective execution budget");
    for(auto& mode:run.modes) mode.configuration["processing"]["threads"]=effective;
    Json meta={{"requested_threads",requested},{"effective_threads",effective},{"affinity_threads",budget.affinity_threads},
        {"measurements",Json::array()},{"policy",only?"calibration_only":!manual.empty()?"manual":skip?"skip":"automatic"}};
    if(effective==1) {
        // An unordered legacy worker pool needs a coordinator plus a worker.
        // Serial order is a valid stronger guarantee for unordered requests.
        for(auto& mode:run.modes) mode.configuration["processing"]["preserve_read_order"]=true;
        meta["single_thread_ordered_fallback"]=true;
    }
    if(budget.cpu_quota_threads) meta["cpu_quota_threads"]=*budget.cpu_quota_threads;
    if(budget.available_memory_bytes) meta["available_memory_bytes"]=*budget.available_memory_bytes;
    if(budget.open_file_limit) meta["open_file_limit"]=*budget.open_file_limit;
    AllocationWorkload w;
    auto finish=[&](std::optional<ExecutionAllocation> allocation, const std::string& reason) {
        meta["reason"]=reason;
        meta["calibration_seconds"]=std::chrono::duration<double>(Clock::now()-begin).count();
        if(allocation) {
            meta["selected_allocation"]=allocation_json(*allocation);
            meta["selected_reserved_threads"]=allocation->reserved_threads(w);
        }
        if(only) {meta["status"]="calibration_only_complete";meta["published"]=false;return meta;}
        return execute_serial(run,production_cap,allocation,{},meta,progress);
    };
    if(legacy_override()) {
        if(skip||only||!manual.empty()) throw std::runtime_error("Calibration controls conflict with legacy development allocation overrides");
        return finish(std::nullopt,"legacy_development_override");
    }
    const auto manifest=discover_input(run);
    if(fs::exists(manifest.output_directory)) throw std::runtime_error("Output directory already exists: "+manifest.output_directory.string());
    const auto config=materialize_defaults(run.modes.front().configuration);
    const auto& processing=config.at("processing");
    const auto& output=config.at("output");
    const auto management=output.value("writer_management",Json::object());
    w.input_groups=manifest.groups.size();
    if(w.input_groups) w.streams_per_group=manifest.groups.front().stream_specs().size();
    w.input_format=manifest.format=="fastq"?PlannerInputFormat::Fastq:manifest.format=="cram"?PlannerInputFormat::Cram:manifest.format=="bam"?PlannerInputFormat::Bam:PlannerInputFormat::Other;
    w.bgzf_input_available=manifest.format=="fastq"; // same eligibility as persistent engine; gzip may fall back
    w.shared_cram_codec_workers=manifest.format=="cram"?std::min<std::size_t>(8,effective/4):0;
    const auto max_open=output.value("max_open_files",std::size_t{128});
    w.maximum_writer_threads=max_open>1?max_open-1:0;
    bool eligible=w.input_format!=PlannerInputFormat::Other&&w.input_groups&&w.streams_per_group&&effective>=8&&effective>1+w.shared_cram_codec_workers+w.streams_per_group&&
        !processing.value("preserve_read_order",true)&&!processing.value("max_reads",std::uint64_t{0})&&
        management.value("strategy",std::string("direct"))=="direct"&&management.value("buffer_memory_mb",std::size_t{128})>=256;
    for(const auto& mode:run.modes) eligible=eligible&&materialize_defaults(mode.configuration).at("output").at("format")=="fastq";
    bool regular=true;
    if(w.input_groups) {
        const auto first=manifest.groups.front().stream_specs();
        for(const auto& group:manifest.groups) {
            const auto specs=group.stream_specs();
            if(specs.size()!=first.size()) eligible=false;
            else for(std::size_t i=0;i<specs.size();++i) if(specs[i].name!=first[i].name||specs[i].format!=first[i].format) eligible=false;
            for(const auto& stream:specs) {std::error_code ec; if(!fs::is_regular_file(stream.path,ec)) regular=false;}
        }
    }
    if(!eligible||!regular) {
        if(only||!manual.empty()) throw std::runtime_error("Requested calibration/allocation requires rewindable persistent unordered FASTQ-output execution");
        return finish(std::nullopt,eligible?"non_regular_input":"unsupported_persistent_pipeline");
    }
    if(!manual.empty()) {
        auto a=parse_allocation(manual);
        if(auto error=validate_allocation(budget,w,a)) throw std::runtime_error("Invalid manual allocation: "+*error);
        return finish(a,"manual_allocation");
    }
    auto candidates=generate_allocation_candidates(budget,w);
    if(candidates.empty()) {
        if(only) throw std::runtime_error("No viable calibration allocation");
        return finish(std::nullopt,"no_viable_candidate");
    }
    if(skip) return finish(candidates.front().allocation,"deterministic_seed");
    // Development caps and small physical inputs should not incur disproportionate overhead.
    if(!only && ((production_cap && production_cap < 65536) || manifest.total_bytes()<64ULL*1024*1024))
        return finish(candidates.front().allocation,"small_workload");
    const auto heuristic=candidates.front().allocation;
    // Bound empirical work to at most 32 sampled groups and approximately
    // two million bundles per candidate, independent of physical plexity.
    candidates.erase(std::remove_if(candidates.begin(),candidates.end(),
        [](const auto& c) { return c.allocation.reader_teams>32; }),candidates.end());
    if(candidates.empty()) return finish(heuristic,"calibration_fanin_bound_deterministic_seed");
    std::size_t sample_groups=1;
    for(const auto& c:candidates) sample_groups=std::max(sample_groups,c.allocation.reader_teams);
    sample_groups=std::min(w.input_groups,std::max<std::size_t>(sample_groups,std::min<std::size_t>(16,w.input_groups)));
    std::vector<std::string> ids;
    for(std::size_t i=0;i<sample_groups;++i) ids.push_back(manifest.groups[i*w.input_groups/sample_groups].id);
    auto per_group=std::max<std::uint64_t>(65536,((2097152ULL/sample_groups)/32768)*32768);
    if(production_cap) per_group=std::min(per_group,production_cap);
    meta["sample_groups"]=ids;meta["sample_records_per_group"]=per_group;
    meta["sample_output_validation"]=false;
    meta["sample_publication"]=false;
    // Retain ordinary full-manifest physical preflight before calibration.
    // Production independently repeats its normal preflight after reopening.
    InputPreflightOptions preflight_options;
    preflight_options.workers=1;
    preflight_options.records_per_group=1000;
    const auto preflight=preflight_input(run,manifest,preflight_options);
    if(!preflight.at("passed").get<bool>()||!preflight.at("all_groups_inspected").get<bool>())
        throw std::runtime_error("Physical preflight failed before calibration: "+preflight.dump(2));
    meta["full_input_preflight_passed"]=true;
    // Sample on the production output filesystem, not on a faster unrelated scratch device.
    if(progress) progress->phase("calibrating");
    Scratch scratch(manifest.output_directory.parent_path());
    std::vector<CalibrationMeasurement> measurements;
    std::optional<std::uint64_t> sample_count;
    Json sample_equivalence=nullptr;
    bool enough_per_group=true;
    for(std::size_t i=0;i<candidates.size();++i) {
        const auto& c=candidates[i];
        auto sample=run;
        const auto candidate_parent=scratch.path/("candidate-"+std::to_string(i));
        fs::create_directory(candidate_parent);
        const auto directory=candidate_parent/"results";
        for(auto& mode:sample.modes) {
            mode.configuration["output"]["directory"]=directory.string();
            mode.configuration["slack"]["enabled"]=false;
        }
        std::cerr<<"UniDex calibration: "<<c.label<<'\n';
        const auto report=execute_serial(sample,per_group,c.allocation,ids);
        const auto reads=report.at("physical_bundles").get<std::uint64_t>();
        const auto seconds=report.at("timing").at("processing_seconds").get<double>();
        if(report.at("published").get<bool>()||report.at("status")!="calibration_sample_complete"||report.at("parallel_execution").at("allocated_execution_threads").get<std::size_t>()!=c.allocation.reserved_threads(w))
            throw std::runtime_error("Calibration execution/accounting mismatch");
        if(sample_count && *sample_count!=reads) throw std::runtime_error("Calibration candidates consumed different record counts");
        sample_count=reads;
        for(const auto& group:report.at("input_groups"))
            if(group.at("physical_records").get<std::uint64_t>()<65536) enough_per_group=false;
        const Json equivalence={{"groups",report.at("input_groups")},
            {"physical_bundles",reads},{"written_records",report.at("written_records")},
            {"retained_bases",report.at("retained_bases")},{"outcomes",report.at("outcomes")}};
        if(!sample_equivalence.is_null()&&sample_equivalence!=equivalence)
            throw std::runtime_error("Calibration candidates disagree on sample molecular outcomes");
        sample_equivalence=equivalence;
        const bool valid=reads>0&&seconds>0&&std::isfinite(seconds);
        const double rate=valid?reads/seconds:0.;
        measurements.push_back({c.label,c.allocation,rate,seconds,valid});
        meta["measurements"].push_back({{"label",c.label},{"allocation",allocation_json(c.allocation)},{"reserved_threads",c.allocation.reserved_threads(w)},{"read_sets",reads},{"processing_seconds",seconds},{"processing_rate",rate}});
        // execute_serial has returned, so all writers and readers are closed.
        fs::remove_all(candidate_parent);
    }
    scratch.clean();
    // A sample that cannot exercise even two chunks per sampled group is not a
    // reliable throughput discriminator. Return a deterministic recommendation.
    if(!sample_count || !enough_per_group || *sample_count<65536ULL*sample_groups)
        return finish(candidates.front().allocation,"insufficient_sample_deterministic_seed");
    const auto selected=select_calibrated_allocation(budget,w,measurements);
    if(!selected) throw std::runtime_error("No valid empirical calibration measurement");
    meta["selected_label"]=measurements[*selected].label;
    return finish(measurements[*selected].allocation,"empirical_selection");
}
} // namespace unidex
