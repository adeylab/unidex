#pragma once
#include <nlohmann/json.hpp>
#include <filesystem>
#include <chrono>
#include <fstream>
#include <iostream>
#include <thread>
#include <vector>
#include <cstdio>
#include <unistd.h>
#include <sys/file.h>
#include <fcntl.h>
#include <ctime>
#include <stdexcept>
#include <algorithm>

namespace unidex {
class ProgressReporter {
    using Json=nlohmann::json;
    using Clock=std::chrono::steady_clock;
    std::filesystem::path output_, sidecar_;
    Json data_;
    Clock::time_point start_=Clock::now(), processing_=start_, last_=start_;
    std::chrono::seconds interval_{60};
    uint64_t previous_=0;
    bool active_=false, warned_=false;
    int lock_=-1;
    static double seconds(Clock::duration d) { return std::chrono::duration<double>(d).count(); }
    void warn(const char* message) noexcept {
        if (!warned_) { std::cerr << "UniDex WARNING: progress reporting: " << message << '\n'; warned_=true; }
    }
    static void atomic_write(const std::filesystem::path& path,const Json& data) {
        auto name=path.string()+".tmp-XXXXXX";
        std::vector<char> tmp(name.begin(),name.end()); tmp.push_back(0);
        const auto text=data.dump(2)+"\n";
        int fd=mkstemp(tmp.data());
        if(fd<0) throw std::runtime_error("cannot create progress snapshot");
        size_t offset=0;
        while(offset<text.size()) {
            auto n=::write(fd,text.data()+offset,text.size()-offset);
            if(n<=0) { ::close(fd); ::unlink(tmp.data()); throw std::runtime_error("cannot write progress snapshot"); }
            offset+=static_cast<size_t>(n);
        }
        if(::close(fd)!=0 || ::rename(tmp.data(),path.c_str())!=0) {
            ::unlink(tmp.data()); throw std::runtime_error("cannot publish progress snapshot");
        }
    }
    void publish(bool final=false) noexcept {
        if(!active_) return;
        try {
            data_["updated_unix_seconds"]=std::time(nullptr);
            data_["elapsed_seconds"]=seconds(Clock::now()-start_);
            atomic_write(sidecar_,data_);
            if(final) atomic_write(output_/"_unidex_progress.json",data_);
        } catch(const std::exception& e) { warn(e.what()); }
    }
public:
    ProgressReporter()=default;
    ProgressReporter(const ProgressReporter&)=delete;
    ~ProgressReporter() { if(lock_>=0) ::close(lock_); }
    void initialize(const std::filesystem::path& output,const std::string& run,const Json& settings) noexcept {
        try {
            if(!settings.value("enabled",true)) return;
            interval_=std::chrono::seconds(settings.value("interval_seconds",60));
            if(interval_.count()<1) throw std::runtime_error("invalid reporting interval");
            output_=output; sidecar_=output.string()+".progress.json";
            if(std::filesystem::exists(output_)) return;
            std::filesystem::create_directories(output_.parent_path());
            auto lockpath=sidecar_.string()+".lock";
            lock_=::open(lockpath.c_str(),O_CREAT|O_RDWR|O_CLOEXEC,0600);
            if(lock_<0 || flock(lock_,LOCK_EX|LOCK_NB)!=0) throw std::runtime_error("cannot acquire progress lock");
            data_={{"schema_version",1},{"run",run},{"status","running"},{"phase","initializing"},
                {"physical_bundles",0},{"assigned_bundles",0},{"written_bundles",0},{"written_records",0},
                {"total_expected_read_sets",nullptr},{"input_groups_total",nullptr},{"input_groups_completed",nullptr},
                {"percent_complete",nullptr},{"eta_seconds",nullptr},{"average_read_sets_per_second",0.0},
                {"recent_read_sets_per_second",0.0},{"assignment_percent",0.0}};
            active_=true; publish();
        } catch(const std::exception& e) { warn(e.what()); }
    }
    bool enabled() const noexcept { return active_; }
    void phase(const char* name) noexcept {
        if(!active_) return;
        try { data_["phase"]=name; publish(); } catch(const std::exception& e) { warn(e.what()); }
    }
    void begin(size_t groups,Json total) noexcept {
        if(!active_) return;
        try { processing_=last_=Clock::now(); previous_=0; data_["input_groups_total"]=groups;
            data_["total_expected_read_sets"]=total; phase("processing"); }
        catch(const std::exception& e) { warn(e.what()); }
    }
    void update(uint64_t physical,uint64_t assigned,uint64_t written,uint64_t records,bool force=false,Json completed=nullptr) noexcept {
        if(!active_) return;
        auto now=Clock::now(); if(!force && now-last_<interval_) return;
        try {
            auto dt=seconds(now-last_), elapsed=seconds(now-processing_);
            double avg=elapsed>0?physical/elapsed:0;
            data_["physical_bundles"]=physical; data_["assigned_bundles"]=assigned;
            data_["written_bundles"]=written; data_["written_records"]=records;
            data_["assignment_percent"]=physical?100.0*assigned/physical:0.0;
            data_["average_read_sets_per_second"]=avg;
            if(dt>0 && physical>=previous_) data_["recent_read_sets_per_second"]=(physical-previous_)/dt;
            if(!completed.is_null()) data_["input_groups_completed"]=completed;
            auto total=data_["total_expected_read_sets"];
            if(total.is_number() && total.get<double>()>0 && physical<=total.get<double>()) {
                data_["percent_complete"]=100.0*physical/total.get<double>();
                if(avg>0) data_["eta_seconds"]=(total.get<double>()-physical)/avg;
            } else { data_["percent_complete"]=nullptr; data_["eta_seconds"]=nullptr; }
            previous_=physical; last_=now; publish();
        } catch(const std::exception& e) { warn(e.what()); }
    }
    void finish(bool success,const char* error=nullptr) noexcept {
        if(!active_) return;
        try { data_["status"]=success?"completed":"failed"; data_["phase"]=data_["status"];
            if(error) data_["error"]=error;
            if(success) { data_["eta_seconds"]=0; if(!data_["total_expected_read_sets"].is_null()) data_["percent_complete"]=100.0; }
            publish(success); active_=false; }
        catch(const std::exception& e) { warn(e.what()); }
    }
};
inline int monitor_progress(const std::filesystem::path& output,bool watch,unsigned interval) {
    using Json=nlohmann::json;
    auto side=output.string()+".progress.json";
    do {
        try {
            auto final=output/"_unidex_progress.json";
            std::ifstream in(std::filesystem::exists(final)?final:std::filesystem::path(side));
            if(!in) throw std::runtime_error("progress snapshot not yet available");
            Json j; in>>j;
            std::cout << "UniDex progress: " << j.at("run").get<std::string>() << " [" << j.at("phase").get<std::string>() << "]\n"
                << "Processed: " << j.at("physical_bundles") << "  Assigned: " << j.at("assigned_bundles") << "  Written: " << j.at("written_bundles") << "\n"
                << "Average read sets/s: " << j.at("average_read_sets_per_second") << "  Recent: " << j.at("recent_read_sets_per_second") << "\n"
                << "Elapsed seconds: " << j.at("elapsed_seconds") << "  Percent: " << j.at("percent_complete") << "  ETA seconds: " << j.at("eta_seconds") << "\n"
                << "Groups completed/total: " << j.at("input_groups_completed") << "/" << j.at("input_groups_total") << "\n"
                << "Snapshot age (seconds): "
                << std::max<int64_t>(0,std::time(nullptr)-j.at("updated_unix_seconds").get<int64_t>()) << '\n' << std::flush;
            if(j.at("status")=="completed") return 0;
            if(j.at("status")=="failed") return 1;
            if(!watch) return 0;
        } catch(const std::exception& e) {
            std::cerr << "UniDex: " << e.what() << '\n'; if(!watch) return 1;
        }
        std::this_thread::sleep_for(std::chrono::seconds(interval));
    } while(watch);
    return 0;
}
}
