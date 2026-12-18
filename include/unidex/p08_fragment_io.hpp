#include <cstdlib>
#pragma once
// Independently written and independently decoded staged FASTQ ranges.
// Only the run coordinator assigns offsets. Writers never mutate the manager.
#include "unidex/fastq_fragment_bundle.hpp"
#include "unidex/persistent_chunk_pipeline.hpp"
#include <libdeflate.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <filesystem>
#include <fcntl.h>
#include <limits>
#include <map>
#include <memory>
#include <string_view>
#include <system_error>
#include <sys/stat.h>
#include <unistd.h>

namespace unidex {
struct P08FileRange {
    std::filesystem::path path;
    std::uint64_t offset=0, bytes=0, text_bytes=0;
    bool compressed=true;
};
struct P08FastqRange {
    P08FileRange first;
    std::optional<P08FileRange> second;
    std::uint64_t bundles=0;
};
inline void p08_io_error(const char* msg) {
    throw std::system_error(errno, std::generic_category(), msg);
}
inline void p08_check_offset(std::uint64_t offset, std::uint64_t length) {
    const auto max=static_cast<std::uint64_t>(std::numeric_limits<off_t>::max());
    if (offset>max || length>max-offset) throw std::overflow_error("FASTQ file offset overflow");
}
class P08Fd {
public:
    P08Fd(const std::filesystem::path& p,int flags): fd_(::open(p.c_str(), flags|O_CLOEXEC|O_NOFOLLOW)) {
        if(fd_<0) p08_io_error("Cannot open staged FASTQ");
        struct stat st{};
        if(::fstat(fd_, &st)!=0 || !S_ISREG(st.st_mode)) {
            ::close(fd_); fd_=-1; throw std::runtime_error("Unsafe staged FASTQ file");
        }
    }
    P08Fd(const P08Fd&)=delete;
    P08Fd& operator=(const P08Fd&)=delete;
    ~P08Fd(){if(fd_>=0) ::close(fd_);}
    int get() const {return fd_;}
    void close_checked(){int fd=fd_;fd_=-1;if(::close(fd)!=0)p08_io_error("Staged FASTQ close failed");}
private:int fd_;
};
inline void p08_pwrite(const P08FileRange& r,std::string_view data){
    if(data.size()!=r.bytes) throw std::logic_error("FASTQ write range length mismatch");
    p08_check_offset(r.offset,r.bytes);
    P08Fd fd(r.path,O_WRONLY);
    std::size_t n=0;
    while(n<data.size()){
        auto k=::pwrite(fd.get(),data.data()+n,std::min<std::size_t>(data.size()-n,64ULL<<20),static_cast<off_t>(r.offset+n));
        if(k<0){if(errno==EINTR)continue;p08_io_error("FASTQ positional write failed");}
        if(!k)throw std::runtime_error("FASTQ positional write made no progress");
        n+=static_cast<std::size_t>(k);
    }
    fd.close_checked();
}
inline void p08_pread(const P08FileRange& r,std::string& bytes){
    p08_check_offset(r.offset,r.bytes);
    if(r.bytes>bytes.max_size())throw std::overflow_error("FASTQ read range too large");
    bytes.resize(static_cast<std::size_t>(r.bytes));
    P08Fd fd(r.path,O_RDONLY);
    std::size_t n=0;
    while(n<bytes.size()){
        auto k=::pread(fd.get(),bytes.data()+n,std::min<std::size_t>(bytes.size()-n,64ULL<<20),static_cast<off_t>(r.offset+n));
        if(k<0){if(errno==EINTR)continue;p08_io_error("FASTQ positional read failed");}
        if(!k)throw std::runtime_error("Truncated staged FASTQ range");
        n+=static_cast<std::size_t>(k);
    }
    fd.close_checked();
}

struct P08WriteBatch {
    P08FastqRange extent;
    std::vector<EncodedFastqBundle> parts;
    std::size_t bytes=0;
};
struct P08WriterStats {
    std::uint64_t batches=0, fragments=0, bytes=0;
    std::size_t peak_buffered_bytes=0, peak_queue=0;
    double worker_cpu=0;
};
// Buffer encoded members by destination before handing them to a writer.
// Offsets are immutable and nonoverlapping; mate ranges are reserved together.
// This class is coordinator-owned; workers touch only their own jobs.
class P08BatchWriter {
public:
    P08BatchWriter(std::size_t workers,std::size_t budget,std::size_t target)
        : queue_(std::max<std::size_t>(1,2*workers)),budget_(budget),target_(target), cpu_(workers,0) {
        if(!workers || !budget || !target || target>budget)throw std::invalid_argument("Invalid FASTQ writer allocation");
        try{
            for(std::size_t i=0;i<workers;++i)threads_.emplace_back([&,i]{
                try{
                    auto start=p08_thread_cpu_seconds();
                    std::string first,second;
                    while(auto job=queue_.pop()){
                        first.clear();second.clear();
                        first.reserve(job->extent.first.bytes);
                        if(job->extent.second)second.reserve(job->extent.second->bytes);
                        for(const auto& fragment:job->parts){
                            first.append(fragment.first.bytes);
                            if(fragment.second)second.append(fragment.second->bytes);
                        }
                        p08_pwrite(job->extent.first,first);
                        if(job->extent.second)p08_pwrite(*job->extent.second,second);
                        ++completed_; completed_fragments_+=job->parts.size(); completed_bytes_+=job->bytes;
                    }
                    cpu_[i]=p08_thread_cpu_seconds()-start;
                }catch(...){fail(std::current_exception());}
            });
        }catch(...){fail(std::current_exception());join();throw;}
    }
    ~P08BatchWriter(){queue_.cancel();join();}
    P08BatchWriter(const P08BatchWriter&)=delete;
    P08BatchWriter& operator=(const P08BatchWriter&)=delete;
    void append(P08FastqRange range,EncodedFastqBundle fragment){
        check();
        auto n=fragment.bytes();
        if(range.first.bytes!=fragment.first.bytes.size() || range.bundles!=fragment.bundles()
            || bool(range.second)!=bool(fragment.second)
            || (range.second && range.second->bytes!=fragment.second->bytes.size()))
            throw std::logic_error("Invalid staged FASTQ write reservation");
        while(!buffers_.empty() && (n>budget_ || buffered_>budget_-n)){
            auto it=std::max_element(buffers_.begin(),buffers_.end(),[](const auto& a,const auto& b){return a.second.bytes<b.second.bytes;});
            flush(it);
        }
        auto [it,inserted]=buffers_.try_emplace(range.first.path);
        auto& batch=it->second;
        if(inserted)batch.extent=std::move(range);
        else{
            auto extend=[](P08FileRange& a,const P08FileRange& b){
                if(a.path!=b.path || a.offset+a.bytes!=b.offset)throw std::logic_error("Noncontiguous FASTQ output reservation");
                a.bytes+=b.bytes;
            };
            if(bool(batch.extent.second)!=bool(range.second))throw std::logic_error("FASTQ batch mate mismatch");
            extend(batch.extent.first,range.first);
            if(range.second)extend(*batch.extent.second,*range.second);
        }
        batch.bytes+=n; buffered_+=n; batch.parts.push_back(std::move(fragment));
        peak_buffered_=std::max(peak_buffered_,buffered_);
        if(batch.bytes>=target_)flush(it);
    }
    P08WriterStats finish(){
        while(!buffers_.empty())flush(buffers_.begin());
        queue_.close();join();check();
        if(submitted_!=completed_ || submitted_fragments_!=completed_fragments_ || submitted_bytes_!=completed_bytes_)
            throw std::logic_error("Staged FASTQ write accounting mismatch");
        P08WriterStats stats;stats.batches=completed_;stats.fragments=completed_fragments_;stats.bytes=completed_bytes_;
        stats.peak_buffered_bytes=peak_buffered_;stats.peak_queue=queue_.peak();
        for(double t:cpu_)stats.worker_cpu+=t;
        return stats;
    }
private:
    using BufferMap=std::map<std::filesystem::path,P08WriteBatch>;
    void flush(BufferMap::iterator it){
        auto job=std::move(it->second);buffers_.erase(it);buffered_-=job.bytes;
        ++submitted_;submitted_fragments_+=job.parts.size();submitted_bytes_+=job.bytes;
        if(!queue_.push(std::move(job))){check();throw std::runtime_error("FASTQ writer queue closed");}
    }
    void fail(std::exception_ptr e){{std::lock_guard lock(error_mutex_);if(!error_)error_=e;}queue_.cancel();}
    void check(){std::lock_guard lock(error_mutex_);if(error_)std::rethrow_exception(error_);}
    void join(){for(auto& t:threads_)if(t.joinable())t.join();}
    P08Channel<P08WriteBatch> queue_;
    const std::size_t budget_,target_;
    BufferMap buffers_;
    std::size_t buffered_=0,peak_buffered_=0;
    std::uint64_t submitted_=0,submitted_fragments_=0,submitted_bytes_=0;
    std::atomic<std::uint64_t> completed_{0},completed_fragments_{0},completed_bytes_{0};
    std::vector<double> cpu_;
    std::mutex error_mutex_;
    std::exception_ptr error_;
    std::vector<std::thread> threads_;
};

// Decode the exact bytes reread from staging, checking gzip CRC and complete
// consumption of the one member produced by FastqFragmentEncoder.

class P08RangeValidator {
public:
    P08RangeValidator(): decoder_(libdeflate_alloc_decompressor(),libdeflate_free_decompressor){
        if(!decoder_)throw std::bad_alloc();
    }
    void validate(const P08FastqRange& r){
        std::vector<const P08FastqRange*> ranges{&r}; validate_batch(ranges,0,1);
    }
    void validate_batch(const std::vector<const P08FastqRange*>& ranges,std::size_t begin,std::size_t end){
        const auto& start=*ranges.at(begin);
        const auto& last=*ranges.at(end-1);
        auto first_extent=start.first;
        first_extent.bytes=last.first.offset+last.first.bytes-start.first.offset;
        p08_pread(first_extent,encoded_first_);
        if(start.second){
            auto extent=*start.second;
            extent.bytes=last.second->offset+last.second->bytes-extent.offset;
            p08_pread(extent,encoded_second_);
        }
        for(auto i=begin;i<end;++i){
            const auto& r=*ranges[i];
            auto enc_a=std::string_view(encoded_first_).substr(r.first.offset-start.first.offset,r.first.bytes);
            decode(r.first,enc_a,first_);
            if(r.second){
                auto enc_b=std::string_view(encoded_second_).substr(r.second->offset-start.second->offset,r.second->bytes);
                decode(*r.second,enc_b,second_);
            }
            std::string_view a(first_), b(r.second?std::string_view(second_):std::string_view{});
            for(std::uint64_t j=0;j<r.bundles;++j){
                auto name=record(a);
                if(r.second && name!=record(b))throw std::runtime_error("FASTQ range mate identity mismatch");
            }
            if(!a.empty() || !b.empty())throw std::runtime_error("FASTQ range bundle count mismatch");
        }
    }
private:
    void decode(const P08FileRange& r,std::string_view encoded,std::string& out){
        if(encoded.size()!=r.bytes)throw std::runtime_error("Incomplete staged FASTQ range");
        if(!r.compressed){if(r.bytes!=r.text_bytes)throw std::runtime_error("Plain FASTQ range size mismatch");out.assign(encoded);return;}
        if(r.text_bytes>out.max_size())throw std::overflow_error("Decoded FASTQ range too large");
        out.resize(static_cast<std::size_t>(r.text_bytes));
        std::size_t input_offset=0,output_offset=0;

        while(input_offset<encoded.size()){

            std::size_t consumed=0,produced=0;

            auto code=libdeflate_gzip_decompress_ex(
                decoder_.get(),
                encoded.data()+input_offset,
                encoded.size()-input_offset,
                out.data()+output_offset,
                out.size()-output_offset,
                &consumed,
                &produced
            );

            if(code!=LIBDEFLATE_SUCCESS
                || !consumed
                || consumed>encoded.size()-input_offset
                || produced>out.size()-output_offset)
                throw std::runtime_error(
                    "Invalid gzip member, CRC or FASTQ range size"
                );

            input_offset+=consumed;
            output_offset+=produced;
        }

        if(input_offset!=encoded.size()
            || output_offset!=out.size())
            throw std::runtime_error(
                "Decoded FASTQ range size mismatch"
            );
    }
    static std::string_view line(std::string_view& s){
        auto p=s.find('\n');if(p==s.npos)throw std::runtime_error("Truncated staged FASTQ line");
        auto v=s.substr(0,p);s.remove_prefix(p+1);return v;
    }
    static std::string_view record(std::string_view& s){
        auto h=line(s), seq=line(s), plus=line(s), q=line(s);
        if(h.size()<2 || h.front()!='@' || plus!="+" || seq.empty() || seq.size()!=q.size())
            throw std::runtime_error("Malformed staged FASTQ record");
        h.remove_prefix(1);
        for(unsigned char c:h)if(c<=32 || c>=127)throw std::runtime_error("Invalid staged FASTQ identifier");
        static constexpr auto bases=[] {std::array<bool,256> t{};for(unsigned char c:std::string_view("ACGTNMRWSYKVHDB"))t[c]=true;return t;}();

        for(unsigned char c:seq)
            if(!bases[c])
                throw std::runtime_error("Invalid staged FASTQ base");

        for(unsigned char c:q)
            if(c<33 || c>126)
                throw std::runtime_error("Invalid staged FASTQ quality");
        return h;
    }
    std::unique_ptr<libdeflate_decompressor,decltype(&libdeflate_free_decompressor)> decoder_;
    std::string encoded_first_,encoded_second_,first_,second_;
};
inline void p08_validate_ranges(const std::vector<const P08FastqRange*>& ranges,std::size_t workers){
    if(ranges.empty())return;
    // Group adjacent members into one physical read per mate, without
    // weakening independent member CRC / length / paired-read checks.
    std::vector<std::pair<std::size_t,std::size_t>> jobs;
    for(std::size_t begin=0;begin<ranges.size();){
        auto end=begin+1;
        auto bytes=ranges[begin]->first.bytes+(ranges[begin]->second?ranges[begin]->second->bytes:0);
        while(end<ranges.size() && bytes<(4ULL<<20)){
            const auto& a=*ranges[end-1];const auto& b=*ranges[end];
            if(a.first.path!=b.first.path || a.first.offset+a.first.bytes!=b.first.offset
                || bool(a.second)!=bool(b.second)
                || (a.second && (a.second->path!=b.second->path || a.second->offset+a.second->bytes!=b.second->offset)))break;
            bytes+=b.first.bytes+(b.second?b.second->bytes:0);++end;
        }
        jobs.emplace_back(begin,end);begin=end;
    }
    workers=std::max<std::size_t>(1,std::min(workers,jobs.size()));
    std::atomic<std::size_t> next{0};std::atomic<bool> stop{false};std::mutex mutex;std::exception_ptr error;
    auto run=[&]{try{P08RangeValidator validator;while(!stop){auto i=next.fetch_add(1);if(i>=jobs.size())break;validator.validate_batch(ranges,jobs[i].first,jobs[i].second);}}
        catch(...){std::lock_guard lock(mutex);if(!error)error=std::current_exception();stop=true;}};
    std::vector<std::thread> threads;
    try{for(std::size_t i=1;i<workers;++i)threads.emplace_back(run);run();}
    catch(...){stop=true;for(auto& t:threads)t.join();throw;}
    for(auto& t:threads)t.join();
    if(error)std::rethrow_exception(error);
}
} // namespace unidex
