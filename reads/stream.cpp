#include "stream.hpp"
#include "record.hpp"

#include <array>
#include <atomic>
#include <cerrno>
#include <condition_variable>
#include <cstring>
#include <deque>
#include <fcntl.h>
#include <fstream>
#include <mutex>
#include <poll.h>
#include <signal.h>
#include <spawn.h>
#include <stdexcept>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <zlib.h>

namespace krinon::star2711b {
namespace {
using Path=std::filesystem::path;
using Command=std::vector<std::string>;
using Chunk=std::vector<RawMate>;
constexpr unsigned chunk_records=1024;

bool native(const Command& cmd) {
    return cmd.empty() || cmd==Command{"cat"} || cmd==Command{"zcat"} ||
           cmd==Command{"gzip","-dc"} || cmd==Command{"gzip","-cd"} ||
           cmd==Command{"gunzip","-c"};
}

// One process per input, with a literal filename argument and no shell.
// Ordinary gzip streams are read by zlib without launching a child.
class Lines {
    std::array<char,262144> buffer_;
    std::size_t begin_=0,end_=0;
    gzFile gzip_=nullptr;
    pid_t child_=-1;
    int pipe_=-1;
    Path name_;
    std::stop_token stop_;
    void reap(bool cancel) {
        if (pipe_!=-1) { ::close(pipe_); pipe_=-1; }
        if (child_<=0) return;
        if (cancel) ::kill(child_,SIGKILL);
        int status=0;
        pid_t rc;
        do { rc=::waitpid(child_,&status,0); } while (rc<0 && errno==EINTR);
        child_=-1;
        if (!cancel && (rc<0 || !WIFEXITED(status) || WEXITSTATUS(status)!=0))
            throw std::runtime_error("readFilesCommand failed for "+name_.string());
    }
    bool refill() {
        if (stop_.stop_requested()) return false;
        begin_=end_=0;
        if (gzip_) {
            const int n=gzread(gzip_,buffer_.data(),buffer_.size());
            int status;
            gzerror(gzip_,&status);
            if (n<0 || (status!=Z_OK && status!=Z_STREAM_END))
                throw std::runtime_error("invalid or truncated gzip stream: "+name_.string());
            end_=n;
        } else if (pipe_>=0) {
            struct pollfd fd{pipe_,POLLIN,0};
            while (!stop_.stop_requested()) {
                const int ready=::poll(&fd,1,100);
                if (!ready || (ready<0 && errno==EINTR)) continue;
                if (ready<0) throw std::runtime_error("cannot wait for input");
                const auto n=::read(pipe_,buffer_.data(),buffer_.size());
                if (n<0 && errno==EINTR) continue;
                if (n<0) throw std::runtime_error("cannot read input");
                if (!n) reap(false);
                end_=n;
                break;
            }
        }
        return end_!=0;
    }
public:
    Lines(const Path& path,const Command& command,std::stop_token stop):name_(path),stop_(stop) {
        if (native(command)) {
            if (path=="-" || path=="/dev/stdin") {
                const int fd=::dup(STDIN_FILENO);
                if (fd>=0) {
                    gzip_=gzdopen(fd,"rb");
                    if (!gzip_) ::close(fd);
                }
            } else gzip_=gzopen(path.c_str(),"rb");
            if (!gzip_) throw std::runtime_error("cannot open input "+name_.string());
            gzbuffer(gzip_,262144);
            return;
        }
        auto words=command;
        words.push_back(path.string());
        std::vector<char*> argv;
        for (auto& word : words) argv.push_back(word.data());
        argv.push_back(nullptr);
        int fds[2];
        if (::pipe2(fds,O_CLOEXEC)!=0) throw std::runtime_error("cannot create readFilesCommand pipe");
        posix_spawn_file_actions_t actions;
        int error=posix_spawn_file_actions_init(&actions);
        if (!error) {
            error=posix_spawn_file_actions_adddup2(&actions,fds[1],STDOUT_FILENO);
            if (!error) error=posix_spawnp(&child_,argv[0],&actions,nullptr,argv.data(),environ);
            posix_spawn_file_actions_destroy(&actions);
        }
        ::close(fds[1]);
        if (error) {
            ::close(fds[0]);
            throw std::runtime_error("cannot launch readFilesCommand: "+std::string(std::strerror(error)));
        }
        pipe_=fds[0];
    }
    ~Lines() { if (gzip_) gzclose(gzip_); reap(true); }
    bool line(std::string& out) {
        out.clear();
        for (;;) {
            if (begin_==end_ && !refill()) {
                if (out.empty()) return false;
                break;
            }
            const auto p=buffer_.data()+begin_;
            const auto newline=static_cast<const char*>(std::memchr(p,'\n',end_-begin_));
            if (newline) {
                out.append(p,newline-p);
                begin_=newline-buffer_.data()+1;
                break;
            }
            out.append(p,end_-begin_);
            begin_=end_;
        }
        if (!out.empty() && out.back()=='\r') out.pop_back();
        return true;
    }
};

// Decompress and frame each mate independently. Four queued chunks give
// bounded backpressure even for mates with very different compression.
class Lane {
    std::mutex mutex_;
    std::condition_variable_any ready_;
    std::deque<Chunk> queue_;
    std::exception_ptr error_;
    bool done_=false;
    std::jthread reader_;
    void produce(const Path& path,const Command& command,std::uint64_t limit,std::stop_token stop) {
        Lines in(path,command,stop);
        std::string pending,line;
        while (limit && !stop.stop_requested()) {
            Chunk chunk;
            const auto n=std::min<std::uint64_t>(chunk_records,limit);
            chunk.reserve(n);
            while (chunk.size()<n && !stop.stop_requested()) {
                if (pending.empty() && !in.line(pending)) break;
                if (pending.empty() || (pending[0]!='>' && pending[0]!='@'))
                    throw std::runtime_error("invalid FASTA/FASTQ header: "+path.string());
                auto& r=chunk.emplace_back();
                r.header.swap(pending);
                if (r.header[0]=='@') {
                    if (!in.line(r.sequence) || !in.line(line) || line.empty() || line[0]!='+' ||
                        !in.line(r.quality.emplace()) || r.sequence.size()!=r.quality->size())
                        throw std::runtime_error("invalid FASTQ record: "+path.string());
                } else {
                    while (in.line(line)) {
                        if (line.starts_with(">")) { pending.swap(line); break; }
                        r.sequence+=line;
                    }
                    r.quality="*";
                }
            }
            if (chunk.empty()) break;
            limit-=chunk.size();
            std::unique_lock lock(mutex_);
            if (!ready_.wait(lock,stop,[&]{return queue_.size()<4;})) return;
            queue_.push_back(std::move(chunk));
            lock.unlock();
            ready_.notify_all();
        }
    }
public:
    Lane(const Path& path,const Command& cmd,std::uint64_t limit)
        : reader_([this,path,cmd,limit](std::stop_token stop) {
            std::exception_ptr error;
            try { produce(path,cmd,limit,stop); }
            catch (...) { error=std::current_exception(); }
            {
                std::lock_guard lock(mutex_);
                error_=error;
                done_=true;
            }
            ready_.notify_all();
        }) {}
    Chunk pop() {
        std::unique_lock lock(mutex_);
        ready_.wait(lock,[&]{return done_ || !queue_.empty();});
        if (error_) std::rethrow_exception(error_);
        if (queue_.empty()) return {};
        auto chunk=std::move(queue_.front());
        queue_.pop_front();
        lock.unlock();
        ready_.notify_all();
        return chunk;
    }
};

class StreamSource final : public IReadSource {
    InputSpec spec_;
    std::atomic<bool> cancelled_{false};
    std::size_t group_=0;
    std::uint64_t limit_,ordinal_=0,batch_=0;
    unsigned mates_;
    std::vector<std::unique_ptr<Lane>> lanes_;
public:
    explicit StreamSource(const InputSpec& spec)
        : spec_(spec),limit_(spec.readMapNumber.value_or(UINT64_MAX)),mates_(spec.layout==Layout::PE ? 2 : 1) {}
    Status prepareParallel(std::uint64_t,std::uint32_t,std::uint64_t limit) override {
        limit_=std::min(limit_,limit);
        return std::monostate{};
    }
    Result<std::optional<ReadBatch>> next(std::uint64_t) override {
        try {
            while (!cancelled_ && group_<spec_.groups.size() && ordinal_<limit_) {
                const auto& group=spec_.groups[group_];
                const bool barcode=!group.barcode.empty();
                if (lanes_.empty()) {
                    for (unsigned i=0;i<mates_+barcode;++i)
                        lanes_.push_back(std::make_unique<Lane>(i==mates_ ? group.barcode : group.mate_paths[i],
                                                              spec_.readFilesCommand,limit_-ordinal_));
                }
                std::array<Chunk,3> input;
                for (unsigned m=0;m<lanes_.size();++m) {
                    input[m]=lanes_[m]->pop();
                    if (input[m].size()!=input[0].size())
                        throw std::runtime_error("input files have different record counts");
                }
                const auto n=input[0].size();
                if (!n) { lanes_.clear(); ++group_; continue; }
                ReadBatch batch{BatchId{batch_++},{}};
                batch.fragments.reserve(n);
                if (spec_.capture_originals) {
                    batch.originals.first=ordinal_;
                    batch.originals.reads.resize(n);
                }
                if (barcode || spec_.barcode.mate) {
                    batch.barcodes.first=ordinal_;
                    batch.barcodes.reads.reserve(n);
                }
                for (unsigned j=0;j<n;++j) {
                    auto& fragment=batch.fragments.emplace_back();
                    fragment.id={std::uint32_t(group_),ordinal_++};
                    fragment.layout=spec_.layout;
                    fragment.legacy_read_filter='N';
                    fragment.format=input[0][j].header.front()=='>' ? FastxFormat::Fasta : FastxFormat::Fastq;
                    for (unsigned m=0;m<mates_;++m) {
                        if (m && input[m][j].header.front()!=fragment.mates[0]->header.front())
                            throw std::runtime_error("mixed mate formats");
                        fragment.mates[m]=std::move(input[m][j]);
                    }
                    prepareRecord(batch,fragment,spec_.separators,spec_.capture_originals,barcode,spec_.quality_shift,spec_.barcode);
                    if (barcode) {
                        auto& tag=input[mates_][j];
                        if (tag.header.front()!='@') throw std::runtime_error("barcode input requires FASTQ");
                        if (spec_.quality_shift) convertQuality(*tag.quality,spec_.quality_shift);
                        batch.barcodes.reads.push_back({std::move(tag.sequence),std::move(*tag.quality)});
                    }
                }
                return std::optional<ReadBatch>{std::move(batch)};
            }
            return std::optional<ReadBatch>{};
        } catch (const std::exception& e) {
            return Failure{ErrorKind::Input,Stage::Input,{},1,e.what()};
        }
    }
    void cancel() noexcept override { cancelled_=true; }
};

} // namespace

bool requiresStream(const InputSpec& spec) {
    if (!spec.readFilesCommand.empty()) return true;
    for (const auto& group : spec.groups) {
        for (const auto& name : {group.mate_paths[0],group.mate_paths[1],group.barcode}) {
            if (name.empty()) continue;
            if (name=="-" || name=="/dev/stdin" || (std::filesystem::exists(name) && !std::filesystem::is_regular_file(name))) return true;
            std::ifstream input(name,std::ios::binary);
            const auto initial=input.peek();
            if (initial=='>' || initial==0x1f) return true;
        }
    }
    return false;
}

Result<std::unique_ptr<IReadSource>> openStream(const InputSpec& spec) {
    return std::unique_ptr<IReadSource>(std::make_unique<StreamSource>(spec));
}

} // namespace krinon::star2711b
