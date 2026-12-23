#include "parallel_stream.hpp"
#include "record.hpp"
#include "stream_input.hpp"

#include <algorithm>
#include <array>
#include <condition_variable>
#include <cstring>
#include <deque>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <stop_token>
#include <string_view>
#include <thread>

namespace krinon::star2711b {
namespace {
using Path=std::filesystem::path;
constexpr unsigned chunk_records=1024;
constexpr std::size_t payload_bytes=1u<<20;
constexpr std::size_t prefix_bytes=512u<<10;
constexpr std::size_t block_bytes=prefix_bytes+payload_bytes;
constexpr std::size_t queue_blocks=32;

// The source owns this pool until all readers and their queued chunks are gone.
// Recycle ordinary blocks when the last worker finishes copying their records.
class BlockPool {
    std::mutex mutex_;
    std::array<std::unique_ptr<char[]>,16> free_;
    unsigned count_=0;
public:
    std::shared_ptr<char[]> acquire() {
        std::unique_ptr<char[]> bytes;
        {
            std::lock_guard lock(mutex_);
            if (count_) bytes=std::move(free_[--count_]);
        }
        if (!bytes) bytes=std::make_unique_for_overwrite<char[]>(block_bytes);
        return {bytes.release(),[this](char* p) {
            std::unique_ptr<char[]> returned(p);
            std::lock_guard lock(mutex_);
            if (count_<free_.size()) free_[count_++]=std::move(returned);
        }};
    }
};

struct Chunk {
    std::shared_ptr<const char[]> block;
    std::string_view bytes;
    unsigned count=0;

    std::string_view line() {
        const auto end=bytes.find('\n');
        auto result=bytes.substr(0,end);
        bytes.remove_prefix(end==bytes.npos ? bytes.size() : end+1);
        if (result.ends_with('\r')) result.remove_suffix(1);
        return result;
    }

    void read(RawMate& mate,const Path& path) {
        mate.header=line();
        if (mate.header.front()=='>') {
            while (!bytes.empty() && !bytes.starts_with('>')) mate.sequence+=line();
            mate.quality="*";
        } else {
            mate.sequence=line();
            const auto plus=line();
            mate.quality.emplace(line());
            if (!plus.starts_with('+') || mate.sequence.size()!=mate.quality->size())
                throw std::runtime_error("invalid FASTQ record: "+path.string());
        }
    }
};

struct Block {
    std::shared_ptr<char[]> data;
    std::size_t size=0;
};
struct Cancelled {};

// Each input thread only reads and decompresses. The queue holds up to
// 32 MiB of payload plus room for unfinished batches at the front of blocks.
class Lane {
    std::mutex mutex_;
    std::condition_variable_any ready_;
    std::deque<Block> queue_;
    std::exception_ptr error_;
    bool done_=false;
    std::stop_token stop_;
    std::jthread reader_;

    void produce(const Path& path,BlockPool& pool,unsigned decoders) {
        StreamInput input(path,decoders,stop_);
        while (!stop_.stop_requested()) {
            auto block=pool.acquire();
            const auto size=input.read(block.get()+prefix_bytes,payload_bytes);
            if (!size) return;
            std::unique_lock lock(mutex_);
            if (!ready_.wait(lock,stop_,[&]{return queue_.size()<queue_blocks;})) return;
            queue_.push_back({std::move(block),size});
            lock.unlock();
            ready_.notify_one();
        }
    }

public:
    Lane(const Path& path,BlockPool& pool,std::stop_token stop,unsigned decoders)
        :stop_(stop),reader_([this,&path,&pool,decoders] {
            std::exception_ptr error;
            try { produce(path,pool,decoders); }
            catch (...) { error=std::current_exception(); }
            {
                std::lock_guard lock(mutex_);
                error_=error;
                done_=true;
            }
            ready_.notify_all();
        }) {}

    Block pop() {
        std::unique_lock lock(mutex_);
        if (!ready_.wait(lock,stop_,[&]{return done_ || !queue_.empty();}) || stop_.stop_requested())
            throw Cancelled{};
        if (queue_.empty()) {
            if (error_) std::rethrow_exception(error_);
            return {};
        }
        auto block=std::move(queue_.front());
        queue_.pop_front();
        lock.unlock();
        ready_.notify_one();
        return block;
    }
};

// Only the worker claiming the next pair of ranges advances these cursors.
// Once published, each range stays immutable until its last worker is done.
class Framer {
    const Path& path_;
    Lane lane_;
    std::shared_ptr<char[]> block_;
    std::size_t first_=0,pos_=0,end_=0,capacity_=0;
    bool eof_=false;

    bool refill() {
        if (eof_) return false;
        auto next=lane_.pop();
        if (!next.size) {
            eof_=true;
            return false;
        }
        const auto keep=end_-first_;
        if (keep<=prefix_bytes) {
            // Leave the new payload in place. Only copy the unfinished batch.
            if (keep) std::memcpy(next.data.get()+prefix_bytes-keep,block_.get()+first_,keep);
            block_=std::move(next.data);
            first_=prefix_bytes-keep;
            pos_=prefix_bytes;
            capacity_=block_bytes;
        } else {
            // Long records may span many blocks. Grow geometrically and append
            // the incoming payload without rescanning the lines already seen.
            if (capacity_-end_<next.size) {
                capacity_=std::max(2*keep,keep+next.size);
                auto large=std::make_shared_for_overwrite<char[]>(capacity_);
                std::memcpy(large.get(),block_.get()+first_,keep);
                block_=std::move(large);
                first_=0;
                pos_=keep;
            }
            std::memcpy(block_.get()+pos_,next.data.get()+prefix_bytes,next.size);
        }
        end_=pos_+next.size;
        return true;
    }

    bool available() { return pos_<end_ || refill(); }

    void skipLine() {
        do {
            const auto* nl=static_cast<const char*>(std::memchr(block_.get()+pos_,'\n',end_-pos_));
            if (nl) {
                pos_=nl-block_.get()+1;
                return;
            }
            pos_=end_;
        } while (refill());
    }

public:
    Framer(const Path& path,BlockPool& pool,std::stop_token stop,unsigned decoders)
        :path_(path),lane_(path,pool,stop,decoders) {}

    Chunk next(unsigned target) {
        first_=pos_;
        unsigned count=0;
        while (count<target && available()) {
            if (block_[pos_]=='@') {
                skipLine();
                for (unsigned i=0;i<3;++i) {
                    if (!available()) throw std::runtime_error("invalid FASTQ record: "+path_.string());
                    skipLine();
                }
            } else if (block_[pos_]=='>') {
                do { skipLine(); } while (available() && block_[pos_]!='>');
            } else throw std::runtime_error("invalid FASTA/FASTQ header: "+path_.string());
            ++count;
        }
        if (!count) return {};
        return {block_,{block_.get()+first_,pos_-first_},count};
    }
};

class ParallelStream final : public IReadSource {
    const InputSpec spec_;
    const unsigned mates_;
    std::mutex mutex_;
    std::stop_source stop_;
    std::size_t group_=0;
    unsigned workers_=1;
    std::uint64_t limit_,ordinal_=0,batch_=0;
    BlockPool pool_;
    std::array<std::optional<Framer>,3> framers_;

public:
    explicit ParallelStream(const InputSpec& spec)
        :spec_(spec),mates_(spec.layout==Layout::PE ? 2 : 1),limit_(spec.readMapNumber.value_or(UINT64_MAX)) {}
    ~ParallelStream() override { cancel(); }
    void cancel() noexcept override { stop_.request_stop(); }
    bool concurrentReads() const noexcept override { return true; }
    Status prepareParallel(std::uint64_t,std::uint32_t workers,std::uint64_t limit) override {
        workers_=workers;
        limit_=std::min(limit_,limit);
        return std::monostate{};
    }

    Result<std::optional<ReadBatch>> next(std::uint64_t) override {
        std::unique_lock lock(mutex_);
        try {
            while (!stop_.stop_requested() && group_<spec_.groups.size() && ordinal_<limit_) {
                const auto& group=spec_.groups[group_];
                const bool barcode=!group.barcode.empty();
                const auto files=mates_+barcode;
                if (!framers_[0]) {
                    // Limit additional inflater threads across the active files.
                    const auto decoders=std::clamp(workers_/(4u*files),1u,4u);
                    for (unsigned m=0;m<files;++m)
                        framers_[m].emplace(m==mates_ ? group.barcode : group.mate_paths[m],
                                            pool_,stop_.get_token(),decoders);
                }
                const auto target=std::min<std::uint64_t>(chunk_records,limit_-ordinal_);
                std::array<Chunk,3> input;
                for (unsigned m=0;m<files;++m) {
                    input[m]=framers_[m]->next(target);
                    if (stop_.stop_requested()) return std::optional<ReadBatch>{};
                    if (input[m].count!=input[0].count)
                        throw std::runtime_error("input files have different record counts");
                }
                const auto n=input[0].count;
                if (!n) {
                    for (auto& framer:framers_) framer.reset();
                    ++group_;
                    continue;
                }
                // Assign paired ranges in input order. Workers keep their own
                // block references even after the source moves to another group.
                const auto file_group=static_cast<std::uint32_t>(group_);
                const auto first=ordinal_;
                ordinal_+=n;
                // Stop byte prefetch at the limit. The claimed batch still
                // owns its blocks and must be delivered in full.
                if (ordinal_==limit_) stop_.request_stop();
                ReadBatch batch{BatchId{batch_++},{}};
                lock.unlock();

                batch.fragments.reserve(n);
                if (spec_.capture_originals) {
                    batch.originals.first=first;
                    batch.originals.reads.resize(n);
                }
                if (barcode || spec_.barcode.mate) {
                    batch.barcodes.first=first;
                    batch.barcodes.reads.reserve(n);
                }
                for (unsigned i=0;i<n;++i) {
                    auto& fragment=batch.fragments.emplace_back();
                    fragment.id={file_group,first+i};
                    fragment.layout=spec_.layout;
                    fragment.legacy_read_filter='N';
                    for (unsigned m=0;m<mates_;++m)
                        input[m].read(fragment.mates[m].emplace(),group.mate_paths[m]);
                    const auto marker=fragment.mates[0]->header.front();
                    if (mates_==2 && fragment.mates[1]->header.front()!=marker)
                        throw std::runtime_error("mixed mate formats");
                    fragment.format=marker=='>' ? FastxFormat::Fasta : FastxFormat::Fastq;
                    prepareRecord(batch,fragment,spec_.separators,spec_.capture_originals,barcode,
                                  spec_.quality_shift,spec_.barcode);
                    if (barcode) {
                        RawMate tag;
                        input[mates_].read(tag,group.barcode);
                        if (tag.header.front()!='@') throw std::runtime_error("barcode input requires FASTQ");
                        if (spec_.quality_shift) convertQuality(*tag.quality,spec_.quality_shift);
                        batch.barcodes.reads.push_back({std::move(tag.sequence),std::move(*tag.quality)});
                    }
                }
                return std::optional<ReadBatch>{std::move(batch)};
            }
            return std::optional<ReadBatch>{};
        } catch (const Cancelled&) {
            return std::optional<ReadBatch>{};
        } catch (const std::exception& e) {
            cancel();
            return Failure{ErrorKind::Input,Stage::Input,{},1,e.what()};
        }
    }
};

} // namespace

Result<std::unique_ptr<IReadSource>> openParallelStream(const InputSpec& spec) {
    return std::unique_ptr<IReadSource>(std::make_unique<ParallelStream>(spec));
}

} // namespace krinon::star2711b
