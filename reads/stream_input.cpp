#include "stream_input.hpp"
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <stdexcept>

#ifdef KRINON_HAVE_ISAL
#include <isa-l/igzip_lib.h>
#include <array>
#include <cstdio>
#else
#include <zlib.h>
#endif

#ifdef KRINON_HAVE_RAPIDGZIP
#include <filereader/Standard.hpp>
#include <rapidgzip/ParallelGzipReader.hpp>
#endif

namespace krinon::star2711b {
namespace {

struct NativeInput {
    const std::filesystem::path name;
#ifdef KRINON_HAVE_ISAL
    struct Close { void operator()(std::FILE* f) const { std::fclose(f); } };
    std::unique_ptr<std::FILE,Close> file;
    std::array<std::uint8_t, 256 * 1024> input;
    inflate_state state{};
    bool compressed, finished=false;

    explicit NativeInput(const std::filesystem::path& path)
        : name(path), file(std::fopen(path.c_str(),"rb")) {
        if (!file) throw std::runtime_error("cannot open input "+name.string());
        isal_inflate_init(&state);
        state.crc_flag=ISAL_GZIP;
        refill();
        compressed=magic();
    }
    bool magic() const {
        return state.avail_in>=2 && state.next_in[0]==0x1f && state.next_in[1]==0x8b;
    }
    void refill() {
        const auto left=state.avail_in;
        if (left) std::memmove(input.data(),state.next_in,left);
        state.next_in=input.data();
        state.avail_in+=std::fread(input.data()+left,1,input.size()-left,file.get());
        if (std::ferror(file.get())) throw std::runtime_error("cannot read "+name.string());
    }
    std::size_t read(char* out, std::size_t size) {
        if (!compressed) {
            const auto take=std::min<std::size_t>(state.avail_in,size);
            if (take) {
                std::memcpy(out,state.next_in,take);
                state.avail_in-=take;
                state.next_in+=take;
                return take;
            }
            const auto n=std::fread(out,1,size,file.get());
            if (std::ferror(file.get())) throw std::runtime_error("cannot read "+name.string());
            return n;
        }
        if (finished) return 0;
        // ISAL_GZIP consumes the wrapper, validates CRC and length, and
        // leaves the following member in next_in. Never use 32-bit total_out
        // as the file position: a single FASTQ member can exceed 4 GiB.
        std::size_t used=0;
        while (used<size) {
            if (!state.avail_in && !std::feof(file.get())) refill();
            const auto prev=state.avail_in;
            const auto room=std::min<std::size_t>(size-used,UINT32_MAX);
            state.next_out=reinterpret_cast<std::uint8_t*>(out+used);
            state.avail_out=room;
            const auto result=isal_inflate(&state);
            used+=room-state.avail_out;
            if (result!=ISAL_DECOMP_OK) {
                throw std::runtime_error("invalid or truncated gzip stream: "+name.string());
            }
            if (state.block_state==ISAL_BLOCK_FINISH) {
                if (state.avail_in<2) refill();
                // gzread ignores trailing non-gzip data.
                if (!magic()) { finished=true; break; }
                auto* next=state.next_in;
                const auto left=state.avail_in;
                isal_inflate_init(&state);
                state.crc_flag=ISAL_GZIP;
                state.next_in=next;
                state.avail_in=left;
            } else if (prev==state.avail_in && room==state.avail_out) {
                if (std::feof(file.get()) || prev==input.size()) {
                    throw std::runtime_error("invalid or truncated gzip stream: "+name.string());
                }
                refill();
            }
        }
        return used;
    }
#else
    gzFile file;
    explicit NativeInput(const std::filesystem::path& path):name(path),file(gzopen(path.c_str(),"rb")) {
        if (!file) throw std::runtime_error("cannot open input "+name.string());
        gzbuffer(file,262144);
    }
    ~NativeInput() { gzclose(file); }
    std::size_t read(char* out,std::size_t size) {
        const int n=gzread(file,out,std::min<std::size_t>(size,INT32_MAX));
        int code=Z_OK;
        gzerror(file,&code);
        if (n<0 || (code!=Z_OK && code!=Z_STREAM_END))
            throw std::runtime_error("invalid or truncated gzip stream: "+name.string());
        return n;
    }
#endif
};

} // namespace

struct StreamInput::State {
    NativeInput native;
    std::stop_token stop;

#ifdef KRINON_HAVE_RAPIDGZIP
    using Parallel=rapidgzip::ParallelGzipReader<>;
    std::unique_ptr<Parallel> parallel;
    std::uint64_t file_bits=0,next_bit=0,delivered=0;
    bool final_footer=false;

    void startParallel(unsigned decoders) {
        auto file=std::make_unique<rapidgzip::StandardFileReader>(native.name);
        const auto bytes=file->size().value_or(0);
        if (bytes<(4u<<20)) return;
        char header[1024];
        // Use the native decoder for FHCRC, extra fields (including BGZF),
        // reserved flags, and headers too long to inspect in one read.
        if (file->read(header,sizeof(header))!=sizeof(header) ||
            std::memcmp(header,"\x1f\x8b\x08",3)!=0 || (header[3]&0xe6)) return;
        std::size_t start=10;
        for (const auto flag:{8,16}) { // original name, comment
            if (!(header[3]&flag)) continue;
            const auto* end=static_cast<const char*>(std::memchr(header+start,0,sizeof(header)-start));
            if (!end) return;
            start=end-header+1;
        }
        next_bit=start*8;
        file->seek(0);
        file_bits=bytes*8;
        auto reader=std::make_unique<Parallel>(std::move(file),decoders,1u<<20);
        reader->setKeepIndex(false);
        reader->setCRC32Enabled(true);
        parallel=std::move(reader);
    }

    std::size_t readParallel(char* out,std::size_t size) {
        return parallel->read([this,&out](const auto& chunk,std::size_t offset,std::size_t count) {
            // A decoder can omit chunks producing no output. Replay through
            // the native decoder if any encoded range was skipped.
            if (!offset) {
                if (chunk->encodedOffsetInBits!=next_bit)
                    throw std::runtime_error("discontinuous gzip input");
                next_bit=chunk->encodedEndOffsetInBits;
            }
            // A footer before physical EOF can introduce another member,
            // including an empty one whose checksum still needs verification.
            for (const auto& footer:chunk->footers) {
                if (footer.blockBoundary.encodedOffset!=file_bits)
                    throw std::runtime_error("gzip member ends before file end");
                final_footer=true;
            }
            using rapidgzip::deflate::DecodedData;
            for (auto it=DecodedData::Iterator(*chunk,offset,count);static_cast<bool>(it);++it) {
                const auto& [buffer,length]=*it;
                std::memcpy(out,buffer,length);
                out+=length;
            }
        },size);
    }
#endif

    State(const std::filesystem::path& path,unsigned decoders,std::stop_token token)
        : native(path),stop(token) {
#ifdef KRINON_HAVE_RAPIDGZIP
        if (decoders>=2 && !stop.stop_requested()) {
            try { startParallel(decoders); }
            catch (...) { /* The native reader is still at the beginning. */ }
        }
#else
        (void)decoders;
#endif
    }

    std::size_t read(char* out,std::size_t size) {
        if (!size || stop.stop_requested()) return 0;
#ifdef KRINON_HAVE_RAPIDGZIP
        if (parallel) {
            try {
                const auto n=readParallel(out,size);
                if (final_footer || (n && !parallel->eof())) {
                    delivered+=n;
                    return n;
                }
            } catch (...) { /* Replay also handles non-standard decoder exceptions. */ }

            // Missing final footer, another member, or decoder failure. Discard
            // any partial writes from this call and replay only prior deliveries.
            parallel.reset();
            while (delivered) {
                if (stop.stop_requested()) return 0;
                const auto n=native.read(out,std::min<std::uint64_t>(size,delivered));
                if (!n) throw std::runtime_error("unexpected EOF replaying "+native.name.string());
                delivered-=n;
            }
        }
#endif
        return stop.stop_requested() ? 0 : native.read(out,size);
    }
};

StreamInput::StreamInput(const std::filesystem::path& path,unsigned decoders,std::stop_token stop)
    :state_(std::make_unique<State>(path,decoders,stop)) {}
StreamInput::~StreamInput()=default;
std::size_t StreamInput::read(char* out,std::size_t size) { return state_->read(out,size); }

} // namespace krinon::star2711b
