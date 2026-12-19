#pragma once

#include "barcode.hpp"
#include "../common/temporary_file.hpp"

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <type_traits>

namespace krinon::star2711b::solo {

template<class T>
struct Pending {
    T hit;
    std::array<char,31> cb,quality;
    Pending()=default;
    Pending(T h,const BarcodeRead& read,const SoloOptions& options) : hit(h) {
        const auto offset=options.cb_start-1;
        const auto n=std::min<std::size_t>(options.cb_len,read.sequence.size()-
            std::min<std::size_t>(read.sequence.size(),offset));
        cb.fill('N');
        quality.fill('H');
        if (n) {
            std::copy_n(read.sequence.data()+offset,n,cb.data());
            std::copy_n(read.quality.data()+offset,n,quality.data());
        }
    }
    std::uint64_t resolve(const Barcodes& barcodes,unsigned len) const {
        return barcodes.resolve({cb.data(),len},{quality.data(),len});
    }
};
constexpr std::size_t partitionCount=128;
inline std::size_t partitionIndex(std::uint64_t cell) {
    return (cell*11400714819323198485ull)>>57;
}
constexpr auto requires_exact=std::uint64_t{1}<<63;

// Use anonymous files only after a partition fills. The common case keeps
// one compact record for each molecule, without FASTQ or alignment strings.
template<class T>
class Partition {
    static_assert(std::is_trivially_copyable_v<T>);
    static constexpr std::size_t capacity=(1<<20)/sizeof(T);
    std::mutex mutex_;
    TemporaryFile file_;
    std::size_t saved_=0;
    std::vector<T> buffer_;
public:
    void push(const T& hit) {
        std::lock_guard lock(mutex_);
        if (buffer_.size()==capacity) {
            if (!file_) file_.reset(std::tmpfile());
            if (!file_ || std::fwrite(buffer_.data(),sizeof(T),capacity,file_.get())!=capacity)
                throw std::runtime_error("cannot spill single-cell records");
            saved_+=capacity;
            buffer_.clear();
        }
        buffer_.push_back(hit);
    }
    template<class Consume>
    void drain(Consume consume) {
        if (file_) {
            if (std::fseek(file_.get(),0,SEEK_SET)) throw std::runtime_error("cannot rewind single-cell records");
            std::vector<T> chunk(capacity);
            for (std::size_t i=0;i<saved_;i+=capacity) {
                if (std::fread(chunk.data(),sizeof(T),capacity,file_.get())!=capacity)
                    throw std::runtime_error("cannot read single-cell records");
                consume(chunk);
            }
            file_.reset();
        }
        consume(buffer_);
        saved_=0;
        // Drop each completed partition's tail before building the matrix.
        // Otherwise every spilled partition holds on to its final allocation.
        std::vector<T>().swap(buffer_);
    }
    std::vector<T> take() {
        if (!file_) {
            std::vector<T> result;
            result.swap(buffer_);
            return result;
        }
        std::vector<T> result;
        result.reserve(saved_+buffer_.size());
        drain([&](const auto& part){result.insert(result.end(),part.begin(),part.end());});
        return result;
    }
};

inline void increment(std::uint64_t& x,std::uint64_t delta=1) {
    std::atomic_ref(x).fetch_add(delta,std::memory_order_relaxed);
}

} // namespace krinon::star2711b::solo
