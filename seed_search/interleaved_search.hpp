#pragma once
#include "krinon_search.hpp"
#include "anchor_unique.hpp"
#include <coroutine>
#include <cstddef>
#include <exception>
#include <utility>
namespace krinon::star2711b {
// Stable storage owned by one lane. A natural read has one coroutine, never a
// coroutine/allocation per binary-search probe. The old scalar path is untouched.
struct alignas(64) InterleavedFrame {
    static constexpr std::size_t capacity=4096;
    std::byte bytes[capacity];
    std::size_t used=0;
    bool active=false;
};
struct InterleavedMatch { std::uint64_t length=0; SuffixInterval suffixes{}; };
class InterleavedLookup;
class InterleavedSearchTask {
public:
    struct promise_type {
        template<class... Args> promise_type(const KrinonSeedSearch&,InterleavedFrame& f,Args&&...):frame(&f){}
        ~promise_type(){frame->active=false;}
        InterleavedFrame* frame;
        InterleavedLookup* pending=nullptr;
        Status result{};
        template<class... Args> static void* operator new(std::size_t n,
            const KrinonSeedSearch&,InterleavedFrame& frame,Args&&...) noexcept {
            if(frame.active || n>InterleavedFrame::capacity)return nullptr;
            frame.used=n;frame.active=true;return frame.bytes;
        }
        static void operator delete(void*,std::size_t) noexcept {}
        static InterleavedSearchTask get_return_object_on_allocation_failure() noexcept {return {};}
        InterleavedSearchTask get_return_object() noexcept;
        std::suspend_always initial_suspend()const noexcept{return {};}
        std::suspend_always final_suspend()const noexcept{return {};}
        void return_value(Status value){result=std::move(value);pending=nullptr;}
        void unhandled_exception(){throw;}
    };
    using Handle=std::coroutine_handle<promise_type>;
    InterleavedSearchTask()=default;
    explicit InterleavedSearchTask(Handle h):handle_(h){}
    InterleavedSearchTask(const InterleavedSearchTask&)=delete;
    InterleavedSearchTask& operator=(const InterleavedSearchTask&)=delete;
    InterleavedSearchTask(InterleavedSearchTask&& other)noexcept:handle_(std::exchange(other.handle_,{})){}
    InterleavedSearchTask& operator=(InterleavedSearchTask&& other)noexcept {
        if(this!=&other){reset();handle_=std::exchange(other.handle_,{});}return *this;
    }
    ~InterleavedSearchTask(){reset();}
    void reset()noexcept{if(handle_)handle_.destroy();handle_={};}
    explicit operator bool()const noexcept{return bool(handle_);}
    bool done()const noexcept{return handle_&&handle_.done();}
    void advance();
    const Status& result()const{return handle_.promise().result;}
private:Handle handle_{};
};
// Each advance is one dependency stage. Byte comparison and short contiguous
// sample/LCP scans stay local loops. No per-probe indirect calls or allocation.
class InterleavedLookup {
public:
    InterleavedLookup(const KrinonSeedSearch&,std::span<const BaseCode>);
    bool advance();
    InterleavedMatch result()const noexcept{return result_;}
    bool await_ready()const noexcept{return false;}
    void await_suspend(InterleavedSearchTask::Handle h)noexcept{h.promise().pending=this;}
    KrinonSeedSearch::Match await_resume()const noexcept{return {result_.length,result_.suffixes};}
    static InterleavedMatch scalarOracle(const KrinonSeedSearch&,std::span<const BaseCode>);
private:
    enum class Phase { Directory, Absent, Sample, Rank, Text, Lcp, Done };
    enum class Probe { Singleton, Middle, Left, Right };
    const KrinonSeedSearch* owner_;
    std::span<const BaseCode> query_;
    Phase phase_=Phase::Directory;Probe probe_{};
    InterleavedMatch result_{};
    SuffixInterval domain_{},search_{};
    std::uint64_t code_=0,known_=0,low_=0,high_=0,left_equal_=0,right_equal_=0;
    std::uint64_t rank_=0,equal_=0,best_rank_=0,best_length_=0,absent_first_=0,absent_last_=0;
    unsigned k_=0,key_length_=0;
    const std::uint8_t* text_=nullptr;
    void requestRank(Probe,std::uint64_t,std::uint64_t);
    void bracket();
    void finish(std::uint64_t,SuffixInterval);
    void requestLcp();
};
}
