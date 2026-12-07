#pragma once
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
#include <chrono>
#include <cstdint>
namespace krinon::star2711b {
// Local synchronous scopes only: never keep this timer across co_await.
class InterleavedDiagnosticTimer {
    using Clock=std::chrono::steady_clock;
    std::uint64_t* total_; Clock::time_point start_{};
public:
    explicit InterleavedDiagnosticTimer(std::uint64_t* total,std::uint64_t* scopes=nullptr):total_(total){
        if(total_){start_=Clock::now();if(scopes)++*scopes;}
    }
    ~InterleavedDiagnosticTimer(){stop();}
    void stop()noexcept{if(total_){*total_+=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start_).count();total_=nullptr;}}
};
}
#endif
