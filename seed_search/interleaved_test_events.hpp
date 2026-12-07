#pragma once
// Only the dedicated oracle library defines this macro. The production scalar
// source expands directly to longest(), with no branch, clock or trace object.
#ifdef KRINON_INTERLEAVE_TEST_EVENTS
#include <array>
#include <vector>
namespace krinon::star2711b::test_events {
struct Event {
    unsigned kind;
    std::vector<BaseCode> query;
    std::array<std::uint64_t,8> fields{};
    bool operator==(const Event&)const=default;
};
inline thread_local std::vector<Event>* active=nullptr;
inline thread_local std::uint64_t branches=0;
enum Branch:std::uint64_t {Short=1,Missing=2,Singleton=4,Samples=8,DuplicateSample=16,KnownDomain=32,Tie=64,LcpLeft=128,LcpRight=256,Truncated=512};
inline void request(std::span<const BaseCode> q){if(active)active->push_back({0,{q.begin(),q.end()},{}});}
inline void result(std::uint64_t n,std::uint64_t b,std::uint64_t e){if(active)active->push_back({1,{}, {n,b,e}});}
inline void stored(std::uint64_t n,std::uint64_t b,std::uint64_t e,std::uint64_t offset,unsigned direction,MateId mate,std::size_t before){if(active)active->push_back({2,{}, {n,b,e,offset,direction,unsigned(mate),before}});}
inline void prefixes(std::uint64_t n,std::uint64_t b,std::uint64_t e,std::uint64_t length,std::uint64_t stride,std::size_t count){if(active)active->push_back({3,{}, {n,b,e,length,stride,count}});}
}
#define KRINON_NATURAL_LOOKUP(q) ([&]{const auto event_query=(q);test_events::request(event_query);const auto event_match=longest(event_query);test_events::result(event_match.length,event_match.suffixes.begin,event_match.suffixes.end);return event_match;}())
#define KRINON_LOOKUP_REQUEST(q) test_events::request(q)
#define KRINON_LOOKUP_RESULT(n,b,e) test_events::result(n,b,e)
#define KRINON_LOOKUP_SITE(n) do {if(test_events::active)test_events::active->push_back({4,{}, {n}});}while(0)
#define KRINON_STORE_EVENT(...) test_events::stored(__VA_ARGS__)
#define KRINON_PREFIX_EVENT(...) test_events::prefixes(__VA_ARGS__)
#define KRINON_LOOKUP_BRANCH(b) (test_events::branches|=test_events::b)
#else
#define KRINON_NATURAL_LOOKUP(q) longest(q)
#define KRINON_LOOKUP_REQUEST(q) ((void)0)
#define KRINON_LOOKUP_RESULT(n,b,e) ((void)0)
#define KRINON_LOOKUP_SITE(n) ((void)0)
#define KRINON_STORE_EVENT(...) ((void)0)
#define KRINON_PREFIX_EVENT(...) ((void)0)
#define KRINON_LOOKUP_BRANCH(b) ((void)0)
#endif
