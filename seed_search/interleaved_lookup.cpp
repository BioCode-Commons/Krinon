#include "interleaved_search.hpp"
#include "interleaved_test_events.hpp"
#include <algorithm>
namespace krinon::star2711b {
InterleavedSearchTask InterleavedSearchTask::promise_type::get_return_object()noexcept{return InterleavedSearchTask{Handle::from_promise(*this)};}
void InterleavedSearchTask::advance(){
    if(!handle_||handle_.done())return;
    auto& p=handle_.promise();
    if(p.pending&&!p.pending->advance())return;
    p.pending=nullptr;handle_.resume();
}
InterleavedLookup::InterleavedLookup(const KrinonSeedSearch& search,std::span<const BaseCode> query):owner_(&search),query_(query){
    KRINON_LOOKUP_REQUEST(query);
    k_=search.extension_->config().kmer_bases;
    key_length_=std::min<std::size_t>(query.size(),k_);
    for(unsigned i=0;i<key_length_;++i)code_=(code_<<2)|unsigned(query[i]);
    code_<<=2*(k_-key_length_);
    domain_={0,search.index_->suffixArray().size()};search_=domain_;
    search.extension_->prefetchEntry(code_);
}
InterleavedMatch InterleavedLookup::scalarOracle(const KrinonSeedSearch& s,std::span<const BaseCode> q){const auto m=s.longest(q);return {m.length,m.suffixes};}
void InterleavedLookup::finish(std::uint64_t n,SuffixInterval interval){KRINON_LOOKUP_RESULT(n,interval.begin,interval.end);result_={n,interval};phase_=Phase::Done;}
void InterleavedLookup::requestRank(Probe probe,std::uint64_t rank,std::uint64_t equal){
    probe_=probe;rank_=rank;equal_=equal;phase_=Phase::Rank;
    owner_->index_->suffixArray().prefetchRank(rank);
}
void InterleavedLookup::bracket(){
    if(high_-low_>1)requestRank(Probe::Middle,low_+(high_-low_)/2,std::min(left_equal_,right_equal_));
    else requestRank(Probe::Left,low_,left_equal_);
}
void InterleavedLookup::requestLcp(){
    if(!best_length_){finish(0,{});return;}
    if(known_&&best_length_==known_){KRINON_LOOKUP_BRANCH(KnownDomain);finish(best_length_,domain_);return;}
    phase_=Phase::Lcp;
    __builtin_prefetch(owner_->lcp_+best_rank_,0,1);
    if(best_rank_+1<domain_.end)__builtin_prefetch(owner_->lcp_+best_rank_+1,0,1);
}
bool InterleavedLookup::advance(){
    const auto& s=*owner_;const auto& sa=s.index_->suffixArray();
    switch(phase_){
    case Phase::Directory:{
        const auto d=s.extension_->entry(code_);
        if(key_length_<k_||!d.count){
            if(key_length_<k_)KRINON_LOOKUP_BRANCH(Short);else KRINON_LOOKUP_BRANCH(Missing);
            best_length_=std::min(key_length_,d.prefix);
            if(!best_length_){finish(0,{});break;}
            const auto shift=2*(k_-best_length_);
            absent_first_=(code_>>shift)<<shift;absent_last_=absent_first_|((1ULL<<shift)-1);
            s.extension_->prefetchEntry(absent_first_);s.extension_->prefetchEntry(absent_last_);phase_=Phase::Absent;break;
        }
        known_=k_;domain_=search_={d.begin,d.begin+d.count};
        if(query_.size()==k_){finish(k_,domain_);break;}
        if(d.count==1){KRINON_LOOKUP_BRANCH(Singleton);requestRank(Probe::Singleton,d.begin,k_);break;}
        if(d.count>s.extension_->config().samples_per_bucket){KRINON_LOOKUP_BRANCH(Samples);
            __builtin_prefetch(s.extension_->sampleBucket(code_).data,0,1);phase_=Phase::Sample;break;
        }
        low_=search_.begin;high_=search_.end-1;left_equal_=right_equal_=known_;bracket();break;
    }
    case Phase::Absent:{
        const auto left=s.extension_->entry(absent_first_),right=s.extension_->entry(absent_last_);
        const auto begin=left.begin;auto end=right.begin+std::max<std::uint64_t>(right.count,1);
        if(end-begin<=s.config_.seedMultimapNmax)while(end<sa.size()&&s.lcp_[end]>=best_length_){++end;if(end-begin>s.config_.seedMultimapNmax){KRINON_LOOKUP_BRANCH(Truncated);break;}}
        finish(best_length_,{begin,end});break;
    }
    case Phase::Sample:{
        // Same 16-sample bounds, including duplicate samples and inclusive right.
        const auto sampled=s.extension_->sampleBucket(code_);const auto samples=s.extension_->config().samples_per_bucket;
#ifdef KRINON_INTERLEAVE_TEST_EVENTS
        for(unsigned i=1;i<samples;++i)if(sampled[i]==sampled[i-1])KRINON_LOOKUP_BRANCH(DuplicateSample);
#endif
        const auto n=std::min<std::size_t>(16,query_.size()-k_);std::uint64_t tail=0;
        for(unsigned i=0;i<n;++i)tail=(tail<<2)|unsigned(query_[k_+i]);
        const auto shift=2*(16-n);const auto low_code=tail<<shift;const auto high_code=low_code|((1ULL<<shift)-1);
        unsigned left=0,right=samples;
        while(right-left>1){const auto middle=left+(right-left)/2;const auto value=sampled[middle];
            if(value<low_code)left=middle;else if(value>high_code)right=middle;else{
                if(n==16){left=right=middle;while(left&&sampled[left]==low_code)--left;while(right<samples&&sampled[right]==high_code)++right;break;}
                auto bound=middle;while(bound-left>1){const auto p=left+(bound-left)/2;const auto v=sampled[p];if(v<low_code)left=p;else if(v>low_code)bound=p;else{left=p;while(left&&sampled[left]==low_code)--left;break;}}
                bound=middle;while(right-bound>1){const auto p=bound+(right-bound)/2;const auto v=sampled[p];if(v<high_code)bound=p;else if(v>high_code)right=p;else{right=p;while(right<samples&&sampled[right]==high_code)++right;break;}}break;
            }
        }
        const auto count=domain_.end-domain_.begin;search_.begin=domain_.begin+left*count/samples;
        search_.end=right==samples?domain_.end:domain_.begin+right*count/samples+1;
        low_=search_.begin;high_=search_.end-1;left_equal_=right_equal_=known_;bracket();break;
    }
    case Phase::Rank:
        text_=s.genome_.get()+sa[rank_];__builtin_prefetch(text_+equal_,0,1);phase_=Phase::Text;break;
    case Phase::Text:{
        while(equal_<query_.size()&&text_[equal_]==static_cast<std::uint8_t>(query_[equal_]))++equal_;
        if(probe_==Probe::Singleton){finish(equal_,domain_);break;}
        if(probe_==Probe::Middle){
            if(equal_==query_.size()){best_length_=equal_;best_rank_=rank_;requestLcp();break;}
            if(text_[equal_]<static_cast<std::uint8_t>(query_[equal_])){low_=rank_;left_equal_=equal_;}else{high_=rank_;right_equal_=equal_;}
            bracket();break;
        }
        if(probe_==Probe::Left){left_equal_=equal_;if(equal_==query_.size()){best_length_=equal_;best_rank_=low_;requestLcp();}else requestRank(Probe::Right,high_,right_equal_);break;}
        right_equal_=equal_;if(left_equal_==right_equal_)KRINON_LOOKUP_BRANCH(Tie);best_length_=std::max(left_equal_,right_equal_);best_rank_=left_equal_==best_length_?low_:high_;requestLcp();break;
    }
    case Phase::Lcp:{
        auto begin=best_rank_,end=best_rank_+1;
        while(begin>domain_.begin&&s.lcp_[begin]>=best_length_){KRINON_LOOKUP_BRANCH(LcpLeft);--begin;if(end-begin>s.config_.seedMultimapNmax){KRINON_LOOKUP_BRANCH(Truncated);finish(best_length_,{begin,end});return true;}}
        while(end<domain_.end&&s.lcp_[end]>=best_length_){KRINON_LOOKUP_BRANCH(LcpRight);++end;if(end-begin>s.config_.seedMultimapNmax){KRINON_LOOKUP_BRANCH(Truncated);break;}}
        finish(best_length_,{begin,end});break;
    }
    case Phase::Done:break;
    }
    return phase_==Phase::Done;
}
}
