// Instantiated into a portable function and a target(popcnt) function. Dispatch
// occurs once per longest query; the rank-pair kernel is inlined in each loop.
template<bool Profile> FMD_TARGET KrinonFmdSeedSearch::Match KrinonFmdSeedSearch::FMD_FUNCTION(
    std::span<const BaseCode> query,std::span<SuffixSeedPrefix> prefixes,std::uint64_t stride) const {
    const auto k=extension_->config().kmer_bases;
    const auto wide=k+8;
    auto fallback=[&](){return FMD_FALLBACK<Profile,false>(query,prefixes,stride);};
    if(query.size()<k || !extension_->suffixCount())return fallback();
    std::uint64_t code=0;
    for(unsigned i=0;i<k;++i){const auto base=static_cast<unsigned>(query[i]);if(base>=4)return fallback();code=(code<<2)|base;}
    const auto entry=extension_->entry(code);
    if(!entry.count || entry.prefix!=k)return fallback();
    FmdBiInterval bi{entry.begin,0,entry.count};std::uint64_t length=k;
    FmdForwardStatistics* stats=nullptr;
    if constexpr(Profile)stats=&detail::fmdSearchStatistics->forward;
    if(entry.count==1){if constexpr(Profile)++stats->forward_singletons;}
    else {
        if(query.size()<wide)return fallback();
        for(unsigned i=k;i<wide;++i)if(static_cast<unsigned>(query[i])>=4)return fallback();
        if constexpr(Profile)++stats->attempts;
        const SuffixInterval domain{entry.begin,entry.begin+entry.count};
        const auto forward=exactFmdForwardKey(jump_keys_->bytes(),index_->suffixArray(),
            {genome_.get(),index_->physicalLength()},domain,k,
            std::span<const BaseCode,8>(query.data()+k,8),8,stats,0);
        if(forward.kind==FmdForwardKeyKind::Absent){
            if constexpr(Profile){++detail::fmdSearchStatistics->calls;++stats->raw_absent_terminations;}
            for(auto& prefix:prefixes)prefix={UINT64_MAX,0,0};
            const auto result=finishFmdForwardAbsent(jump_keys_->bytes(),index_->suffixArray(),
                {genome_.get(),index_->physicalLength()},query,domain,k,forward.insertion,prefixes,stride,stats);
            return {result.length,result.suffixes};
        }
        if(forward.kind==FmdForwardKeyKind::FilteredEmpty){if constexpr(Profile)++stats->collision_empty_fallbacks;return fallback();}
        if constexpr(Profile)++stats->exact_wide;
        bi={forward.suffixes.begin,0,forward.suffixes.end-forward.suffixes.begin};length=wide;
        if(bi.count==1){if constexpr(Profile)++stats->wide_singletons;}
        else if(query.size()>wide && static_cast<unsigned>(query[wide])<4){
            if(bi.count<=64){
                if constexpr(Profile){++detail::fmdSearchStatistics->calls;++stats->immediate_sa;}
                for(auto& prefix:prefixes)prefix={UINT64_MAX,0,0};
                FmdSaStatistics* sa_stats=nullptr;
                if constexpr(Profile)sa_stats=&detail::fmdSearchStatistics->sa;
                const auto result=solveFmdSa(index_->suffixArray(),{genome_.get(),index_->physicalLength()},query,
                    {bi.forward,bi.forward+bi.count},wide,prefixes,stride,sa_stats);
                return {result.length,result.suffixes};
            }
            // RC of the full wide prefix, not the RC of its initial k bases.
            std::array<BaseCode,23> rc;std::uint64_t reverse_code=0;
            for(unsigned i=0;i<wide;++i)rc[i]=static_cast<BaseCode>(static_cast<unsigned>(query[wide-1-i])^3);
            for(unsigned i=0;i<k;++i)reverse_code=(reverse_code<<2)|static_cast<unsigned>(rc[i]);
            const auto reverse_entry=extension_->entry(reverse_code);
            if constexpr(Profile)++stats->lazy_reverse;
            if(reverse_entry.prefix!=k || !reverse_entry.count)throw std::runtime_error("jump8 reverse directory missing exact wide prefix");
            const auto reverse=exactFmdForwardKey(jump_keys_->bytes(),index_->suffixArray(),
                {genome_.get(),index_->physicalLength()},{reverse_entry.begin,reverse_entry.begin+reverse_entry.count},k,
                std::span<const BaseCode,8>(rc.data()+k,8),8,stats,1);
            if(reverse.kind!=FmdForwardKeyKind::Exact || reverse.suffixes.end-reverse.suffixes.begin!=bi.count)throw std::runtime_error("jump8 forward/reverse exact counts differ");
            bi.reverse=reverse.suffixes.begin;
        }
    }
    if constexpr(Profile)++detail::fmdSearchStatistics->calls;
    for(auto& prefix:prefixes)prefix={UINT64_MAX,0,0};
    std::size_t next=prefixes.size();
    while(next && query.size()-(next-1)*stride<length)--next;
    auto capture=[&](){while(next && query.size()-(next-1)*stride==length){
        prefixes[--next]={length,bi.forward,bi.forward+bi.count};}};
    capture();
    std::uint64_t unique_length=0,stagnant=0;
    while(length<query.size()){
        if(bi.count==1){unique_length=length;const auto position=index_->suffixArray()[bi.forward];
            const auto before=length;
            while(length<query.size() && position+length<index_->physicalLength() &&
                  static_cast<unsigned>(query[length])<4 && genome_[position+length]==static_cast<std::uint8_t>(query[length]))++length;
            if constexpr(Profile){auto& stats=*detail::fmdSearchStatistics;++stats.singletons;stats.byte_characters+=length-before;
                unsigned bin=0;auto n=length-before;while(n && bin<7){++bin;n>>=1;}++stats.singleton_lengths[bin];}
            break;
        }
        const auto base=static_cast<unsigned>(query[length]);if(base>=4)break;
        {
            const auto group=detail::fmdCandidate(bi.count,query.size()-length,stagnant);
            if(group>=0 && (detail::fmdHybridSelectedGroups&(1u<<group))){
                FmdSaStatistics* statistics=nullptr;
                if constexpr(Profile){++detail::fmdSearchStatistics->handoffs[group];statistics=&detail::fmdSearchStatistics->sa;}
                const auto result=solveFmdSa(index_->suffixArray(),{genome_.get(),index_->physicalLength()},query,
                    {bi.forward,bi.forward+bi.count},length,prefixes,stride,statistics);
                return {result.length,result.suffixes};
            }
        }
        if constexpr(Profile){++detail::fmdSearchStatistics->rank_pairs;
            detail::fmdSearchStatistics->same_block+=bi.reverse/64==(bi.reverse+bi.count)/64;}
        const auto ranks=FMD_RANK(extension_->blocks(),bi.reverse,bi.reverse+bi.count);
        const auto a=base^3;const auto count=ranks.upper[a]-ranks.lower[a];if(!count)break;
        std::uint64_t offset=0;for(unsigned b=a+1;b<4;++b)offset+=ranks.upper[b]-ranks.lower[b];
        stagnant=count==bi.count ? stagnant+1 : 0;
        bi={bi.forward+offset,extension_->c(a)+ranks.lower[a],count};++length;capture();
    }
    for(std::size_t i=0;i<prefixes.size();++i){const auto requested=query.size()-i*stride;
        if(requested>length)prefixes[i]={};
        else if(unique_length && requested>=unique_length)prefixes[i]={requested,bi.forward,bi.forward+1};}
    return {length,{bi.forward,bi.forward+bi.count}};
}
