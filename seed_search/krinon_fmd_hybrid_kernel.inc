// Instantiated into a portable function and a target(popcnt) function. Dispatch
// occurs once per longest query; the rank-pair kernel is inlined in each loop.
template<bool Profile,bool Shadow> FMD_TARGET KrinonFmdSeedSearch::Match KrinonFmdSeedSearch::FMD_FUNCTION(
    std::span<const BaseCode> query,std::span<SuffixSeedPrefix> prefixes,std::uint64_t stride) const {
    if constexpr(Profile)++detail::fmdSearchStatistics->calls;
    // length==UINT64_MAX marks only prefixes shorter than the directory seed;
    // they are resolved lazily, if the scheduler actually needs the table.
    for(auto& prefix:prefixes)prefix={UINT64_MAX,0,0};
    if(query.empty() || static_cast<unsigned>(query[0])>=4 || !extension_->suffixCount())return {};
    FmdBiInterval bi{};std::uint64_t length=0;
    const auto k=extension_->config().kmer_bases;
    if(query.size()>=k){std::uint64_t forward=0,reverse=0;bool canonical=true;
        for(unsigned i=0;i<k;++i){const auto base=static_cast<unsigned>(query[i]);canonical&=base<4;
            forward=(forward<<2)|base;reverse|=std::uint64_t(base^3)<<(2*i);}
        if(canonical){const auto f=extension_->entry(forward),r=extension_->entry(reverse);
            if(f.count && f.prefix==k && r.count==f.count && r.prefix==k){bi={f.begin,r.begin,f.count};length=k;}}
    }
    if(!length){bi=extension_->single(static_cast<unsigned>(query[0]));if(!bi.count)return {};length=1;}
    std::size_t next=prefixes.size();
    while(next && query.size()-(next-1)*stride<length)--next;
    auto capture=[&](){while(next && query.size()-(next-1)*stride==length){
        prefixes[--next]={length,bi.forward,bi.forward+bi.count};}};
    capture();
    struct EmptyTrace {};
    std::conditional_t<Shadow,detail::FmdProbeTrace,EmptyTrace> trace;
    std::uint64_t unique_length=0,stagnant=0,pairs=0;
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
        if constexpr(Shadow)trace.observe(bi.count,length,stagnant,pairs,index_->suffixArray(),
            {genome_.get(),index_->physicalLength()},query,{bi.forward,bi.forward+bi.count},prefixes,stride);
        else {
            const auto group=detail::fmdCandidate(bi.count,query.size()-length,stagnant);
            if(group>=0 && (detail::fmdHybridSelectedGroups&(1u<<group))){
                FmdSaStatistics* statistics=nullptr;
                if constexpr(Profile){++detail::fmdSearchStatistics->handoffs[group];statistics=&detail::fmdSearchStatistics->sa;}
                const auto result=solveFmdSa(index_->suffixArray(),{genome_.get(),index_->physicalLength()},query,
                    {bi.forward,bi.forward+bi.count},length,prefixes,stride,statistics);
                return {result.length,result.suffixes};
            }
        }
        if constexpr(Shadow)++pairs;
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
    if constexpr(Shadow)trace.finish({length,{bi.forward,bi.forward+bi.count}},query,prefixes,stride,pairs);
    return {length,{bi.forward,bi.forward+bi.count}};
}
