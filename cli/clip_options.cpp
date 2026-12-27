#include "clip_options.hpp"
#include "../runtime/align_config.hpp"

#include <charconv>
#include <cmath>
#include <stdexcept>

namespace krinon::star2711b {

void ClipOptions::parse(std::string_view flag,int argc,char** argv,int& i) {
    if (i==argc || std::string_view(argv[i]).starts_with("--"))
        throw std::invalid_argument("missing argument for "+std::string(flag));
    if (flag=="--clipAdapterType") {
        const std::string_view type(argv[i++]);
        if (type!="Hamming" && type!="CellRanger4") throw std::invalid_argument("unknown clipAdapterType");
        cr4_=type=="CellRanger4";
        return;
    }
    if (!flag.starts_with("--clip5p") && !flag.starts_with("--clip3p"))
        throw std::invalid_argument("unknown clipping option");
    const auto suffix=flag.substr(8);
    const auto field=suffix=="Nbases" ? Fixed : suffix=="AdapterSeq" ? Adapter :
        suffix=="AdapterMMp" ? Mismatch : suffix=="AfterAdapterNbases" ? After :
        throw std::invalid_argument("unknown clipping option "+std::string(flag));
    auto& values=values_[flag[6]=='3'][field];
    values.clear();
    while (i<argc && !std::string_view(argv[i]).starts_with("--")) values.emplace_back(argv[i++]);
}

std::shared_ptr<const ReadClipping> ClipOptions::build(unsigned mates) const {
    std::shared_ptr<ReadClipping> config;
    for (unsigned end=0;end<2;++end) {
        const auto& v=values_[end];
        for (const auto& field : v) if (field.size()>mates)
            throw std::invalid_argument("too many per-mate clipping values");
        for (unsigned mate=0;mate<mates;++mate) {
            const auto number=[&]<class T>(Field field,T fallback) {
                if (mate>=v[field].size()) return fallback;
                const auto& s=v[field][mate];
                T x{};
                const auto result=std::from_chars(s.data(),s.data()+s.size(),x);
                if (result.ec!=std::errc{} || result.ptr!=s.data()+s.size() ||
                    !std::isfinite(x) || x<0) throw std::invalid_argument("invalid clipping value");
                return x;
            };
            auto adapter=mate<v[Adapter].size() ? v[Adapter][mate] : std::string{};
            if (adapter=="-") adapter.clear();
            if ((end==0 && (!cr4_ || mate)) || (end==1 && cr4_)) {
                if (!adapter.empty()) throw std::invalid_argument("unsupported adapter for this end and clipping mode");
            }
            if (cr4_ && !end && !mate && adapter.empty()) adapter="AAGCAGTGGTATCAACGCAGAGTACATGGG";
            const auto fixed=number(Fixed,std::uint64_t{});
            const auto after=number(After,std::uint64_t{});
            const auto fraction=number(Mismatch,0.1);
            // Fixed clipping, an adapter or CellRanger4 processing of the 3' end activates
            // clipping. Apply the "after" count to active ends.
            if (!fixed && adapter.empty() && !(cr4_ && end==1)) continue;
            if (!config) config=std::make_shared<ReadClipping>();
            auto& m=config->mates[mate];
            m.ends[end]={fixed,std::move(adapter),fraction,after};
            m.cell_ranger=cr4_;
        }
    }
    if (config) for (auto& m : config->mates) m.compile();
    return config;
}

} // namespace krinon::star2711b
