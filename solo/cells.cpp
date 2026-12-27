#include "cells.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>

namespace krinon::star2711b::solo {
namespace {

// Simple Good-Turing smoothing. Interpolate the count-of-counts on log
// axes and switch to the regression once the two estimates agree.
std::vector<double> ambient(std::span<const Column> columns,std::span<const std::size_t> order,
                            std::size_t features,const CellFilter& cfg) {
    std::vector<std::uint64_t> counts(features);
    std::vector<bool> observed(features);
    for (std::size_t i=0;i<order.size();++i) {
        for (const auto& e : columns[order[i]].entries) {
            if (e.count) observed[e.gene]=true;
            if (i>=cfg.empty_begin && i<cfg.empty_end) counts[e.gene]+=e.count;
        }
    }
    std::map<std::uint64_t,double> histogram;
    double unseen=0,total=0;
    for (std::size_t i=0;i<features;++i) if (observed[i]) {
        if (counts[i]) ++histogram[counts[i]];
        else ++unseen;
        total+=counts[i];
    }
    if (histogram.size()<5) return {};
    const auto p0=histogram.contains(1) ? histogram.at(1)/total : 0.0;
    std::vector<double> x,y;
    std::uint64_t prev=0;
    for (auto it=histogram.begin();it!=histogram.end();++it) {
        const auto [r,n]=*it;
        const auto next=std::next(it);
        const auto gap=next==histogram.end() ? 2*(r-prev) : next->first-prev;
        x.push_back(std::log(double(r)));
        y.push_back(std::log(2*n/gap));
        prev=r;
    }
    const auto mean=[](const auto& v) { return std::accumulate(v.begin(),v.end(),0.0)/v.size(); };
    const auto mx=mean(x),my=mean(y);
    double cov=0,var=0;
    for (std::size_t k=0;k<x.size();++k) {
        cov+=(x[k]-mx)*(y[k]-my);
        var+=(x[k]-mx)*(x[k]-mx);
    }
    const double slope=cov/var,intercept=my-slope*mx;
    auto smooth=[&](double r){return std::exp(intercept+slope*std::log(r));};
    bool use_fit=false;
    double norm=0;
    std::map<std::uint64_t,double> prob;
    for (const auto& [r,n] : histogram) {
        double adjusted=(r+1)*smooth(r+1)/smooth(r);
        if (!use_fit) {
            auto it=histogram.find(r+1);
            if (it==histogram.end()) use_fit=true;
            else {
                const double next=it->second, raw=(r+1)*next/n;
                const double sd=(r+1)*std::sqrt(next*(1+next/n))/n;
                if (std::abs(raw-adjusted)<=1.96*sd) use_fit=true;
                else adjusted=raw;
            }
        }
        prob[r]=adjusted;
        norm+=adjusted*n;
    }
    for (auto& [r,p] : prob) p=(1-p0)*p/norm;
    prob[0]=unseen ? p0/unseen : 0.0;
    std::vector<double> p(features);
    for (std::size_t i=0;i<features;++i) if (observed[i]) p[i]=prob.at(counts[i]);
    const auto sum=std::accumulate(p.begin(),p.end(),0.0);
    if (!sum) return {};
    for (double& v : p) v/=sum;
    return p;
}

void emptyDrops(std::span<const Column> columns,std::size_t features,const CellFilter& cfg,
                Selection& result,std::size_t first) {
    const auto& totals=result.totals;
    if (totals.size()<=cfg.empty_begin || first>=totals.size()) return;
    const auto minimum=std::max<std::uint64_t>(cfg.umi_min,cfg.min_fraction*totals[first/2]);
    std::size_t end=first;
    while (end<totals.size() && end-first<cfg.max_candidates && totals[end]>=minimum) ++end;
    if (first==end) return;
    std::vector<std::size_t> order(totals.size());
    std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](auto i,auto j){
        return columns[i].total!=columns[j].total ? columns[i].total>columns[j].total : i<j;
    });
    auto p=ambient(columns,order,features,cfg);
    if (p.empty()) return;
    std::vector<double> positive,log_positive;
    for (auto& v : p) if (v>0) {
        positive.push_back(v);
        v=std::log(v);
        log_positive.push_back(v);
    }
    const auto max_count=totals[first];
    std::vector<double> log_fac(max_count+1);
    for (std::size_t i=2;i<=max_count;++i) log_fac[i]=log_fac[i-1]+std::log(double(i));
    struct Test { std::size_t index; double log_prob; std::uint64_t lower=0; };
    std::vector<Test> tests;
    for (std::size_t i=first;i<end;++i) {
        const auto& c=columns[order[i]];
        double sum_log=0,sum_fac=0;
        for (auto e : c.entries) {
            sum_log+=e.count*p[e.gene];
            sum_fac+=log_fac[e.count];
        }
        tests.push_back({order[i],log_fac[c.total]-sum_fac+sum_log});
    }
    // Share one trajectory among candidates of equal depth. Compare as it grows to keep memory
    // independent of the product of simulation count and maximum depth.
    std::discrete_distribution<unsigned> draw(positive.begin(),positive.end());
    std::vector<unsigned> counts(positive.size()),touched;
    for (std::uint64_t sim=1;sim<=cfg.simulations;++sim) {
        std::mt19937 engine(19760110ull*sim);
        auto it=tests.rbegin();
        double log_prob=0;
        for (std::uint64_t n=1;n<=max_count;++n) {
            auto g=draw(engine);
            if (counts[g]++==0) touched.push_back(g);
            log_prob=log_prob+log_positive[g]+std::log(double(n))-std::log(double(counts[g]));
            while (it!=tests.rend() && columns[it->index].total==n) {
                it->lower+=(log_prob<it->log_prob);
                ++it;
            }
        }
        for (auto g : touched) counts[g]=0;
        touched.clear();
    }
    std::sort(tests.begin(),tests.end(),[](const auto& a,const auto& b){return a.lower<b.lower;});
    // Benjamini-Hochberg step-up procedure.
    for (std::size_t n=tests.size();n;n--) {
        double value=(tests[n-1].lower+1.0)/(cfg.simulations+1.0);
        if (value*tests.size()/n>cfg.fdr) continue;
        for (std::size_t i=0;i<n;++i) result.keep[tests[i].index]=1;
        break;
    }
}
} // namespace

Selection selectCells(std::span<const Column> columns,std::size_t features,const CellFilter& cfg) {
    Selection out;
    if (columns.empty()) return out;
    for (const auto& col : columns) out.totals.push_back(col.total);
    std::sort(out.totals.begin(),out.totals.end(),std::greater<>{});
    const bool top=cfg.mode==CellFilter::Top;
    const std::size_t rank=top ? cfg.cells : std::llround(cfg.cells*(1-cfg.percentile));
    const auto upper=out.totals[std::min(rank,out.totals.size()-1)];
    const auto cutoff=std::max<std::uint64_t>(1,top ? upper : std::llround(upper/cfg.ratio));
    std::size_t n=0;
    for (const auto& col : columns) {
        out.keep.push_back(col.total>=cutoff);
        n+=out.keep.back();
    }
    if (cfg.mode==CellFilter::EmptyDrops) emptyDrops(columns,features,cfg,out,n);
    return out;
}

} // namespace krinon::star2711b::solo
