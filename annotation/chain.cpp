#include "chain.hpp"

#include <algorithm>
#include <charconv>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace krinon::star2711b {
namespace {

using Position=std::uint64_t;
struct Block { Position from,to,length; };
struct Chain {
    std::string target;
    std::vector<Block> blocks;
    mutable std::size_t previous=0;

    std::optional<Position> transfer(Position p,bool left) const {
        // GTF records often share exons. Cache the last successful lookup.
        const auto& hit=blocks[previous];
        if (p>=hit.from && p-hit.from<hit.length) return hit.to+(p-hit.from);
        const auto next=std::upper_bound(blocks.begin(),blocks.end(),p,
            [](Position x,const Block& b) { return x<b.from; });
        if (next!=blocks.begin()) {
            previous=std::size_t(next-blocks.begin())-1;
            const auto& b=blocks[previous];
            if (p-b.from<b.length) return b.to+(p-b.from);
            if (!left) return b.to+b.length-1;
        }
        if (left && next!=blocks.end()) return next->to;
        return {};
    }
};

std::string_view field(std::string_view& line) {
    constexpr auto spaces=" \t\r";
    const auto i=line.find_first_not_of(spaces);
    if (i==line.npos) { line={}; return {}; }
    line.remove_prefix(i);
    const auto token=line.substr(0,line.find_first_of(spaces));
    line.remove_prefix(token.size());
    return token;
}

Position coordinate(std::string_view token) {
    if (token.empty()) throw std::invalid_argument("missing chain or GTF coordinate");
    Position x;
    const auto [p,e]=std::from_chars(token.data(),token.data()+token.size(),x);
    if (e!=std::errc{} || p!=token.end() || x>UINT32_MAX)
        throw std::invalid_argument("invalid chain or GTF coordinate");
    return x;
}

auto chains(const std::filesystem::path& file) {
    std::ifstream input(file);
    if (!input) throw std::runtime_error("cannot open chain file "+file.string());
    std::unordered_map<std::string,Chain> result;
    Chain* chain=nullptr;
    Position from=0,to=0;
    std::string line;
    while (std::getline(input,line)) {
        std::string_view rest=line;
        const auto first=field(rest);
        if (first.empty() || first.starts_with('#')) continue;
        if (first=="chain") {
            if (chain) throw std::runtime_error("missing final chain block");
            field(rest);
            const std::string name(field(rest));
            field(rest);
            const auto strand=field(rest);
            from=coordinate(field(rest));
            field(rest);
            const std::string target(field(rest));
            field(rest);
            const auto other=field(rest);
            to=coordinate(field(rest));
            if (strand!="+" || other!="+" || name.empty() || target.empty())
                throw std::invalid_argument("liftOver requires forward chain blocks");
            const auto [it,added]=result.try_emplace(name);
            if (!added) throw std::invalid_argument("liftOver expects one chain per chromosome");
            chain=&it->second;
            chain->target=target;
        } else {
            if (!chain) throw std::runtime_error("missing chain header");
            const auto length=coordinate(first);
            if (!length || from+length>UINT32_MAX || to+length>UINT32_MAX)
                throw std::invalid_argument("invalid chain block length");
            chain->blocks.push_back({from,to,length});
            const auto gap=field(rest);
            if (gap.empty()) chain=nullptr;
            else {
                from+=length+coordinate(gap);
                to+=length+coordinate(field(rest));
                if (!field(rest).empty()) throw std::runtime_error("invalid chain gap");
            }
        }
    }
    if (input.bad() || chain || result.empty()) throw std::runtime_error("incomplete chain file");
    return result;
}
} // namespace

void liftOverGtf(const std::filesystem::path& file,const std::filesystem::path& input,
                 const std::filesystem::path& output) {
    auto table=chains(file);
    std::ifstream in(input);
    if (!in) throw std::runtime_error("cannot open GTF "+input.string());
    const auto rejected=output.string()+".unlifted";
    for (const auto& path : {output,std::filesystem::path(rejected)})
        if (std::filesystem::exists(path) &&
            (std::filesystem::equivalent(path,input) || std::filesystem::equivalent(path,file)))
            throw std::invalid_argument("liftOver input and output must differ");
    std::ofstream out,bad;
    out.exceptions(std::ios::badbit|std::ios::failbit);
    bad.exceptions(std::ios::badbit|std::ios::failbit);
    out.open(output);
    bad.open(rejected);
    std::string line,last;
    const Chain* chain=nullptr;
    while (std::getline(in,line)) {
        std::string_view rest=line;
        const auto chr=field(rest);
        if (chr.empty() || chr.starts_with('#')) continue;
        if (chr!=last) {
            last=chr;
            const auto it=table.find(last);
            if (it==table.end()) throw std::invalid_argument("chromosome missing from chain: "+last);
            chain=&it->second;
        }
        const auto source=field(rest);
        const auto kind=field(rest);
        const auto left=chain->transfer(coordinate(field(rest)),true);
        const auto right=chain->transfer(coordinate(field(rest)),false);
        if (!left || !right || *right<*left) bad<<line<<'\n';
        else out<<chain->target<<'\t'<<source<<'\t'<<kind<<'\t'<<*left<<'\t'<<*right<<rest<<'\n';
    }
    if (in.bad()) throw std::runtime_error("cannot read GTF");
    out.close();
    bad.close();
}

} // namespace krinon::star2711b
