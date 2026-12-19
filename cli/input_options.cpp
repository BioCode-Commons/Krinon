#include "input_options.hpp"

#include <algorithm>
#include <charconv>
#include <fstream>
#include <stdexcept>

namespace krinon::star2711b {

void InputOptions::parse(std::string_view flag,int argc,char** argv,int& i) {
    const auto more=[&]() { return i<argc && !std::string_view(argv[i]).starts_with("--"); };
    if (!more()) throw std::invalid_argument("missing value for "+std::string(flag));
    const std::string_view value=argv[i++];
    if (flag=="--sysShell") shell=value=="-" ? "" : value;
    else if (flag=="--readFilesType") {
        if (value=="Fastx") return;
        if ((value!="SAM" && value!="BAM") || !more())
            throw std::invalid_argument("--readFilesType expects Fastx, SAM SE/PE or BAM SE/PE");
        const std::string_view layout=argv[i++];
        if (layout!="SE" && layout!="PE") throw std::invalid_argument("expected SE or PE");
        reads.alignment.enabled=true;
        reads.alignment.binary=value=="BAM";
        reads.alignment.paired=layout=="PE";
    } else if (flag=="--readFilesCommand") {
        reads.command.clear();
        if (value!="-") reads.command.emplace_back(value);
        while (more()) reads.command.emplace_back(argv[i++]);
    } else if (flag=="--readFilesPrefix") prefix=value=="-" ? "" : value;
    else if (flag=="--readFilesManifest") manifest=value=="-" ? "" : value;
    else if (flag=="--outQSconversionAdd") {
        int shift;
        auto [p,e]=std::from_chars(value.begin(),value.end(),shift);
        if (e!=std::errc{} || p!=value.end()) throw std::invalid_argument("invalid quality offset");
        reads.quality_shift=std::clamp(shift,-255,255);
    } else
        throw std::invalid_argument("unsupported "+std::string(flag));
}

void InputOptions::prepare(std::vector<std::string>& files,SamAttributes& attrs,bool two_pass) {
    if (!shell.empty() && !reads.command.empty()) {
        // Keep every argument and input path separate, including whitespace
        // and shell metacharacters. Never interpolate paths into a script.
        reads.command.insert(reads.command.begin(),{shell,"-c","exec \"$@\"","readFilesCommand"});
    }
    if (!manifest.empty()) {
        if (!files.empty() || !attrs.groups.empty())
            throw std::invalid_argument("manifest already supplies paths and read groups");
        std::ifstream in(manifest);
        if (!in) throw std::runtime_error("cannot open manifest "+manifest);
        std::string line;
        while (std::getline(in,line)) {
            if (!line.empty() && line.back()=='\r') line.pop_back();
            if (line.find_first_not_of(" \t")==line.npos) continue;
            const auto first=line.find('\t');
            const auto second=line.find('\t',first+1);
            if (!first || first==line.npos || second==line.npos || second==first+1 || second+1==line.size())
                throw std::invalid_argument("manifest needs two paths (or - for mate 2) and a read group");
            const auto mate2=line.substr(first+1,second-first-1);
            const unsigned mates=mate2=="-" ? 1 : 2;
            if (files.empty()) files.resize(mates);
            if (files.size()!=mates) throw std::invalid_argument("inconsistent mate count in manifest");
            for (unsigned m=0;m<mates;++m) {
                if (!files[m].empty()) files[m]+=',';
                files[m]+=m ? mate2 : line.substr(0,first);
            }
            auto& group=attrs.groups.emplace_back(line.substr(second+1));
            if (!group.starts_with("ID:")) group.insert(0,"ID:");
            auto& id=attrs.group_ids.emplace_back(group.substr(3,group.find('\t')-3));
            if (id.empty()) throw std::invalid_argument("empty read group ID in manifest");
        }
        if (in.bad() || files.empty()) throw std::runtime_error("empty or unreadable manifest "+manifest);
        attrs.manifest=attrs.custom=true;
    }
    unsigned stdin_count=0;
    for (auto& names : files) {
        std::string joined;
        for (std::size_t start=0;;) {
            const auto end=names.find(',',start);
            auto name=names.substr(start,end-start);
            if (name.empty()) throw std::invalid_argument("empty FASTX path");
            name=prefix+name;
            if (name=="-" || name=="/dev/stdin") ++stdin_count;
            if (!joined.empty()) joined+=',';
            joined+=name;
            if (end==names.npos) break;
            start=end+1;
        }
        names=std::move(joined);
    }
    if (stdin_count>1 || (stdin_count && two_pass))
        throw std::invalid_argument("standard input can only be read once");
}

} // namespace krinon::star2711b
