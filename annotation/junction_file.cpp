#include "junction_file.hpp"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace krinon::star2711b {

void readJunctions(std::vector<JunctionProposal>& proposals, const ReferenceMetadata& metadata,
                   const std::filesystem::path& path, std::uint8_t priority) {
    std::ifstream stream(path);
    if (!stream) throw std::runtime_error("cannot read junctions: " + path.string());
    std::unordered_map<std::string, const Chromosome*> chromosomes;
    for (const auto& c : metadata.chromosomes) chromosomes.emplace(c.name,&c);
    std::uint64_t line_number=0;
    std::string line, name;
    while (std::getline(stream,line)) {
        ++line_number;
        if (line.empty() || line[0]=='#') continue;
        std::istringstream row(line);
        std::uint64_t begin, end;
        char direction;
        // SJ.out.tab uses 1-based inclusive coordinates. A single annotated
        // base becomes [begin-1,end) and must survive the second pass.
        if (!(row>>name>>begin>>end>>direction) || !begin || begin>end)
            throw std::runtime_error("invalid junction in " + path.string()+" line "+std::to_string(line_number));
        const auto found=chromosomes.find(name);
        if (found==chromosomes.end()) continue;
        const auto& chr=*found->second;
        if (end>chr.length) throw std::runtime_error("junction exceeds chromosome "+name);
        const auto strand=direction=='+' || direction=='1' ? Strand::Plus :
            direction=='-' || direction=='2' ? Strand::Minus : Strand::Unknown;
        proposals.push_back({chr.id,{{chr.start.value+begin-1},{chr.start.value+end}},
            strand,JunctionOrigin::JunctionFile,priority,proposals.size(),{}});
    }
    if (stream.bad()) throw std::runtime_error("error reading junctions: "+path.string());
}

} // namespace krinon::star2711b
