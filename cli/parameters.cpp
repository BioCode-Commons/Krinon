#include "../common/directories.hpp"
#include "parameters.hpp"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace krinon::star2711b {
namespace {

using Tokens=std::vector<std::string>;

struct Defaults {
    std::unordered_map<std::string,Tokens> options;
    Tokens order;

    void load(const std::string& file) {
        std::ifstream in(file);
        if (!in) throw std::runtime_error("cannot open parameter file "+file);
        std::unordered_set<std::string> seen;
        std::string line;
        for (unsigned n=1;std::getline(in,line);++n) {
            std::istringstream row(line);
            std::string name;
            if (!(row>>name) || name.starts_with('#') || name.starts_with("//")) continue;
            const auto fail=[&](const char* reason) {
                throw std::invalid_argument(file+":"+std::to_string(n)+": "+reason+" "+name);
            };
            if (name=="parametersFiles" || name=="outFileNamePrefix" || name=="outTmpDir" ||
                name=="outTmpKeep" || name=="outStd") fail("command-line only option");
            if (name.starts_with('-')) fail("omit the dashes before");
            if (!seen.insert(name).second) fail("duplicate option");
            const auto flag="--"+name;
            if (!options.contains(flag)) order.push_back(flag);
            auto& fields=options[flag];
            fields.clear();
            while (row>>std::ws && !row.eof()) {
                std::string value;
                if (row.peek()=='"') {
                    row.get();
                    if (!std::getline(row,value,'"') || row.eof()) fail("unclosed quote in");
                } else row>>value;
                if (value.starts_with("--")) fail("unexpected option in");
                fields.push_back(std::move(value));
            }
            if (fields.empty()) fail("empty value for");
        }
        if (in.bad()) throw std::runtime_error("cannot read parameter file "+file);
    }
};
} // namespace

Parameters::Parameters(int argc,char** argv) {
    Tokens command,files;
    std::unordered_set<std::string> overrides;
    bool reading=false,declared=false;
    for (int i=1;i<argc;++i) {
        const std::string_view arg(argv[i]);
        if (arg.starts_with("--")) {
            const auto eq=arg.find('=');
            const std::string flag(arg.substr(0,eq));
            reading=flag=="--parametersFiles";
            if (reading) {
                if (declared) throw std::invalid_argument("duplicate --parametersFiles");
                declared=true;
            } else {
                command.push_back(flag);
                overrides.insert(flag);
            }
            if (eq!=arg.npos) (reading ? files : command).emplace_back(arg.substr(eq+1));
        } else (reading ? files : command).emplace_back(arg);
    }
    if (declared && files.empty()) throw std::invalid_argument("missing --parametersFiles value");
    Defaults defaults;
    if (!files.empty() && files.front()!="-") for (const auto& file : files) defaults.load(file);
    values_.emplace_back(argv[0]);
    for (const auto& flag : defaults.order) {
        if (overrides.contains(flag)) continue;
        values_.push_back(flag);
        for (auto& s : defaults.options.at(flag)) values_.push_back(std::move(s));
    }
    for (auto& s : command) values_.push_back(std::move(s));
    // This process-wide setting is shared by all run modes.
    for (std::size_t i=1;i<values_.size();) {
        if (values_[i]!="--runDirPerm") { ++i; continue; }
        if (i+1==values_.size()) throw std::invalid_argument("missing --runDirPerm value");
        const auto& value=values_[i+1];
        if (value=="All_RWX") runDirectoryMode=0777;
        else if (value=="User_RWX") runDirectoryMode=0700;
        else throw std::invalid_argument("--runDirPerm expects User_RWX or All_RWX");
        values_.erase(values_.begin()+i,values_.begin()+i+2);
    }
    pointers_.reserve(values_.size()+1);
    for (auto& s : values_) pointers_.push_back(s.data());
    pointers_.push_back(nullptr);
}

} // namespace krinon::star2711b
