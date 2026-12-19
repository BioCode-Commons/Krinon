#include "../common/directories.hpp"
#include "lift_over.hpp"
#include "../annotation/chain.hpp"

#include <stdexcept>

namespace krinon::star2711b {

int runLiftOver(int argc,char** argv) {
    std::filesystem::path chain,gtf;
    std::string prefix="./";
    for (int i=1;i<argc;) {
        const std::string_view option(argv[i++]);
        if (i==argc || std::string_view(argv[i]).starts_with("--"))
            throw std::invalid_argument("missing value for "+std::string(option));
        const std::string_view value(argv[i++]);
        if (option=="--genomeChainFiles") {
            chain=value;
            // STAR 2.7.11b exits after the first chain file.
            while (i<argc && !std::string_view(argv[i]).starts_with("--")) ++i;
        } else if (option=="--sjdbGTFfile") gtf=value;
        else if (option=="--outFileNamePrefix") prefix=value;
        else if (option!="--runMode" && option!="--runThreadN")
            throw std::invalid_argument("unsupported liftOver option "+std::string(option));
    }
    if (gtf.empty() || chain.empty()) throw std::invalid_argument("liftOver needs --genomeChainFiles and --sjdbGTFfile");
    const std::filesystem::path output=prefix+"GTFliftOver_1.gtf";
    if (!output.parent_path().empty()) krinon::star2711b::createRunDirectories(output.parent_path());
    liftOverGtf(chain,gtf,output);
    return 0;
}

} // namespace krinon::star2711b
