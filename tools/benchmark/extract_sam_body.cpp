// Streaming SAM validation for disk-bounded, exact multiset comparisons.
#include <algorithm>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
int main(int argc,char** argv) {
    if(argc!=4)return 2;
    try {
        std::ios::sync_with_stdio(false);
        std::ifstream input(argv[1]);std::ofstream header(argv[2]),stats(argv[3]);
        if(!input || !header || !stats)throw std::runtime_error("cannot open SAM evidence files");
        std::string line;unsigned long long records=0,bytes=0;
        while(std::getline(input,line)) {
            if(line.starts_with("@")) {
                if(records)throw std::runtime_error("SAM header after body");
                header<<line<<'\n';continue;
            }
            if(std::count(line.begin(),line.end(),'\t')<10)throw std::runtime_error("invalid SAM body");
            ++records;bytes+=line.size()+1;std::cout<<line<<'\n';
        }
        std::cout.flush();header.close();
        if(!input.eof() || !std::cout || !header)throw std::runtime_error("SAM stream failure");
        stats<<"{\"records\":"<<records<<",\"body_bytes\":"<<bytes<<"}\n";
        stats.close();if(!stats)throw std::runtime_error("SAM metadata write failure");
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
