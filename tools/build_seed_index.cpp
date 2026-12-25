#include "seed_index_builder.hpp"

#include <charconv>
#include <iostream>
#include <stdexcept>

using namespace krinon::star2711b::seed_index;

int main(int argc, char** argv) try {
    std::filesystem::path source, output;
    Layout layout = Layout::Deep;
    unsigned threads = 1;
    for (int i = 1; i < argc; ++i) {
        const std::string_view key(argv[i]);
        if (key == "--help") {
            std::cout << "krinon-build-seed-index --genomeDir DIR --outputDir NEW_DIR "
                         "[--runThreadN 1] [--layout deep|hybrid|lanes|sparse|layer]\n"
                         "deep (default) builds 32-byte rows with trees for large buckets.\n"
                         "hybrid adds the sparse uniqueness table to deep.\n"
                         "layer converts deep or hybrid rows for buckets of size 17..128.\n"
                         "lanes omits trees. sparse adds only the uniqueness table to v3.\n"
                         "The new directory links files from DIR. Keep DIR available and unchanged.\n";
            return 0;
        }
        if (++i == argc) throw std::invalid_argument("missing option value");
        const std::string_view value(argv[i]);
        if (key == "--genomeDir") source = value;
        else if (key == "--outputDir") output = value;
        else if (key == "--runThreadN") {
            const auto end = value.data() + value.size();
            const auto parsed = std::from_chars(value.data(), end, threads);
            if (parsed.ec != std::errc{} || parsed.ptr != end)
                throw std::invalid_argument("invalid --runThreadN");
        } else if (key == "--layout") {
            if (value == "hybrid") layout = Layout::Hybrid;
            else if (value == "deep") layout = Layout::Deep;
            else if (value == "lanes") layout = Layout::Lanes;
            else if (value == "sparse") layout = Layout::Sparse;
            else if (value == "layer") layout = Layout::Layer;
            else throw std::invalid_argument("unknown --layout");
        } else throw std::invalid_argument("unknown option: " + std::string(key));
    }
    build(source, output, threads, layout);
    std::cout << "Created " << output << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << "krinon-build-seed-index: " << e.what() << '\n';
    return 1;
}
