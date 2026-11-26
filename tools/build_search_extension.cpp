#include "../index/krinon_extension.hpp"

#include <charconv>
#include <chrono>
#include <iostream>

using namespace krinon::star2711b;

int main(int argc, char** argv) {
    std::filesystem::path directory;
    KrinonExtensionConfig config;
    bool upgrade = false;
    for (int i = 1; i < argc; ++i) {
        const std::string_view flag(argv[i]);
        if (flag == "--help") {
            std::cout << "krinon-build-search-extension --genomeDir DIR [--kmer-bases 14] [--samples-per-bucket 16] [--upgrade]\n";
            return 0;
        }
        if (flag == "--upgrade") { upgrade = true; continue; }
        if (++i == argc) { std::cerr << "missing value for " << flag << '\n'; return 2; }
        const std::string_view value(argv[i]);
        if (flag == "--genomeDir") { directory = value; continue; }
        unsigned number;
        const auto parsed = std::from_chars(value.data(), value.data() + value.size(), number);
        if (parsed.ec != std::errc{} || parsed.ptr != value.data() + value.size() || number == 0) {
            std::cerr << "invalid value for " << flag << '\n'; return 2;
        }
        if (flag == "--kmer-bases" && number <= 15) config.kmer_bases = number;
        else if (flag == "--samples-per-bucket") config.samples_per_bucket = number;
        else { std::cerr << "unsupported option/value: " << flag << '\n'; return 2; }
    }
    if (directory.empty()) { std::cerr << "--genomeDir is required\n"; return 2; }
    const auto fail = [](const Failure& error) { std::cerr << error.message << '\n'; return 1; };
    const auto start = std::chrono::steady_clock::now();
    KrinonExtensionBackend backend(config);
    const auto artifact = directory / krinon_search_extension_file;
    auto loaded = loadGenomeReference(directory);
    if (auto* error = std::get_if<Failure>(&loaded)) return fail(*error);
    auto reference = std::get<std::shared_ptr<const GenomeReferenceData>>(std::move(loaded));
    SuffixArrayIndexBackend core({}, false);
    auto index = core.load({"krinon-sa", directory / "index.sa", {}}, reference);
    if (auto* error = std::get_if<Failure>(&index)) return fail(*error);
    if (upgrade) {
        auto extension = backend.upgrade(artifact, std::get<SearchIndexLease>(index), reference);
        if (auto* error = std::get_if<Failure>(&extension)) return fail(*error);
        auto saved = backend.save(*std::get<IndexExtensionLease>(extension), artifact);
        if (auto* error = std::get_if<Failure>(&saved)) return fail(*error);
        std::cout << artifact << "\nbytes=" << std::filesystem::file_size(artifact)
                  << "\nseconds=" << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << '\n';
        return 0;
    }
    auto extension = backend.build({std::string(krinon_search_extension_id), artifact, {}},
                                   std::get<SearchIndexLease>(index), reference);
    if (auto* error = std::get_if<Failure>(&extension)) return fail(*error);
    auto saved = backend.save(*std::get<IndexExtensionLease>(extension), artifact);
    if (auto* error = std::get_if<Failure>(&saved)) return fail(*error);
    std::cout << artifact << "\nbytes=" << std::filesystem::file_size(artifact)
              << "\nseconds=" << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << '\n';
}
