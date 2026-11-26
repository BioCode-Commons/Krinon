#include "align_paired.hpp"
#include "../runtime/paired_alignment.hpp"

#include <iostream>
#include <charconv>
#include <string>
#include <string_view>

int runAlignPairedSam(int argc, char** argv) {
    if (argc < 6) {
        std::cerr << "Usage: krinon-refactored alignPairedSam "
                     "GENOME_DIR MATE1.fastq MATE2.fastq OUTPUT.sam "
                     "[--runThreadN N] [--io-backend pread (mmap|buffered are aliases)] [--profile-runtime]\n";
        return 2;
    }
    bool runtime_profile=false;
    std::uint32_t threads = 1;
    std::string backend = "pread";
    krinon::star2711b::MappingBackendOptions mapping_backends;
    for (int i = 6; i < argc; ++i) {
        const auto flag = std::string_view(argv[i]);
        if (flag=="--profile-runtime") runtime_profile=true;
        else if ((flag == "--threads" || flag == "--runThreadN") && i+1 < argc) {
            const auto value = std::string_view(argv[++i]);
            const auto parse = std::from_chars(value.data(), value.data()+value.size(), threads);
            if (parse.ec != std::errc{} || parse.ptr != value.data()+value.size() ||
                threads == 0 || threads > 256) {
                std::cerr << "invalid worker count\n";
                return 2;
            }
        } else if ((flag == "--seed-backend" || flag == "--window-backend" || flag == "--stitch-backend") && i+1 < argc) {
            auto& destination = flag == "--seed-backend" ? mapping_backends.seed :
                flag == "--window-backend" ? mapping_backends.window : mapping_backends.stitch;
            destination = argv[++i];
        } else if (flag == "--io-backend" && i+1 < argc) backend = argv[++i];
        else { std::cerr << "unknown alignment option: " << flag << '\n'; return 2; }
    }
    std::string command;
    for (int i = 0; i < argc; ++i) {
        if (i) command += ' ';
        command += argv[i];
    }
    return runAlignPairedSam(krinon::star2711b::PairedSamOptions{
        argv[2], argv[3], argv[4], argv[5], std::move(command), threads, backend, {}, true, "Paired", mapping_backends}, runtime_profile);
}

int runAlignPairedSam(const krinon::star2711b::PairedSamOptions& options,
                      bool runtime_profile) {
    using namespace krinon::star2711b;
    const auto result = runPairedSam(options);
    if (const auto* failure = std::get_if<Failure>(&result)) {
        std::cerr << "alignPairedSam: " << failure->message << '\n';
        return 1;
    }
    std::cerr << "mapping_backends seed=" << options.mapping_backends.seed
              << " window=" << options.mapping_backends.window
              << " stitch=" << options.mapping_backends.stitch << '\n';
    const auto& report = std::get<PairedSamReport>(result);
    std::cerr << "pairs=" << report.pairs << " sam_records=" << report.records << '\n';
    if (runtime_profile)
        std::cerr << "initialization_seconds total=" << report.initialization_seconds
                  << "\nmapping_wall_seconds=" << report.mapping_wall_seconds << '\n';
    return 0;
}
