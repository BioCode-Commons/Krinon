#include "align_single.hpp"
#include "../runtime/single_alignment.hpp"

#include <iostream>
#include <charconv>
#include <string>
#include <string_view>

int runAlignSingleSam(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: krinon-refactored alignSingleSam "
                     "GENOME_DIR READS.fastq OUTPUT.sam [--runThreadN N] "
                     "[--io-backend pread (mmap|buffered are aliases)] [--profile-stages|--profile-runtime]\n";
        return 2;
    }
    bool profile = false, runtime_profile = false;
    std::uint32_t threads = 1;
    std::string backend = "pread";
    krinon::star2711b::MappingBackendOptions mapping_backends;
    bool explicit_backends = false;
    for (int i = 5; i < argc; ++i) {
        const auto flag = std::string_view(argv[i]);
        if (flag == "--profile-stages") profile = true;
        else if (flag == "--profile-runtime") runtime_profile = true;
        else if ((flag == "--threads" || flag == "--runThreadN") && i+1 < argc) {
            const auto value = std::string_view(argv[++i]);
            const auto parse = std::from_chars(value.data(), value.data()+value.size(), threads);
            if (parse.ec != std::errc{} || parse.ptr != value.data()+value.size() ||
                threads == 0 || threads > 256) {
                std::cerr << "invalid worker count\n";
                return 2;
            }
        } else if ((flag == "--seed-backend" || flag == "--window-backend" || flag == "--stitch-backend") && i+1 < argc) {
            explicit_backends = true;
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
    if (!explicit_backends)
        mapping_backends = krinon::star2711b::MappingBackendOptions::singleEndDefaults(argv[2]);
    return runAlignSingleSam(krinon::star2711b::SingleSamOptions{
        argv[2], argv[3], argv[4], std::move(command), profile, threads, backend, {}, true, "Paired", mapping_backends}, runtime_profile);
}

int runAlignSingleSam(const krinon::star2711b::SingleSamOptions& options,
                      bool runtime_profile) {
    using namespace krinon::star2711b;
    const bool profile = options.profile_stages;
    const auto result = runSingleSam(options);
    if (const auto* failure = std::get_if<Failure>(&result)) {
        std::cerr << "alignSingleSam: " << failure->message << '\n';
        return 1;
    }
    std::cerr << "mapping_backends seed=" << (options.junctions.two_pass || options.junctions.insert() ? "star" : options.mapping_backends.seed)
              << " window=" << options.mapping_backends.window
              << " stitch=" << options.mapping_backends.stitch << '\n';
    const auto& report = std::get<SingleSamReport>(result);
    std::cerr << "reads=" << report.reads << " sam_records=" << report.records << '\n';
    if (profile) {
        std::cerr << "stages_seconds seed=" << report.seed_seconds
                  << " window=" << report.window_seconds
                  << " stitch=" << report.stitch_seconds
                  << " selection=" << report.selection_seconds
                  << " sam=" << report.sam_seconds << '\n';
    }
    if (profile || runtime_profile) {
        std::cerr << "initialization_seconds reference=" << report.reference_load_seconds
                  << " index=" << report.index_load_seconds
                  << " seed_bind=" << report.seed_bind_seconds
                  << " pipeline_setup=" << report.pipeline_setup_seconds << '\n';
        std::cerr << "mapping_wall_seconds=" << report.mapping_wall_seconds;
        if (profile)
            std::cerr << " worker_wait_seconds input=" << report.input_wait_seconds
                      << " commit=" << report.commit_wait_seconds;
        std::cerr << '\n';
    }
    if (profile) {
        std::cerr << "input_seconds read=" << report.input_read_seconds
                  << " prepare=" << report.prepare_seconds << '\n';
    }
    return 0;
}
