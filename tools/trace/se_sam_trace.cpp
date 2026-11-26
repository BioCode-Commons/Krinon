#include "../../runtime/single_alignment.hpp"

#include <iostream>
#include <string>
#include <string_view>

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: se-sam-trace INDEX READS OUTPUT [--profile-stages] [--seed-backend star|krinon] [--window-backend star|krinon] [--stitch-backend star|krinon]\n";
        return 2;
    }
    using namespace krinon::star2711b;
    SingleSamOptions options{argv[1], argv[2], argv[3], "se-sam-trace"};
    for (int i = 4; i < argc; ++i) {
        const std::string_view flag(argv[i]);
        if (flag == "--profile-stages") { options.profile_stages = true; continue; }
        if (++i == argc) { std::cerr << "missing option value\n"; return 2; }
        if (flag == "--seed-backend") options.mapping_backends.seed = argv[i];
        else if (flag == "--window-backend") options.mapping_backends.window = argv[i];
        else if (flag == "--stitch-backend") options.mapping_backends.stitch = argv[i];
        else { std::cerr << "unsupported option\n"; return 2; }
    }
    const std::string command = std::string("se-sam-trace ") + argv[1] +
        " " + argv[2] + " " + argv[3];
    options.command_line = command;
    const auto result = runSingleSam(options);
    if (const auto* failure = std::get_if<Failure>(&result)) {
        std::cerr << "se-sam-trace: " << failure->message << '\n';
        return 1;
    }
    const auto& report = std::get<SingleSamReport>(result);
    std::cerr << "se-sam-trace reads=" << report.reads
              << " records=" << report.records << '\n';
    if (options.profile_stages)
        std::cerr << "stages_seconds seed=" << report.seed_seconds
                  << " window=" << report.window_seconds
                  << " stitch=" << report.stitch_seconds
                  << " selection=" << report.selection_seconds
                  << " sam=" << report.sam_seconds << '\n';
    return 0;
}
