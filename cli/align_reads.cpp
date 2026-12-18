#include "align_reads.hpp"
#include "align_single.hpp"
#include "align_paired.hpp"
#include "../runtime/single_alignment.hpp"
#include "../runtime/paired_alignment.hpp"

#include <charconv>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

int runAlignReads(int argc, char** argv) {
    try {
        std::string genomeDir = "./GenomeDir/", outFileNamePrefix = "./";
        std::vector<std::string> readFilesIn;
        std::uint32_t runThreadN = 1;
        std::string backend = "pread", outSAMorder = "Paired";
        krinon::star2711b::MappingBackendOptions mapping_backends;
        krinon::star2711b::OverlapConfig overlap{};
        bool explicit_backends = false;
        bool within = false, profile = false, runtime_profile = false;
        for (int i = 1; i < argc;) {
            const std::string_view flag(argv[i++]);
            auto value = [&]() -> std::string_view {
                if (i == argc || std::string_view(argv[i]).starts_with("--"))
                    throw std::invalid_argument("missing value for " + std::string(flag));
                return argv[i++];
            };
            if (flag == "--runMode") {
                if (value() != "alignReads") throw std::invalid_argument("unsupported --runMode");
            } else if (flag == "--genomeDir") genomeDir = value();
            else if (flag == "--readFilesIn") {
                readFilesIn.clear();
                while (i < argc && !std::string_view(argv[i]).starts_with("--"))
                    readFilesIn.emplace_back(argv[i++]);
                if (readFilesIn.empty() || readFilesIn.size() > 2)
                    throw std::invalid_argument("--readFilesIn requires one or two FASTQ paths");
                for (const auto& path : readFilesIn)
                    if (path.find(',') != std::string::npos)
                        throw std::invalid_argument("comma-separated read file lists are not implemented");
            } else if (flag == "--outFileNamePrefix") outFileNamePrefix = value();
            else if (flag == "--runThreadN" || flag == "--threads") {
                const auto token = value();
                const auto parsed = std::from_chars(token.data(), token.data()+token.size(), runThreadN);
                if (parsed.ec != std::errc{} || parsed.ptr != token.data()+token.size() ||
                    runThreadN == 0 || runThreadN > 256)
                    throw std::invalid_argument("--runThreadN must be between 1 and 256");
            } else if (flag == "--outSAMtype") {
                if (value() != "SAM") throw std::invalid_argument("only --outSAMtype SAM is implemented");
            } else if (flag == "--outSAMunmapped") {
                const auto mode = value();
                if (mode != "None" && mode != "Within")
                    throw std::invalid_argument("--outSAMunmapped supports None or Within");
                within = mode == "Within";
            } else if (flag == "--outSAMorder") {
                outSAMorder = value();
                if (outSAMorder != "Paired")
                    throw std::invalid_argument("--outSAMorder only supports Paired; input-order output has been removed");
            } else if (flag == "--peOverlapNbasesMin" || flag == "--peOverlapMMp") {
                if (!parseOverlapOption(flag, value(), overlap))
                    throw std::invalid_argument("invalid value for " + std::string(flag));
            } else if (flag == "--seed-backend" || flag == "--window-backend" || flag == "--stitch-backend") {
                const auto selected = value();
                if (selected != "star" && selected != "krinon")
                    throw std::invalid_argument("backend must be star or krinon");
                explicit_backends = true;
                auto& destination = flag == "--seed-backend" ? mapping_backends.seed :
                    flag == "--window-backend" ? mapping_backends.window : mapping_backends.stitch;
                destination = selected;
            } else if (flag == "--io-backend") {
                backend = value();
                if (backend != "pread" && backend != "mmap" && backend != "buffered")
                    throw std::invalid_argument("--io-backend supports pread (mmap and buffered are compatibility aliases)");
            } else if (flag == "--profile-stages") profile = true;
            else if (flag == "--profile-runtime") runtime_profile = true;
            else throw std::invalid_argument("unsupported alignment option: " + std::string(flag));
        }
        if (readFilesIn.empty()) throw std::invalid_argument("--readFilesIn is required");
        if (profile && readFilesIn.size() == 2)
            throw std::invalid_argument("--profile-stages currently supports single-end reads only");
        std::string command;
        for (int i = 0; i < argc; ++i) {
            if (i) command += ' ';
            command += argv[i];
        }
        const std::filesystem::path sam(outFileNamePrefix + "Aligned.out.sam");
        if (!sam.parent_path().empty()) std::filesystem::create_directories(sam.parent_path());
        using namespace krinon::star2711b;
        if (!explicit_backends)
            mapping_backends = MappingBackendOptions::singleEndDefaults(genomeDir);
        if (readFilesIn.size() == 1) {
            return runAlignSingleSam(SingleSamOptions{genomeDir, readFilesIn[0], sam,
                std::move(command), profile, runThreadN, backend, outFileNamePrefix, within,
                outSAMorder, mapping_backends}, runtime_profile);
        }
        return runAlignPairedSam(PairedSamOptions{genomeDir, readFilesIn[0], readFilesIn[1],
            sam, std::move(command), runThreadN, backend, outFileNamePrefix, within,
            outSAMorder, mapping_backends, overlap}, runtime_profile);
    } catch (const std::exception& error) {
        std::cerr << "alignReads: " << error.what() << '\n';
        return 2;
    }
}
