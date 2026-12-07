#include "../stitching/krinon_compact_direct.hpp"
#include "../stitching/krinon_compact.hpp"
#include "mapping_backends.hpp"
#include "../seed_search/star_search.hpp"
#include "../seed_search/krinon_search.hpp"
#include "../seed_search/krinon_tail_search.hpp"
#include "../seed_search/krinon_fmd_search.hpp"
#include "../window/star_window.hpp"
#include "../window/krinon_window.hpp"
#include "../window/krinon_native_window.hpp"
#include <cstdlib>
#include <chrono>
#include <iostream>
#include "../stitching/single_stitch.hpp"
#include "../stitching/paired_stitch.hpp"
#include "../stitching/krinon_stitch.hpp"
#include "../stitching/krinon_demand_stitch.hpp"

namespace krinon::star2711b {
namespace {
Failure unavailableBackend(std::string message) {
    return {ErrorKind::Config, Stage::Plan, {}, 1, std::move(message)};
}
}

Result<std::shared_ptr<const ISeedFinder>> bindSeedBackend(std::string_view name,
    const std::filesystem::path& directory, SearchIndexLease index, ReferenceLease reference,
    std::shared_ptr<const SeedSearchPlan> plan) {
    if (name == "star") return StarSeedAlgorithmFactory{}.bind(std::move(index), std::move(reference), std::move(plan));
    if (name != "krinon") return unavailableBackend("unknown seed backend: " + std::string(name));
    const auto* lookup_setting=std::getenv("KRINON_SEED_LOOKUP");
    const std::string_view lookup=lookup_setting ? lookup_setting : "legacy";
    if (lookup!="legacy" && lookup!="tail8" && lookup!="fmd")
        return unavailableBackend("KRINON_SEED_LOOKUP must be legacy, tail8 or fmd");
    if(lookup=="fmd" && !plan->compatibility_policy.seedSearchLmax) {
        const auto* genome=std::getenv("KRINON_SEED_GENOME");
        if(genome && std::string_view(genome)!="byte")return unavailableBackend("FMD requires KRINON_SEED_GENOME=byte");
        std::clog << "KRINON_SEED_LOOKUP requested=fmd actual=fmd reason=none\n";
        const auto bind_started=std::chrono::steady_clock::now();
        KrinonFmdExtensionBackend backend;
        auto extension=backend.load({std::string(krinon_fmd_extension_id),directory/krinon_fmd_extension_file,{}},index,reference);
        if(auto* error=std::get_if<Failure>(&extension))return *error;
        auto lease=std::get<IndexExtensionLease>(std::move(extension));
        std::vector<IndexExtensionLease> extensions{lease};
        const auto* mode=std::getenv("KRINON_FMD_SEARCH");
        if(mode && (std::string_view(mode)=="jump8" || std::string_view(mode)=="forward-key")) {
            const auto k=std::static_pointer_cast<const KrinonFmdExtension>(lease)->config().kmer_bases;
            auto keys=KrinonFmdJumpKeys::load(directory/krinon_tail_extension_file,index,reference,k);
            if(auto* error=std::get_if<Failure>(&keys))return *error;
            extensions.push_back(std::get<std::shared_ptr<const KrinonFmdJumpKeys>>(std::move(keys)));
        }
        auto bundle=bindIndexExtensions(std::move(index),std::move(reference),extensions);
        if(auto* error=std::get_if<Failure>(&bundle))return *error;
        auto result=makeKrinonFmdSeedFinder(std::get<SearchIndexBundle>(bundle),std::move(plan));
        std::clog << "fmd_seed_bind_seconds=" << std::chrono::duration<double>(std::chrono::steady_clock::now()-bind_started).count() << '\n';
        return result;
    }
    if (lookup=="tail8") {
        const auto* genome=std::getenv("KRINON_SEED_GENOME");
        if(genome && std::string_view(genome)!="byte")
            return unavailableBackend("tail8 requires KRINON_SEED_GENOME=byte");
        if (!plan->compatibility_policy.seedSearchLmax) {
            std::clog << "KRINON_SEED_LOOKUP requested=tail8 actual=tail8 reason=none\n";
            KrinonTailExtensionBackend backend;
            auto extension=backend.load({std::string(krinon_tail_extension_id),directory/krinon_tail_extension_file,{}},index,reference);
            if(auto* error=std::get_if<Failure>(&extension))return *error;
            auto lease=std::get<IndexExtensionLease>(std::move(extension));
            auto bundle=bindIndexExtensions(std::move(index),std::move(reference),std::span(&lease,1));
            if(auto* error=std::get_if<Failure>(&bundle))return *error;
            return makeKrinonTailSeedFinder(std::get<SearchIndexBundle>(bundle),std::move(plan));
        }
    }
    std::clog << "KRINON_SEED_LOOKUP requested=" << lookup << " actual=legacy reason="
              << (lookup!="legacy" ? "capped_search" : "none") << '\n';
    KrinonExtensionBackend backend;
    auto extension = backend.load({std::string(krinon_search_extension_id),
        directory / krinon_search_extension_file, {}}, index, reference);
    if (auto* error = std::get_if<Failure>(&extension)) return *error;
    auto lease = std::get<IndexExtensionLease>(std::move(extension));
    auto bundle = bindIndexExtensions(std::move(index), std::move(reference), std::span(&lease, 1));
    if (auto* error = std::get_if<Failure>(&bundle)) return *error;
    return makeKrinonSeedFinder(std::get<SearchIndexBundle>(bundle), std::move(plan));
}

Result<std::shared_ptr<const IWindowBuilder>> bindWindowBackend(std::string_view name, ReferenceLease reference) {
    if (name == "star") return makeStarWindowBuilder(std::move(reference));
    if (name == "krinon") {
        const auto* setting = std::getenv("KRINON_WINDOW_IMPL");
        const std::string_view mode = setting ? setting : "legacy";
        if (mode != "legacy" && mode != "native" && mode != "native-bitmap")
            return unavailableBackend("invalid KRINON_WINDOW_IMPL: " + std::string(mode));
        std::clog << "KRINON_WINDOW_IMPL requested=" << mode << " actual=" << mode << '\n';
        if (mode == "legacy") return makeKrinonWindowBuilder(std::move(reference));
        return makeKrinonNativeWindowBuilder(std::move(reference), mode == "native-bitmap");
    }
    return unavailableBackend("unknown window backend: " + std::string(name));
}

Status requireAvailableStitchBackend(std::string_view name) {
    if (name == "star" || name == "krinon") return std::monostate{};
    return unavailableBackend("unknown stitch backend: " + std::string(name));
}

Result<std::shared_ptr<const ISingleStitcher>> bindSingleStitchBackend(std::string_view name, ReferenceLease reference) {
    if (name == "star") return makeStarSingleStitcher(std::move(reference));
    if (name == "krinon") {
        const auto* selected=std::getenv("KRINON_STITCH_IMPL");
        const std::string_view mode=selected?selected:"legacy";
        if(mode!="legacy"&&mode!="demand"&&mode!="compact"&&mode!="compact-direct")return unavailableBackend("KRINON_STITCH_IMPL must be legacy, demand, compact or compact-direct");
        if(mode=="compact"||mode=="compact-direct"){
            auto bound=mode=="compact-direct"?makeKrinonCompactDirectSingleStitcher(std::move(reference)):makeKrinonCompactSingleStitcher(std::move(reference));
            if(const auto* failure=std::get_if<Failure>(&bound))return *failure;
            const auto actual=std::get<std::shared_ptr<const ISingleStitcher>>(bound)->backendId();
            const bool selected=actual==(mode=="compact-direct"?"krinon-compact-direct-single-stitch-v1":"krinon-compact-single-stitch-v1");
            std::clog<<"KRINON_STITCH_IMPL requested="<<mode<<" actual="<<(selected?mode:"legacy")<<(selected?"":" reason=graph-observation")<<'\n';return bound;
        }
        std::clog << "KRINON_STITCH_IMPL requested=" << mode << " actual=" << mode << '\n';
        return mode=="demand"?makeKrinonDemandSingleStitcher(std::move(reference)):makeKrinonSingleStitcher(std::move(reference));
    }
    return unavailableBackend("unknown stitch backend: " + std::string(name));
}

Result<std::shared_ptr<const IPairedStitcher>> bindPairedStitchBackend(std::string_view name, ReferenceLease reference) {
    if (name == "star") return makeStarPairedStitcher(std::move(reference));
    if (name == "krinon") {
        const auto* selected=std::getenv("KRINON_STITCH_IMPL");
        const std::string_view mode=selected?selected:"legacy";
        if(mode!="legacy"&&mode!="demand"&&mode!="compact"&&mode!="compact-direct")return unavailableBackend("KRINON_STITCH_IMPL must be legacy, demand, compact or compact-direct");
        if(mode=="demand"||mode=="compact"||mode=="compact-direct")std::clog << "KRINON_STITCH_IMPL requested="<<mode<<" actual=legacy reason=paired-end\n";
        return makeKrinonPairedStitcher(std::move(reference));
    }
    return unavailableBackend("unknown stitch backend: " + std::string(name));
}

} // namespace krinon::star2711b
