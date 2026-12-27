#include "mapping_backends.hpp"
#include "../seed_search/star_search.hpp"
#include "../seed_search/krinon_search.hpp"
#include "../window/star_window.hpp"
#include "../window/krinon_window.hpp"
#include "../stitching/single_stitch.hpp"
#include "../stitching/paired_stitch.hpp"
#include "../stitching/krinon_stitch.hpp"

#include <cstdlib>
#include <iostream>
#include <stdexcept>

namespace krinon::star2711b {
namespace {
Failure unavailableBackend(std::string message) {
    return {ErrorKind::Config, Stage::Plan, {}, 1, std::move(message)};
}
}

void MappingBackendOptions::requireSearchExtension(const std::filesystem::path& directory) const {
    if (seed != "krinon") return;
    const auto path = directory / krinon_search_extension_file;
    if (std::filesystem::is_regular_file(path)) return;

    // Quote the directory so the suggested command also works with spaces and apostrophes.
    std::string quoted = "'";
    for (char c : directory.string()) {
        if (c == '\'') quoted += "'\\''";
        else quoted += c;
    }
    throw std::invalid_argument("Krinon seed search requires " + path.string() +
        ". Build the search extension with:\n  krinon-build-search-extension --genomeDir " + quoted + "'");
}

Result<std::shared_ptr<const ISeedFinder>> bindSeedBackend(std::string_view name,
    const std::filesystem::path& directory, SearchIndexLease index, ReferenceLease reference,
    std::shared_ptr<const SeedSearchPlan> plan, bool allow_compact) {
    if (name == "star") return StarSeedAlgorithmFactory{}.bind(std::move(index), std::move(reference), std::move(plan));
    if (name != "krinon") return unavailableBackend("unknown seed backend: " + std::string(name));
    KrinonExtensionBackend backend({}, plan->compatibility_policy.seedSearchLmax != 0);
    const auto* option = std::getenv("KRINON_SE_INDEX");
    const std::string_view layout = option ? option : "compact";
    if (allow_compact && layout != "compact" && layout != "dense")
        return unavailableBackend("KRINON_SE_INDEX must be compact or dense");
    const auto artifact = directory / krinon_search_extension_file;
    auto extension = allow_compact && !plan->compatibility_policy.seedSearchLmax && layout == "compact"
        ? backend.loadCompact(artifact)
        : backend.load({std::string(krinon_search_extension_id), artifact, {}}, index, reference);
    if (auto* error = std::get_if<Failure>(&extension)) return *error;
    auto lease = std::get<IndexExtensionLease>(std::move(extension));
    if (allow_compact) {
        const auto& loaded = static_cast<const KrinonSearchExtension&>(*lease);
        std::clog << "KRINON_SE_INDEX requested=" << layout << " actual="
                  << (loaded.alignedRows() ? lease->identity().format_id : (loaded.shortSamples() ? "compact" : "dense")) << '\n';
    }
    auto bundle = bindIndexExtensions(std::move(index), std::move(reference), std::span(&lease, 1));
    if (auto* error = std::get_if<Failure>(&bundle)) return *error;
    return makeKrinonSeedFinder(std::get<SearchIndexBundle>(bundle), std::move(plan));
}

Result<std::shared_ptr<const IWindowBuilder>> bindWindowBackend(std::string_view name, ReferenceLease reference) {
    if (name == "star") return makeStarWindowBuilder(std::move(reference));
    if (name == "krinon") return makeKrinonWindowBuilder(std::move(reference));
    return unavailableBackend("unknown window backend: " + std::string(name));
}

Status requireAvailableStitchBackend(std::string_view name) {
    if (name == "star" || name == "krinon") return std::monostate{};
    return unavailableBackend("unknown stitch backend: " + std::string(name));
}

Result<std::shared_ptr<const ISingleStitcher>> bindSingleStitchBackend(std::string_view name, ReferenceLease reference) {
    if (name == "star") return makeStarSingleStitcher(std::move(reference));
    if (name == "krinon") return makeKrinonSingleStitcher(std::move(reference));
    return unavailableBackend("unknown stitch backend: " + std::string(name));
}

Result<std::shared_ptr<const IPairedStitcher>> bindPairedStitchBackend(std::string_view name, ReferenceLease reference) {
    if (name == "star") return makeStarPairedStitcher(std::move(reference));
    if (name == "krinon") return makeKrinonPairedStitcher(std::move(reference));
    return unavailableBackend("unknown stitch backend: " + std::string(name));
}

} // namespace krinon::star2711b
