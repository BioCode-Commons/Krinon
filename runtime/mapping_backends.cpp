#include "mapping_backends.hpp"
#include "../seed_search/star_search.hpp"
#include "../seed_search/krinon_search.hpp"
#include "../window/star_window.hpp"
#include "../window/krinon_window.hpp"
#include "../stitching/single_stitch.hpp"
#include "../stitching/paired_stitch.hpp"
#include "../stitching/krinon_stitch.hpp"

namespace krinon::star2711b {
namespace {
Failure unavailableBackend(std::string message) {
    return {ErrorKind::Config, Stage::Plan, {}, 1, std::move(message)};
}
}

MappingBackendOptions MappingBackendOptions::singleEndDefaults(const std::filesystem::path& directory) {
    // genomeGenerate alone produces the base index. If an extension is present,
    // let the normal loader verify its identity and report any errors.
    std::error_code error;
    if (std::filesystem::exists(directory / krinon_search_extension_file, error) || error)
        return {"krinon", "krinon", "krinon"};
    return {};
}

Result<std::shared_ptr<const ISeedFinder>> bindSeedBackend(std::string_view name,
    const std::filesystem::path& directory, SearchIndexLease index, ReferenceLease reference,
    std::shared_ptr<const SeedSearchPlan> plan) {
    if (name == "star") return StarSeedAlgorithmFactory{}.bind(std::move(index), std::move(reference), std::move(plan));
    if (name != "krinon") return unavailableBackend("unknown seed backend: " + std::string(name));
    KrinonExtensionBackend backend({}, plan->compatibility_policy.seedSearchLmax != 0);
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
