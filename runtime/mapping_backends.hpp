#pragma once

#include "../seed_search/interface.hpp"
#include "../window/interface.hpp"
#include "../stitching/single_interface.hpp"
#include "../stitching/paired_interface.hpp"

namespace krinon::star2711b {

struct MappingBackendOptions {
    std::string seed = "star", window = "star", stitch = "star";

    static MappingBackendOptions singleEndDefaults(const std::filesystem::path& directory);
    bool allKrinon() const {
        return seed == "krinon" && window == "krinon" && stitch == "krinon";
    }
};

Result<std::shared_ptr<const ISeedFinder>> bindSeedBackend(std::string_view,
    const std::filesystem::path&, SearchIndexLease, ReferenceLease,
    std::shared_ptr<const SeedSearchPlan>);
Result<std::shared_ptr<const IWindowBuilder>> bindWindowBackend(std::string_view, ReferenceLease);
Status requireAvailableStitchBackend(std::string_view);
Result<std::shared_ptr<const ISingleStitcher>> bindSingleStitchBackend(std::string_view, ReferenceLease);
Result<std::shared_ptr<const IPairedStitcher>> bindPairedStitchBackend(std::string_view, ReferenceLease);

} // namespace krinon::star2711b
