#pragma once

#include "../reference/genome.hpp"
#include "../sam/original_coordinates.hpp"

#include <stdexcept>

namespace krinon::star2711b {

// The mapper always uses the search reference. Headers, SAM writers,
// junction reduction and quantification share the reporting coordinates.
class ReportingReference {
public:
    ReportingReference(const GenomeReferenceData& source, const std::filesystem::path& dir,
                       bool project, std::uint64_t minimum)
        : view_(source.view()) {
        if (!project) return;
        auto loaded=loadGenomeReference(dir/"OriginalGenome");
        if (auto* e=std::get_if<Failure>(&loaded)) throw std::runtime_error(e->message);
        original_=std::get<std::shared_ptr<const GenomeReferenceData>>(std::move(loaded));
        view_=original_->view();
        coordinates_.emplace(dir/"transformGenomeBlocks.tsv",source.storage().metadata,view_,minimum);
    }
    const OriginalCoordinates* coordinates() const { return coordinates_ ? &*coordinates_ : nullptr; }
    ReferenceView view() const { return view_; }
private:
    std::shared_ptr<const GenomeReferenceData> original_;
    ReferenceView view_;
    std::optional<OriginalCoordinates> coordinates_;
};

} // namespace krinon::star2711b
