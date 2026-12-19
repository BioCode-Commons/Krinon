#pragma once

#include "records.hpp"
#include "../sam/model.hpp"
#include "../reference/view.hpp"

#include <atomic>
#include <fstream>
#include <mutex>

namespace krinon::star2711b::chimeric {

class Detector {
public:
    Detector(Config,const ScoreConfig&,std::span<const BaseCode>,const ReferenceMetadata&,
             const std::string& prefix,std::vector<std::string> groups);
    void openRecords(ReferenceView,const SamAttributes&,SamConfig,const std::string& prefix,
                     std::span<const std::byte> header);
    bool detect(const MappingRead&,std::string_view name,const CandidateSet&,const SelectionResult&,
                const FilterDecision&,FragmentId,ProjectedOutput&,const RecordInput&,unsigned paired_length=0);
    void finish(const std::string& command);
private:
    std::optional<Records> records_;
    Config config_;
    ScoreConfig score_;
    std::span<const BaseCode> genome_;
    const ReferenceMetadata& ref_;
    std::vector<std::string> groups_;
    std::ofstream junctions_;
    std::mutex mutex_;
    std::atomic<std::uint64_t> reads_{},unique_{},multi_{};
};

} // namespace krinon::star2711b::chimeric
