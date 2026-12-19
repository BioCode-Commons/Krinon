#pragma once

#include "../reads/raw.hpp"
#include "../output/sink.hpp"
#include "../splice_junction/interface.hpp"

#include <cstdio>

namespace krinon::star2711b {

// One file per worker, opened only after the first read requiring a retry.
// Batch boundaries preserve ordinal-based access to barcodes and FASTX.
class DeferredReads {
public:
    void save(const RawFragment&,const OutputBatch&);
    void endBatch();
    void rewind();
    std::optional<ReadBatch> next();
    FragmentJunctions observations{};
private:
    std::unique_ptr<std::FILE,decltype(&std::fclose)> file_{nullptr,&std::fclose};
    bool open_batch_=false;
    std::size_t batches_=0;
};

} // namespace krinon::star2711b
