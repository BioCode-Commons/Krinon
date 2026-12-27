#pragma once

// Legacy runner interface. run() returns a configuration error. The CLI uses runPairedSam.

#include <memory>
#include "paired_plan.hpp"
#include "report.hpp"
#include "commit.hpp"
#include "../reads/prepare.hpp"
#include "../output/sink.hpp"

namespace krinon::star2711b {

class PairedEndRunner {
public:
    Result<RunReport> run(const PairedRunPlan&, IReadSource&, IPairedReadPreparer&, IOutputSink&);
    void cancel() noexcept;
private:
    struct Impl;
    std::shared_ptr<Impl> impl_;
};

} // namespace krinon::star2711b
