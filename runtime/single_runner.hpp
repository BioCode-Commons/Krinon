#pragma once

// Legacy runner interface. run() returns a configuration error. The CLI uses runSingleSam.

#include <memory>
#include "single_plan.hpp"
#include "report.hpp"
#include "commit.hpp"
#include "../reads/prepare.hpp"
#include "../output/sink.hpp"

namespace krinon::star2711b {

class SingleEndRunner {
public:
    Result<RunReport> run(const SingleRunPlan&, IReadSource&, ISingleReadPreparer&, IOutputSink&);
    void cancel() noexcept;
private:
    struct Impl;
    std::shared_ptr<Impl> impl_;
};

} // namespace krinon::star2711b
