#include "krinon_match_run.hpp"
#include <cstdlib>
#include <iostream>

namespace krinon::star2711b::krinon_stitch::match_run {
bool word_enabled = false;
Result<Mode> resolveMode(std::string_view requested) {
    if (requested == "scalar") return Mode::Scalar;
    if (requested == "word") return Mode::Word;
    return Failure{ErrorKind::Config, Stage::Stitch, {}, 1,
        "KRINON_MATCH_RUN must be scalar or word"};
}
Status initialize() {
    static const Status initialized = []() -> Status {
        const char* env = std::getenv("KRINON_MATCH_RUN");
        const std::string_view requested = env ? env : "scalar";
        const auto result = resolveMode(requested);
        if (const auto* error = std::get_if<Failure>(&result)) return *error;
        word_enabled = std::get<Mode>(result) == Mode::Word;
        std::cerr << "KRINON_MATCH_RUN requested=" << requested << " actual="
                  << (word_enabled ? "word" : "scalar") << '\n';
        return std::monostate{};
    }();
    return initialized;
}
} // namespace krinon::star2711b::krinon_stitch::match_run
