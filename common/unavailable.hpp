#pragma once

#include <string>
#include <utility>
#include "types.hpp"

namespace krinon::star2711b {

// Reserved backends report a configuration error before output begins.
inline Failure unavailable(Stage stage, std::string component) {
    return Failure{ErrorKind::Config, stage, std::nullopt, 1,
                   std::move(component) + " backend is not installed"};
}

} // namespace krinon::star2711b
