#pragma once

#include "../reads/clip.hpp"
#include <array>
#include <memory>
#include <vector>
#include <string>
#include <string_view>

namespace krinon::star2711b {

class ClipOptions {
  public:
    void parse(std::string_view, int, char**, int&);
    std::shared_ptr<const ReadClipping> build(unsigned mates) const;

  private:
    enum Field { Fixed, Adapter, Mismatch, After };
    std::array<std::array<std::vector<std::string>, 4>, 2> values_;
    bool cr4_ = false;
};

} // namespace krinon::star2711b
