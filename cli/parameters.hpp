#pragma once

#include <string>
#include <vector>

namespace krinon::star2711b {

// Own expanded argument strings until the selected command returns.
class Parameters {
public:
    Parameters(int argc,char** argv);
    int count() const { return static_cast<int>(values_.size()); }
    char** data() { return pointers_.data(); }
private:
    std::vector<std::string> values_;
    std::vector<char*> pointers_;
};

} // namespace krinon::star2711b
