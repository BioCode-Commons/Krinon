#pragma once

namespace krinon::star2711b {

struct TranscriptOptions {
    bool enabled=false, allow_indels=false, allow_clips=false;
    int compression=1;
    bool write() const { return enabled && compression!=-2; }
};

} // namespace krinon::star2711b
