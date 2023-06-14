#ifndef PATCHES_HH
#define PATCHES_HH

#include "AllocatorCpu.h"

namespace DmrgHpc {

class Patches {

public:

    // Alberto: Make copies of this like: left_size_(left_size)
    Patches(SizeType left_size,
            SizeType right_size,
            SizeType target_up,
            SizeType target_down)
    {}

    SizeType generateCombinedPatches(SizeType keep_left_states,
                                     SizeType keep_right_states) const
    {
        // Alberto: Take code from Ed's
        return 1;
    }

    SizeType hilbertSize() const
    {
        // Alberto: Take code from Ed's
        return 1;
    }

private:

    SizeType left_size_;
};
}
#endif // PATCHES_HH
