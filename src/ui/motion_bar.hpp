// motion_bar.hpp: the bar under the plot while View → Free vortices is on (core/vortex_motion.hpp).
//
// Play / Pause (Space) and Reset, the time in the flow's units, the speed of the animation, whether
// the vortices' paths are drawn, and what the vortices are doing: why they cannot move, or where some of
// them met. It is below the plot rather than on it, so it is not in pictures and recordings of the plot.
#pragma once

#include "core/scene.hpp"

#include <imgui.h>

#include <optional>
#include <string>

namespace pfl {

struct MotionBarState {
    bool playing = false;
    double time = 0.0;
    std::optional<std::string> obstacle;  // why nothing can move
    std::optional<std::string> collision; // the vortices that met, and where; only Reset goes on from there
};

struct MotionBarAction {
    bool togglePlay = false;
    bool reset = false;
    bool settingsChanged = false; // the speed or the paths, in `settings`
};

float motionBarHeight();

MotionBarAction drawMotionBar(ImVec2 pos, ImVec2 size, MotionSettings& settings, const MotionBarState& state);

} // namespace pfl
