// dye.hpp: dye rakes of the 3D mode. The dye they release is that of core/dye.hpp, in space.
#pragma once

#include "core/dye.hpp"
#include "core3d/vec3.hpp"

#include <optional>
#include <string>
#include <vector>

namespace pfl::flow3d {

// A straight segment with evenly spaced emitters.
struct DyeRake {
    Vec3 start{-3.0, 0.0, -1.0};
    Vec3 end{-3.0, 0.0, 1.0};
    int emitters = 9;

    friend bool operator==(const DyeRake&, const DyeRake&) = default;
};

inline constexpr int k_maxRakeEmitters = 32; // each streak is a tube of its own to draw

// From start to end inclusive (the midpoint for one emitter).
std::vector<Vec3> emitterPositions(const DyeRake& rake);

// Why the rake is invalid, or nullopt if it is fine.
std::optional<std::string> dyeRakeError(const DyeRake& rake);

using DyeEmitter = BasicDyeEmitter<Vec3>;
using DyePoint = BasicDyePoint<Vec3>;
using DyeStreak = BasicDyeStreak<Vec3>;
using DyeSettings = BasicDyeSettings<Box3>;
using DyeSystem = BasicDyeSystem<Vec3, Box3>;

} // namespace pfl::flow3d
