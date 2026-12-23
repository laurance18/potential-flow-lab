// vortex_patch.hpp: a round patch of vorticity, made of many small vortices.
//
// The patch is the classical model of a vortex with a core (Rankine): vorticity spread evenly over a
// disc of radius R, total circulation Gamma. Outside, the flow is that of a point vortex Gamma at the
// centre; inside, the fluid turns like a solid body, V_theta = -Gamma r / (2 pi R^2), and is therefore
// rotational: it has no velocity potential there, nor one Bernoulli constant.
//
// It is made of N equal vortices laid out evenly (a sunflower's spiral), so that it can change shape when
// vortices are free (core/vortex_motion.hpp): two patches of the same sign closer than about 3.3 radii
// wind round each other and merge. Each small vortex has a smooth core a little wider than their
// spacing instead of an infinite velocity at its centre (core/vortex_cloud.hpp), so the patch's edge is
// blurred by about that much.
#pragma once

#include "core/vec2.hpp"

#include <optional>
#include <string>
#include <vector>

namespace pfl {

inline constexpr int k_minPatchVortices = 50;
inline constexpr int k_maxPatchVortices = 2000;

struct VortexPatch {
    double circulation = 1.0; // Gamma of the whole patch; > 0 clockwise
    Vec2 position;            // the centroid of its vortices
    double radius = 1.0;      // R, of the round patch
    int count = 400;          // N
    bool pinned = false;      // stays as it is when the scene's vortices are free
    // Where the vortices are, relative to `position` and in units of `radius`, once the patch has been
    // deformed. Empty (or of another size than `count`): the round patch.
    std::vector<Vec2> shape;

    bool deformed() const { return shape.size() == static_cast<std::size_t>(count); }

    friend bool operator==(const VortexPatch&, const VortexPatch&) = default;
};

std::optional<std::string> vortexPatchError(const VortexPatch& patch);

// The positions of its vortices.
std::vector<Vec2> patchVortices(const VortexPatch& patch);

// Moves its vortices to `positions` (`count` of them).
void setPatchVortices(VortexPatch& patch, const std::vector<Vec2>& positions);

// The radius of the core of each of its vortices.
double patchCore(const VortexPatch& patch);

} // namespace pfl
