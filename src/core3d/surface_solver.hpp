// surface_solver.hpp: finds the strengths of the wings' vortices and the bodies' sources together, so that nothing
// flows through any of their panels.
//
// With the unknown circulations G of the wings and source strengths S of the bodies, the conditions at their control
// points are
//     W G + B S = g    (wings: W is what the vortices do to each other, B what the sources do to them)
//     C G + D S = s    (bodies)
// g and s being minus the flow of everything else across the panels. W is solved directly, which leaves
// (D - C W^-1 B) S = s - C W^-1 g for the bodies. There the diagonal, 1/2, outweighs the rest, so that a few
// iterations are enough.
#pragma once

#include "core3d/panel_method.hpp"
#include "core3d/vortex_lattice.hpp"

#include <cstddef>
#include <functional>
#include <vector>

namespace pfl::flow3d {

// Finds and sets all strengths. Wing i comes i-th in `lattices` and body i in `surfaces`, `wings` and `bodies` of
// them; their images follow. `others` is the velocity of the rest of the flow.
void solveSurfaces(std::vector<VortexLattice>& lattices, std::size_t wings, std::vector<SourcePanels>& surfaces, std::size_t bodies,
                   const std::function<Vec3(Vec3)>& others);

} // namespace pfl::flow3d
