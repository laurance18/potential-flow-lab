// flow_field.hpp: superposition of 3D flow elements, bounded by symmetry walls.
//
// buildFlowModel() (scene.hpp) fills it: the scene's sources, doublets and vortices with their wall images,
// and the uniform flows reduced to what the walls allow. Within k_singularRadius of the centre of a source or
// doublet, or of a vortex, its own term is left out, so the total stays finite; callers that should stop near
// one (streamlines, particles) ask singularDistance(). Wings have no singular points: the velocity is finite
// on them.
//
// The inside of a solid body is not in the flow. Its panels let nothing through at their control points, but a
// little between them, so what drifts with the flow (streamlines, particles, dye) follows guidedVelocity(), which
// keeps it outside.
#pragma once

#include "core3d/elements.hpp"
#include "core3d/panel_method.hpp"
#include "core3d/vortex_lattice.hpp"

#include <cstddef>
#include <optional>
#include <vector>

namespace pfl::flow3d {

inline constexpr double k_singularRadius = 1e-9;

struct FlowField {
    Vec3 freeStream;
    std::vector<PointSource> sources;   // images included
    std::vector<PointDoublet> doublets; // images included
    std::vector<VortexLine> lines;      // images included
    std::vector<VortexRing> rings;      // images included
    std::vector<SymmetryPlane> walls;   // the fluid is on the side their normals point to
    std::vector<VortexLattice> wings;   // solved; the wings themselves first, then their images
    std::vector<SourcePanels> bodies;   // likewise

    // Wings and bodies only turn a flow that is already there.
    bool empty() const { return freeStream == Vec3{} && !singular(); }
    // Whether it has any elements besides the stream, the walls, the wings and the bodies.
    bool singular() const { return !sources.empty() || !doublets.empty() || !lines.empty() || !rings.empty(); }
    // False if the potential jumps somewhere: circulation makes it depend on the way to a point.
    bool potentialIsSingleValued() const { return wings.empty() && lines.empty() && rings.empty(); }

    Vec3 velocity(Vec3 p) const;
    double potential(Vec3 p) const; // jumps across wings and their wakes, and beside vortices
    Gradient velocityGradient(Vec3 p) const;

    Vec3 velocityWithout(std::size_t body, Vec3 p) const; // without bodies[body]
    // velocity() to about 1e-4 of the stream, with the panels of the bodies in groups (panel_groups.hpp). Many times faster
    // near a body: for what is drawn or drifts, while loads, checks and exported fields take the exact ones.
    Vec3 quickVelocity(Vec3 p) const;
    double quickPotential(Vec3 p) const;
    Gradient quickVelocityGradient(Vec3 p) const;

    // False behind a wall and inside a body. A point on one is in the domain, to within `tolerance`.
    bool inDomain(Vec3 p, double tolerance = 1e-9) const;
    // The quick velocity to move something with. Within a thin skin of a body it has no part into the surface.
    Vec3 guidedVelocity(Vec3 p) const;
    // inDomain() for what follows guidedVelocity(): it may dip a little into a body, and is led out again.
    bool follows(Vec3 p, double wallTolerance = 1e-9) const;
    // Distance to the nearest centre of a source or doublet, or vortex; infinite if there is none.
    double singularDistance(Vec3 p) const;
    // The longest step that still follows the flow past the wings, their wakes and the bodies; infinite without any.
    double surfaceStep(Vec3 p) const;
};

// Median speed over a grid of points in the part of `box` that is in the flow: a scale for colours,
// animation speed and tolerances. 0 if there is no flow.
double typicalSpeed(const FlowField& field, const Box3& box, int gridSize = 10);

// Points in `box` where the velocity is zero, found with Newton's method from a grid of starting
// points and from where each source, doublet or ring alone would stop the free stream. `referenceSpeed` sets
// what counts as zero. Curves of stagnation points, where the velocity gradient is singular, are not
// reported, nor are points on a wing or a body, where the panels only give the flow between them.
struct StagnationPoint {
    Vec3 position;
    Eigen gradient; // of the velocity there; the eigenvalues add up to zero. Not on a body
    std::optional<std::size_t> body; // the solid body whose surface it is on (scene.hpp: stagnationPoints())
};
std::vector<StagnationPoint> findStagnationPoints(const FlowField& field, const Box3& box, double referenceSpeed);

// Cp = 1 - |V|^2 / V_inf^2 (Bernoulli).
constexpr double pressureCoefficient(double speed, double freeStreamSpeed) {
    const double ratio = speed / freeStreamSpeed;
    return 1.0 - ratio * ratio;
}

} // namespace pfl::flow3d
