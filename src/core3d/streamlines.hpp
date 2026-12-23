// streamlines.hpp: streamlines and body surfaces of a 3D flow.
//
// A 3D flow has no stream function, so lines are traced: classical RK4 along the direction of the
// velocity, with steps that shorten near the centre of a source or doublet and near a vortex. Lines that close, round a
// vortex, end where they began. Solid bodies keep them out (FlowField::guidedVelocity()).
//
// Bodies that the elements make between them are found the way 2D ones are, from their stagnation points. Where a stream divides on the
// nose of a body, two eigenvalues of the velocity gradient are positive (the flow spreads over the
// surface) and one is negative (the oncoming stream). The streamlines that leave the point in the
// plane of the two positive ones cover the body's surface, so tracing a ring of them gives the surface
// itself, whatever its shape. They are cut at common values of the potential phi, which makes a tidy
// mesh: lines of constant phi cross the streamlines at right angles.
#pragma once

#include "core3d/flow_field.hpp"
#include "core3d/scene.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace pfl::flow3d {

struct Streamline {
    std::vector<Vec3> points; // in the direction of the flow
    std::vector<double> speeds;
};

struct StreamlineSettings {
    Box3 box;
    SeedPattern pattern = SeedPattern::Grid;
    int density = 9;
    double sheetOffset = 0.0;
};

// The free stream's lines start where they enter the box, `density` of them across it. Without a free
// stream they leave every source, end in every sink and loop round every doublet and vortex instead. Wings in a
// stream get a few more, close round each tip, where the grid would mostly miss the vortices, and so do vortex
// rings, round which fluid circulates that the grid never reaches.
std::vector<Streamline> computeStreamlines(const FlowField& field, const StreamlineSettings& settings, double referenceSpeed);

struct BodySurface {
    // rings x lines points; ring 0 is just behind the front stagnation point and every ring runs the
    // same way round.
    std::size_t rings = 0;
    std::size_t lines = 0;
    std::vector<Vec3> points;
    std::vector<double> speeds;
    Vec3 front;
    Vec3 upstream;    // unit vector out of the body at the front
    bool closed = false; // ends in a rear stagnation point; otherwise it runs out of the box
    Vec3 rear;           // the rear stagnation point, or the middle of the last ring

    double maxSpeed = 0.0;

    std::size_t index(std::size_t ring, std::size_t line) const { return ring * lines + line % lines; }
};

// The surface of every body with a nose in `points` (needs a free stream). Points on solid bodies are not among them:
// those have a surface of their own.
std::vector<BodySurface> findBodies(const FlowField& field, std::span<const StagnationPoint> points, const Box3& box);

} // namespace pfl::flow3d
