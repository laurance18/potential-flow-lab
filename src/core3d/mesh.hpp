// mesh.hpp: triangles and lines for the 3D view, built from the flow's lines and surfaces. Still no
// OpenGL here: render/scene3d_renderer.hpp uploads the vectors as they are.
#pragma once

#include "core3d/dye.hpp"
#include "core3d/flow_field.hpp"
#include "core3d/slice.hpp"
#include "core3d/streamlines.hpp"
#include "core3d/vec3.hpp"

#include <cstdint>
#include <functional>
#include <span>
#include <vector>

namespace pfl::flow3d {

// 8-bit red, green, blue and alpha in memory order (ImGui's IM_COL32).
using Color = std::uint32_t;
constexpr Color rgba(unsigned r, unsigned g, unsigned b, unsigned a = 255) { return r | (g << 8) | (b << 16) | (a << 24); }

// Blue (0) over cyan and yellow to red (1), as the tracer particles' shader.
Color speedColor(double t);

struct MeshVertex {
    float position[3];
    float normal[3]; // zero: not shaded
    Color color;
};

struct Mesh {
    std::vector<MeshVertex> vertices;
    std::vector<std::uint32_t> indices; // triangles

    void clear() {
        vertices.clear();
        indices.clear();
    }
};

struct LineVertex {
    float position[3];
    Color color;
};

// A round tube along `line`, coloured by `color` of the speed.
void addTube(Mesh& mesh, const Streamline& line, double radius, const std::function<Color(double)>& color);

// Cones along `line`, pointing with the flow, one every `spacing`.
void addArrows(Mesh& mesh, const Streamline& line, double spacing, double size, const std::function<Color(double)>& color);

void addCone(Mesh& mesh, Vec3 tip, Vec3 direction, double length, double radius, Color color);

// A small ball, to mark a point.
void addBall(Mesh& mesh, Vec3 center, double radius, Color color);

// The body's surface coloured by `color` of the speed; an open end is covered with a flat grey cap.
// Parts behind a wall are left out.
void addBody(Mesh& mesh, const BodySurface& body, const FlowField& field, const std::function<Color(double)>& color);

// A solid body, coloured by `color` of the speed, which changes evenly between the `velocities` at its control points.
// Parts behind a wall or inside another body are left out.
void addBody(Mesh& mesh, const SourcePanels& body, std::span<const Vec3> velocities, const FlowField& field,
             const std::function<Color(double)>& color);

// The edges of every `stride`-th row and column of its panels, just off the surface.
void addBodyLines(std::vector<LineVertex>& lines, const SourcePanels& body, const FlowField& field, Color color, double offset,
                  std::size_t stride = 1);

// The panels of a wing, each in the `color` of its pressure difference (`deltaCp`, as in WingLoads; all
// neutral if it is empty). Parts behind a wall are left out, here and below.
void addWing(Mesh& mesh, const VortexLattice& lattice, std::span<const double> deltaCp, const FlowField& field,
             const std::function<Color(double)>& color);

// The edges of the wing, and with `grid` those of its panels, just off both sides of the surface so that it
// does not hide them.
void addWingLines(std::vector<LineVertex>& lines, const VortexLattice& lattice, const FlowField& field, Color edge, Color grid,
                  double offset);

// The trailing vortices up to where they leave the box, as tubes: the strongest has the radius `radius`, and the
// area of the others goes with their strength.
void addWake(Mesh& mesh, const VortexLattice& lattice, const FlowField& field, const Box3& box, double radius, Color color);

// The part of a vortex in the box and the fluid, as a tube with arrows along its vorticity: round them the flow
// turns the way the fingers of the right hand curl.
void addVortex(Mesh& mesh, const VortexLine& vortex, const FlowField& field, const Box3& box, double radius, Color color);
void addVortex(Mesh& mesh, const VortexRing& vortex, const FlowField& field, const Box3& box, double radius, Color color);

struct DyeLook {
    double radius = 0.01;
    std::uint32_t pulse = 15; // releases of one brightness
    double maxAge = 12.0;     // the dye thins out over the last part of its life
    double widestGap = 0.5;   // two releases farther apart are not joined: they went round different sides
};
// A streak of dye as a tube, in pulses of `bright` and `dim`.
void addDye(Mesh& mesh, const DyeStreak& streak, const DyeLook& look, Color bright, Color dim);

// The cut through the flow, in the `color` of the velocity at each node and without shading, so that its colours are
// those of the scale. Cells that are not all in the fluid are left out.
void addSlice(Mesh& mesh, const SliceGrid& grid, const std::function<Color(Vec3)>& color);

// A flat convex polygon.
void addPolygon(Mesh& mesh, const std::vector<Vec3>& corners, Vec3 normal, Color color);

void addLine(std::vector<LineVertex>& lines, Vec3 a, Vec3 b, Color color);

} // namespace pfl::flow3d
