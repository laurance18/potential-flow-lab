// panel_method.hpp: closed bodies in 3D by the source panel method (Hess & Smith; Katz & Plotkin, 10.4), the
// counterpart of the 2D mode's core/panel_method.hpp.
//
// A body's surface is cut into flat panels with four corners, each carrying a source sheet of constant strength
// sigma (volume flow per unit area). The strengths follow from no flow through the surface: at each panel's
// centroid (its control point) the velocity along the outward normal n, from every panel and from the rest of the
// flow, must vanish,
//     sigma_i / 2 + sum_{j != i} sigma_j A_ij + V_others . n_i = 0,
// where sigma_i / 2 is the panel's own flow just outside it and A_ij the flow along n_i of panel j with unit
// strength. All the bodies of a scene and their images in the walls are solved together. The surface is then a
// stream surface, exactly at the control points, and the velocity there is along it.
//
// One panel with corners c_1 .. c_4, counter-clockwise seen from outside, gives
//     V = sigma / (4 pi) (sum_e m_e L_e +- n Omega),    L_e = ln((r_1 + r_2 + d) / (r_1 + r_2 - d)),
// with, for each edge e, its length d, the distances r_1 and r_2 of its ends, and the unit vector m_e in the plane
// of the panel out across it. Omega is the solid angle the panel is seen under, + in front of it and - behind.
// The potential is
//     phi = -sigma / (4 pi) (sum_e q_e L_e - |h| Omega),
// q_e being the distance to the edge along m_e and h the height above the plane. L_e grows without limit towards an
// edge, but between two panels of a smooth surface the two terms nearly cancel.
//
// How accurate it is: with 24 x 32 panels the typical error of Cp on a sphere is 0.003 (0.03 on a blunt disc broadside
// on, where Cp goes down to -4), and largest beside pointed poles. The flow away from the body is about 3% too weak,
// and that error only halves with half the panel size: a flat panel leaves out the flow that a curved one makes
// through its own centre. Putting it back mends the flow far away but makes Cp ten times worse, so it is left out.
// A body needs to be thicker than its panels are wide.
//
// Inside a body the sheets make a flow of their own that means nothing.
#pragma once

#include "core3d/elements.hpp"
#include "core3d/vec3.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <vector>

namespace pfl::flow3d {

// A closed surface as a grid of nodes: (rows + 1) rings from the nose to the tail with (columns + 1) nodes each, the
// last one where the first is. The rings turn so that (next ring) x (next column) points out of the body; the first
// and the last ring may be a point.
struct SurfaceGrid {
    std::size_t rows = 0;
    std::size_t columns = 0;
    std::vector<Vec3> nodes;

    std::size_t node(std::size_t row, std::size_t column) const { return row * (columns + 1) + column; }
    std::size_t panel(std::size_t row, std::size_t column) const { return row * columns + column; }
};

// An ellipsoid with its semi-axes along x, y and z, its rings evenly spaced in the eccentric angle from the pole at
// -x to the one at +x.
SurfaceGrid ellipsoidGrid(Vec3 centre, Vec3 semiAxes, std::size_t rows, std::size_t columns);

struct SourcePanel {
    std::array<Vec3, 4> corners; // moved into one plane; two are the same in a triangle
    std::array<Vec3, 4> across;  // m_e, of the edge from corner e to the next
    std::array<double, 4> edges{}; // their lengths
    Vec3 centre;                 // the centroid: the control point
    Vec3 normal;                 // outwards
    double area = 0.0;

    // For unit strength. On the panel itself the velocity is that just in front of it.
    Vec3 velocity(Vec3 p) const;
    double potential(Vec3 p) const;
    Gradient velocityGradient(Vec3 p) const;
    // Seen from p: > 0 in front, < 0 behind.
    double solidAngle(Vec3 p) const;
};

// The panels of a body, or of its mirror image in a wall.
struct SourcePanels {
    std::size_t body = 0; // the index of the body whose strengths it has: its own, or the mirrored one
    bool reversed = false; // after an odd number of reflections, which turn the order of the columns round
    SurfaceGrid grid;     // panel (row, column) lies between the nodes (row, column) and (row + 1, column + 1)
    std::vector<SourcePanel> panels;
    std::vector<double> strengths; // sigma
    Box3 box;                      // round the nodes

    // The panel of the body itself that panel j mirrors.
    std::size_t unknown(std::size_t j) const { return reversed ? j - j % grid.columns + (grid.columns - 1 - j % grid.columns) : j; }

    Vec3 velocity(Vec3 p) const;
    double potential(Vec3 p) const;
    Gradient velocityGradient(Vec3 p) const;
    bool contains(Vec3 p) const; // inside the body
    double area() const;
    // The sum of sigma times area: 0 for the exact flow round a closed body.
    double netSource() const;
};

// The panels of a surface, with no strengths yet.
SourcePanels makeSourcePanels(SurfaceGrid grid, std::size_t body);

SourcePanels mirrored(const SourcePanels& panels, const SymmetryPlane& wall);

// Finds and sets the strengths of every surface. The bodies come first, body i with index i; their images follow.
// `others` is the velocity of the rest of the flow.
void solveSourcePanels(std::vector<SourcePanels>& surfaces, std::size_t bodies, const std::function<Vec3(Vec3)>& others);

} // namespace pfl::flow3d
