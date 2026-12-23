// vortex_lattice.hpp: thin wings as lifting surfaces, solved with the vortex lattice method (Katz &
// Plotkin, 12.3; Anderson, 5.5). The 3D counterpart of the 2D mode's thin airfoil (core/vortex_sheet.hpp).
//
// The camber surface is cut into M x N panels, evenly spaced along the chord and closer together
// towards the tips along the span (y = -(b/2) cos(j pi / N)). Every panel carries a vortex ring of strength
// Gamma: its front side is the bound vortex on the panel's quarter-chord line, its back side that of the
// panel behind. The rings of the last row are open: they end at the trailing edge, and their sides go on
// downstream for ever, straight along the free stream. That is the wake. It leaves the trailing edge with
// the strength the last row has there, which is the Kutta condition, and it carries no load because it
// lies along the stream. (A real wake rolls up behind the tips; this one stays flat, which hardly changes
// the loads on the wing.)
//
// The M N strengths follow from no flow through the surface at the panels' control points, at three
// quarters of each panel's chord and half way in the angle j pi / N across it. The quarter and
// three-quarter points give a flat plate its exact 2D lift for any M, and the angles an elliptical wing
// its exact induced drag up to the factor sin(d) / d, d = pi / 2N. All the wings of a scene are solved
// together, with the solid bodies, everything else in the flow and the images of the walls (surface_solver.hpp).
//
// The velocity of a straight vortex of strength Gamma from p1 to p2, with a = p - p1, b = p - p2:
//     V = Gamma / (4 pi) (a x b) (|a| + |b|) / (|a| |b| (|a| |b| + a . b)),
// and of one from p1 to infinity along the unit vector d
//     V = Gamma / (4 pi) (d x a) / (|a| (|a| - a . d)).
// Both are infinite on the vortex. A wing's surface is really a smooth sheet of vorticity, so inside a
// core of radius eps the velocity falls to zero in proportion to the distance, as in a Rankine vortex;
// outside it is exact. The core is a little smaller than the distance to the nearest control point, so
// it does not enter the solution of the wing itself.
//
// The forces are those of the Kutta-Joukowski theorem on every vortex on the wing, F = rho Gamma V x l, V
// being the velocity at its middle without its own. Only the drag a wing causes itself is taken from its wake
// far downstream instead (the Trefftz plane), where it is more accurate. The induced drag of all the wings
// together follows from their wakes alone, which is a check on the sum.
#pragma once

#include "core3d/elements.hpp"
#include "core3d/vec3.hpp"

#include <cstddef>
#include <vector>

namespace pfl::flow3d {

struct FlowField;

// Straight vortices, their coordinates side by side so that a loop over them is fast.
struct VortexLines {
    std::vector<double> ax, ay, az, bx, by, bz; // from a to b; in a set of endless ones from a, without b
    std::vector<double> strength;               // Gamma / (4 pi)
    std::vector<double> core;                   // see vortex_lattice.cpp

    std::size_t size() const { return strength.size(); }
};

// The lattice of a wing, or of its mirror image in a wall. Row i counts from the leading edge, column j
// from the left tip.
struct VortexLattice {
    std::size_t element = 0;   // the scene element it was made from
    std::size_t wing = 0;      // the index of the wing whose strengths it has: its own, or the mirrored one
    double handedness = 1.0;   // -1 after an odd number of reflections, which turn vortices round
    std::size_t rows = 0;      // M
    std::size_t columns = 0;   // N
    std::vector<Vec3> corners; // (M + 1) x (N + 1) panel corners
    std::vector<Vec3> nodes;   // (M + 1) x (N + 1): the ends of the bound vortices; the last row is the trailing edge
    std::vector<Vec3> controlPoints; // M x N, with the unit normals (up) there
    std::vector<Vec3> normals;
    std::vector<Vec3> loadPoints;  // M x N: on each bound vortex, where the control point is across the panel
    std::vector<double> coreRadii; // M x N
    Vec3 wake{1.0, 0.0, 0.0};      // unit vector the wake runs along

    std::vector<double> circulation; // M x N ring strengths; > 0 lifts a wing in a stream from its leading edge
    VortexLines bound;               // on the wing, from the strengths
    VortexLines trailing;            // the wake

    // For distance(): the box round the wing in a frame whose first axis is the wake's.
    Vec3 frameU, frameV;
    Vec3 low, high;
    double panelSize = 0.0; // a typical distance between vortices along the chord

    std::size_t panel(std::size_t row, std::size_t column) const { return row * columns + column; }
    std::size_t node(std::size_t row, std::size_t column) const { return row * (columns + 1) + column; }

    Vec3 velocity(Vec3 p) const;
    Gradient velocityGradient(Vec3 p) const;
    // Jumps by the circulation across the wing and its wake.
    double potential(Vec3 p) const;
    // To a box round the wing and its wake: 0 inside, never more than the true distance.
    double distance(Vec3 p) const;
};

// The lattice of a wing in a stream along `stream` (zero: the wake leaves along the chord), with no strengths yet.
VortexLattice makeLattice(const Wing& wing, std::size_t element, std::size_t index, Vec3 stream);

VortexLattice mirrored(const VortexLattice& lattice, const SymmetryPlane& wall);

// True if the two have their vortices in the same places, in either order across the span: a symmetric
// wing is its own image in a wall down its middle.
bool coincide(const VortexLattice& a, const VortexLattice& b, double tolerance);

// For the solution (surface_solver.hpp). Adds to `row`, one number per ring, the velocity along n at p of every ring of
// `lattice` with unit strength.
void addInfluence(const VortexLattice& lattice, Vec3 p, Vec3 n, double* row);
// Sets the ring strengths and the vortices that follow from them.
void setStrengths(VortexLattice& lattice, std::vector<double> circulation);

// --- What the wings do -----------------------------------------------------------------------

// One strip of panels from the leading to the trailing edge.
// Its lift is that of its bound vortices; the small force on the chordwise ones is only in the totals.
struct SpanStation {
    double eta = 0.0;   // y / (b / 2) of its middle
    double chord = 0.0;
    double lift = 0.0;  // c_l, from the lift per unit span and the local chord
    double circulation = 0.0; // Gamma round the section
};

// The coefficients use the free stream's dynamic pressure and the wing's planform area S, and C_m also its
// mean aerodynamic chord. Lift is at right angles to the stream and to the span.
struct WingLoads {
    std::size_t element = 0;
    Wing shape;
    double alpha = 0.0;       // angle of attack of the root chord
    double lift = 0.0;        // C_L
    double inducedDrag = 0.0; // C_Di
    double sideForce = 0.0;   // C_Y, along the span to the right
    double moment = 0.0;      // C_m about the quarter-chord point of the mean aerodynamic chord, > 0 nose up
    std::vector<SpanStation> stations; // from the left tip to the right one
    std::vector<double> deltaCp;       // M x N: Cp below minus Cp above, on average over each panel

    // C_L^2 / (pi AR C_Di): 1 for an elliptical lift distribution alone in the stream. 0 without drag.
    double spanEfficiency() const;
};

// Needs a free stream; empty without one.
std::vector<WingLoads> wingLoads(const std::vector<Wing>& shapes, const FlowField& field);

// The induced drag of all the wings together, D / (rho V_inf^2 / 2), an area, from the wake far downstream.
double wakeDragArea(const FlowField& field);

// The largest |V . n| at the control points of the wings, relative to V_inf (or to the largest |V|
// there, without a stream): 0 to rounding for a solved flow.
double wingLeakage(const FlowField& field);

} // namespace pfl::flow3d
