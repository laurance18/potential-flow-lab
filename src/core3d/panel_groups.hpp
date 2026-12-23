// panel_groups.hpp: the flow of many source panels, quickly.
//
// The exact flow of a panel takes four logarithms and an arctangent, and every point needs that of every panel. But
// from far away a patch of panels looks like a point. With q the strength times the area of a piece of it at s from the
// patch's centre, and r the way from the centre to the point,
//     phi = -(1 / 4 pi) (M / r + D . r / r^3 + r . Q r / (2 r^5) + ...),
//     M = sum q,   D = sum q s,   Q = sum q (3 s s - s^2 I),
// a source, a doublet and a quadrupole. The next term grows with sum |q| s^3 and falls with r^-5 in the velocity, which
// tells how far away a patch must be for a given error.
//
// The patches form a tree: the whole surface, cut in two across its longer side again and again, down to the single
// panels. From the top, each patch that is far enough away is used as it is, and the others are taken apart; only the
// few panels next to the point need their exact flow.
#pragma once

#include "core3d/elements.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace pfl::flow3d {

struct SourcePanels;

struct PanelGroup {
    Vec3 centre;
    double near2 = 0.0; // the square of the distance from which on it may be used
    double charge = 0.0;                    // M
    Vec3 dipole;                            // D
    std::array<double, 6> quadrupole{};     // Q: xx, yy, zz, xy, xz, yz
    std::uint32_t next = 0;                 // the first group after it that is not a part of it
    std::uint32_t panel = 0xffffffff;       // of a single panel, its index

    bool single() const { return panel != 0xffffffff; }
};

// Every group before its two halves, for the strengths that the panels have now. Of a mirror image the groups are the
// mirrored ones, so that nothing flows through the wall between them.
std::vector<PanelGroup> groupPanels(const SourcePanels& body);

// At r from its centre.
Vec3 velocity(const PanelGroup& group, Vec3 r);
double potential(const PanelGroup& group, Vec3 r);
Gradient velocityGradient(const PanelGroup& group, Vec3 r);

} // namespace pfl::flow3d
