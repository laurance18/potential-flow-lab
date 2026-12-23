// vortex_cloud.hpp: the velocity of thousands of vortices with smooth cores, and their wall images.
//
// The vortices of the vortex patches (core/vortex_patch.hpp). Each has the vorticity
// 3 Gamma / (pi a^2) (1 - r^2/a^2)^2 within its core radius a and none outside, so with s = r^2/a^2 it has
//     V_theta = -Gamma / (2 pi r)                          for r >= a: exactly a point vortex
//     V_theta = -Gamma / (2 pi r) (3 s - 3 s^2 + s^3)      for r < a: finite and smooth, 0 at the centre
//
// Summing N of them directly at every point of a picture is too slow. They are sorted into a tree
// (Barnes & Hut): a group far enough from the point is one multipole series about its centre, whose
// terms fall at least as 2^-k, and only the nearest vortices are summed one by one. The relative error
// is about 1e-6 or less.
//
// Walls: each image of the whole cloud is the cloud seen from the mirrored point, so a wall's normal
// velocity cancels to rounding. In a channel the copies repeat with period T; with E = exp(2 i pi z / T)
// the closed form of the row (see PeriodicRow in flow_element.hpp) is again a sum of poles,
//     k coth k(z - z0) = k + 2 k E0 / (E - E0),   k = i pi / T,
// so the same tree, built in the E plane, sums the infinite rows.
#pragma once

#include "core/flow_element.hpp"
#include "core/image_system.hpp"
#include "core/vec2.hpp"

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace pfl {

struct CloudVortex {
    Vec2 position;
    double circulation = 0.0; // > 0 clockwise
    double core = 0.0;        // radius a; 0: a point vortex
};

class VortexCloud {
public:
    VortexCloud(std::vector<CloudVortex> vortices, ImageGroup images);

    // W = u - i v at p, images included. A vortex at p itself with no core is left out.
    // `core`: the core of the vortex at p, if there is one; a pair then acts on each other with the
    // wider of their two cores, equally both ways, which conserves the momentum of free vortices.
    Complex complexVelocity(Vec2 p, double core = 0.0) const;
    Vec2 velocity(Vec2 p, double core = 0.0) const { return velocityFromW(complexVelocity(p, core)); }

    // F = phi + i psi, summed one by one. phi is NaN within a core, where it does not exist.
    Complex complexPotential(Vec2 p) const;

    // True within the core of a vortex (or of an image): the fluid there turns.
    bool rotational(Vec2 p) const;

    std::span<const CloudVortex> vortices() const { return m_vortices; } // without the images
    const ImageGroup& images() const { return m_images; }

private:
    static constexpr int k_order = 20;
    struct Node {
        std::size_t begin = 0; // its vortices, in tree order
        std::size_t end = 0;
        std::size_t right = 0; // the second child; the first is the next node. 0: a leaf
        Complex centre;        // in the plane of the poles, like the radius
        double radius = 0.0;
        double core = 0.0;     // the widest
        double circulation = 0.0;
        std::array<Complex, k_order> moments; // of the pole strengths, in units of radius^k
    };

    void build(std::size_t begin, std::size_t end, std::vector<std::size_t>& order);
    Complex plane(Vec2 p) const; // z, or E in a channel
    Vec2 nearest(Vec2 d) const;  // the shortest of d + n T
    double reach(const Node& node, double core) const; // no core of the node is felt beyond this from its centre
    Complex ownVelocity(Vec2 p, double core) const; // without the images
    bool ownRotational(Vec2 p) const;

    std::vector<CloudVortex> m_vortices;
    ImageGroup m_images;
    std::vector<CloudVortex> m_sorted; // in tree order
    std::vector<Complex> m_poles;      // in tree order
    std::vector<Node> m_nodes;
    Complex m_k;     // i pi / T, in a channel
    Vec2 m_origin;   // of the E plane
};

// The velocity of a cloud sampled on a grid over a view and interpolated with bicubic (Catmull-Rom)
// splines, for drawing: streamlines and particles ask for it hundreds of thousands of times a frame.
class CloudGrid {
public:
    CloudGrid(const VortexCloud& cloud, const Rect& bounds);

    bool contains(Vec2 p) const { return m_bounds.contains(p); }
    Vec2 velocity(Vec2 p) const; // p inside the bounds

private:
    Rect m_bounds;
    Vec2 m_cell;
    int m_columns = 0; // nodes, with one more ring outside the bounds
    int m_rows = 0;
    std::vector<Vec2> m_values;
};

} // namespace pfl
