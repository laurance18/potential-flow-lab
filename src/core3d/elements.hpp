// elements.hpp: elementary potential flows in three dimensions (Anderson, Ch. 6).
//
// There is no complex potential in 3D, so an element gives its velocity V = grad phi, its potential
// phi and its velocity gradient as real vectors. With r = p - p0:
//     uniform flow   phi = V_inf d . r
//     point source   phi = -Lambda / (4 pi r)            V = Lambda r / (4 pi r^3)
//     point doublet  phi = mu (a . r) / (4 pi r^3)       V = mu / (4 pi) (a / r^3 - 3 (a . r) r / r^5)
// Lambda is a volume flow rate (length^3 / time), not a rate per unit depth as in 2D.
//
// The doublet's axis `a` follows the 2D convention: the flow leaves the centre towards -a and
// returns from +a, so an axis along the free stream makes a body, here a sphere of radius
// R = (mu / (2 pi V_inf))^(1/3). mu is Anderson's strength, without the 1/(2 pi) of the 2D app.
//
// The axes are right-handed with z up. Pure math, no graphics.
#pragma once

#include "core3d/vec3.hpp"

#include <array>
#include <numbers>
#include <optional>
#include <string>
#include <variant>

namespace pfl::flow3d {

// A direction in space, in radians: `azimuth` in the horizontal plane, counter-clockwise from +x seen
// from above, and `elevation` above that plane (pi/2 is straight up).
struct Direction {
    double azimuth = 0.0;
    double elevation = 0.0;

    Vec3 unit() const {
        return {std::cos(elevation) * std::cos(azimuth), std::cos(elevation) * std::sin(azimuth), std::sin(elevation)};
    }
    static Direction of(Vec3 v);

    friend bool operator==(const Direction&, const Direction&) = default;
};

struct UniformFlow {
    double speed = 1.0; // V_inf, >= 0
    Direction direction;

    Vec3 velocity() const { return direction.unit() * speed; }
    friend bool operator==(const UniformFlow&, const UniformFlow&) = default;
};

struct PointSource {
    double strength = 1.0; // Lambda: volume flow rate; > 0 source, < 0 sink
    Vec3 position;

    friend bool operator==(const PointSource&, const PointSource&) = default;
};

struct PointDoublet {
    double strength = 1.0; // mu
    Vec3 position;
    Direction axis;

    friend bool operator==(const PointDoublet&, const PointDoublet&) = default;
};

// An infinite flat wall. The fluid is on the side the normal points to; the other side is outside
// the flow (it only holds the images).
struct SymmetryPlane {
    Vec3 point; // any point on the wall
    Direction normal{0.0, std::numbers::pi / 2.0};

    double distance(Vec3 p) const { return dot(p - point, normal.unit()); } // > 0 on the fluid's side
    friend bool operator==(const SymmetryPlane&, const SymmetryPlane&) = default;
};

using SceneElement = std::variant<UniformFlow, PointSource, PointDoublet, SymmetryPlane>;

// One per SceneElement alternative, in the same order.
enum class ElementKind { Uniform, Source, Doublet, Wall };
inline constexpr std::array<ElementKind, 4> k_elementKinds = {ElementKind::Uniform, ElementKind::Source,
                                                               ElementKind::Doublet, ElementKind::Wall};

inline ElementKind kindOf(const SceneElement& element) { return static_cast<ElementKind>(element.index()); }
const char* kindName(ElementKind kind);

// A new element with sensible default parameters, placed at `position` where that applies.
SceneElement defaultElement(ElementKind kind, Vec3 position);

// One-line parameter summary in UTF-8. Angles in degrees.
std::string describe(const SceneElement& element);

// Why the parameters are invalid, or nullopt if they are fine.
std::optional<std::string> elementError(const SceneElement& element);

// The point an element is drawn at; nullopt for a uniform flow, which has none.
std::optional<Vec3> anchorPoint(const SceneElement& element);

// The gradient of the velocity, dV_i / dx_j. Symmetric (the flow is irrotational) and traceless (it
// is incompressible), so six numbers hold it.
struct Gradient {
    double xx = 0.0, yy = 0.0, zz = 0.0, xy = 0.0, xz = 0.0, yz = 0.0;

    Gradient& operator+=(const Gradient& o);
    double trace() const { return xx + yy + zz; }
    double determinant() const;
};
Vec3 operator*(const Gradient& g, Vec3 v);

// The solution x of g x = b, or nullopt if g is singular (to rounding).
std::optional<Vec3> solve(const Gradient& g, Vec3 b);

// Eigenvalues in ascending order with their unit eigenvectors.
struct Eigen {
    std::array<double, 3> values{};
    std::array<Vec3, 3> vectors{};
};
Eigen eigen(const Gradient& g);

// Infinite or NaN at the centre of a source or doublet.
Vec3 velocity(const PointSource& source, Vec3 p);
Vec3 velocity(const PointDoublet& doublet, Vec3 p);
double potential(const PointSource& source, Vec3 p);
double potential(const PointDoublet& doublet, Vec3 p);
Gradient velocityGradient(const PointSource& source, Vec3 p);
Gradient velocityGradient(const PointDoublet& doublet, Vec3 p);

// The strength of the doublet that makes a sphere of radius R in a stream of speed V_inf, and back.
double sphereDoubletStrength(double radius, double streamSpeed);
double sphereRadius(double doubletStrength, double streamSpeed);

} // namespace pfl::flow3d
