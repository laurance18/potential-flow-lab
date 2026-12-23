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
// Vortices come as an endless straight line and as a ring, of circulation Gamma. The right hand gives the
// sense: with the thumb along the axis, a positive Gamma turns the flow the way the fingers curl. So the flow
// through the hole of a ring runs along its axis.
//     vortex line    phi = Gamma theta / (2 pi)          V = Gamma / (2 pi) (a x r) / |a x r|^2
//     vortex ring    phi = -Gamma Omega / (4 pi), Omega being the solid angle the ring is seen under
// theta and Omega are not single-valued, so phi jumps: across a half-plane from the line, and across the disc
// inside the ring. The ring's velocity takes the complete elliptic integrals K and E (Lamb, Art. 161).
//
// A wing has no formula of its own: it is a lifting surface whose vortices are solved for together with
// the rest of the flow (vortex_lattice.hpp). Here is only its shape. So is that of a solid body, whose surface
// carries sources (panel_method.hpp).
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

enum class Planform { Tapered, Elliptical };

inline constexpr int k_maxChordPanels = 16;
inline constexpr int k_maxSpanPanels = 60;

// A thin wing: its camber surface, without thickness. In its own axes x runs back along the chord, y to
// the right wing tip and z up, so an unturned wing meets a stream along +x. The quarter-chord points of
// its sections lie on a straight line from the root to each tip.
struct Wing {
    Vec3 position; // the quarter-chord point of the root (the middle of the wing)
    Planform planform = Planform::Tapered;
    double span = 4.0;      // b, from tip to tip across the stream
    double rootChord = 1.0;
    double tipChord = 1.0;  // tapered wings only; an elliptical one ends in points
    double sweep = 0.0;     // of the quarter-chord line, > 0 back towards the tips (radians, like all angles)
    double dihedral = 0.0;  // > 0: tips up
    double incidence = std::numbers::pi / 36.0; // nose up, about the y axis
    double twist = 0.0;     // of the tips against the root, growing evenly along the span; > 0 nose up
    double bank = 0.0;      // > 0: right tip down; 90 degrees makes a fin
    double heading = 0.0;   // turns the wing about z, counter-clockwise from above, as a stream's azimuth
    int nacaCamber = 0;     // mean line NACA m p, as ThinAirfoil: camber m in % of the chord (0: flat) ...
    int nacaPosition = 4;   // ... at p tenths of the chord
    int chordPanels = 6;    // the lattice: panels along the chord
    int spanPanels = 24;    // ... and from tip to tip (even)

    double area() const;         // S, of the flat planform
    double aspectRatio() const { return span * span / area(); }
    double meanChord() const;    // the mean aerodynamic chord, int c^2 dy / S
    double chordAt(double eta) const; // eta = y / (b / 2), from -1 at the left tip to 1 at the right one
    // A point of the camber surface: x from 0 at the leading edge to 1 at the trailing edge.
    Vec3 surfacePoint(double eta, double x) const;
    Vec3 meanQuarterChord() const; // the quarter-chord point of the mean aerodynamic chord, in the plane of symmetry
    // The wing's own axes in space, before incidence.
    Vec3 turned(Vec3 v) const;
    Vec3 spanAxis() const { return turned({0.0, 1.0, 0.0}); }  // to the right
    Vec3 chordAxis() const { return turned({std::cos(incidence), 0.0, -std::sin(incidence)}); } // back along the root chord
    Vec3 normalAxis() const { return cross(chordAxis(), spanAxis()); }                          // up from the root chord

    friend bool operator==(const Wing&, const Wing&) = default;
};

// The angle of attack of the root chord in `stream`, seen along the span: in (-pi, pi].
double angleOfAttack(const Wing& wing, Vec3 stream);

inline constexpr int k_minBodyPanels = 8;
inline constexpr int k_maxLengthPanels = 40;
inline constexpr int k_maxRoundPanels = 48;
inline constexpr double k_minBodyShare = 0.02;

// Ellipsoid, or fuselage: half an ellipsoid for the nose, a straight middle and a tail that narrows to a point, in a
// curve that leaves the middle smoothly. Its cross-sections are ellipses, all alike.
enum class BodyShape { Ellipsoid, Fuselage };

// A solid body. In its own axes x runs back along its length, y to the right and z up, as a wing's. Every shape is
// convex, which the panel method relies on (panel_method.hpp).
struct Body {
    Vec3 position; // its centre
    double length = 2.4;
    double width = 0.8;
    double height = 0.8;
    double incidence = 0.0; // the attitude, as a wing's
    double bank = 0.0;
    double heading = 0.0;
    int lengthPanels = 16; // from the nose to the tail
    int roundPanels = 24;  // round it (a multiple of 4, so that they are the same on its left and right, above and below)
    BodyShape shape = BodyShape::Ellipsoid;
    double noseShare = 0.2; // of a fuselage's length; both > 0, and together at most 1
    double tailShare = 0.35;

    double volume() const;
    // The width and height at x = share * length behind the nose, relative to the largest ones: 0 to 1.
    double widthAt(double share) const;
    double frontalArea() const { return std::numbers::pi / 4.0 * width * height; } // seen along its length
    Vec3 turned(Vec3 v) const; // a vector in its own axes, in space
    Vec3 lengthAxis() const { return turned({1.0, 0.0, 0.0}); }
    Vec3 widthAxis() const { return turned({0.0, 1.0, 0.0}); }
    Vec3 heightAxis() const { return turned({0.0, 0.0, 1.0}); }

    friend bool operator==(const Body&, const Body&) = default;
};

// The angle between its length and `stream`, seen along its width: > 0 nose up.
double angleOfAttack(const Body& body, Vec3 stream);

struct VortexLine {
    double circulation = 1.0; // Gamma, right-handed about the axis
    Vec3 position;            // any point of the line
    Direction axis;

    friend bool operator==(const VortexLine&, const VortexLine&) = default;
};

struct VortexRing {
    double circulation = 1.0;
    Vec3 position; // the centre
    Direction axis;
    double radius = 1.0; // > 0

    friend bool operator==(const VortexRing&, const VortexRing&) = default;
};

using SceneElement = std::variant<UniformFlow, PointSource, PointDoublet, SymmetryPlane, Wing, Body, VortexLine, VortexRing>;

// One per SceneElement alternative, in the same order.
enum class ElementKind { Uniform, Source, Doublet, Wall, Wing, Body, VortexLine, VortexRing };
inline constexpr std::array<ElementKind, 8> k_elementKinds = {
    ElementKind::Uniform, ElementKind::Source, ElementKind::Doublet, ElementKind::Wall,
    ElementKind::Wing, ElementKind::Body, ElementKind::VortexLine, ElementKind::VortexRing};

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
// Moves the element so that it is drawn at p. Nothing happens to a uniform flow.
void moveTo(SceneElement& element, Vec3 p);

// The direction an element is drawn with, for the user to turn; nullptr if it has none.
Direction* elementDirection(SceneElement& element);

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

// Infinite or NaN on the vortex.
Vec3 velocity(const VortexLine& line, Vec3 p);
Vec3 velocity(const VortexRing& ring, Vec3 p);
double potential(const VortexLine& line, Vec3 p);
double potential(const VortexRing& ring, Vec3 p);
Gradient velocityGradient(const VortexLine& line, Vec3 p);
Gradient velocityGradient(const VortexRing& ring, Vec3 p);

// How far p is from where the element is singular: its centre, or the nearest point of the vortex.
double singularDistance(const PointSource& source, Vec3 p);
double singularDistance(const PointDoublet& doublet, Vec3 p);
double singularDistance(const VortexLine& line, Vec3 p);
double singularDistance(const VortexRing& ring, Vec3 p);

// The strength of the doublet that makes a sphere of radius R in a stream of speed V_inf, and back.
double sphereDoubletStrength(double radius, double streamSpeed);
double sphereRadius(double doubletStrength, double streamSpeed);

} // namespace pfl::flow3d
