#include "core3d/elements.hpp"

#include "core/panel_geometry.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>

namespace pfl::flow3d {
namespace {

constexpr double k_fourPi = 4.0 * std::numbers::pi;
constexpr double k_degrees = 180.0 / std::numbers::pi;

template <typename... Ts>
struct Overloaded : Ts... {
    using Ts::operator()...;
};

std::string pointText(Vec3 p) { return std::format("({:.4g}, {:.4g}, {:.4g})", p.x + 0.0, p.y + 0.0, p.z + 0.0); }

std::string directionText(Direction d) {
    return std::format("azimuth {:.4g}°, elevation {:.4g}°", d.azimuth * k_degrees + 0.0, d.elevation * k_degrees + 0.0);
}

constexpr double k_nearAxis = 1e-3; // of a ring: closer to it, relative to the distance from the ring, a series is used
constexpr double k_maxWingAngle = 75.001 / k_degrees; // of sweep and dihedral

// Turns v by a bank (right side down) and then a heading (counter-clockwise from above).
Vec3 bankedAndHeaded(Vec3 v, double bank, double heading) {
    const double cb = std::cos(bank);
    const double sb = std::sin(bank);
    v = {v.x, cb * v.y + sb * v.z, cb * v.z - sb * v.y};
    const double ch = std::cos(heading);
    const double sh = std::sin(heading);
    return {ch * v.x - sh * v.y, sh * v.x + ch * v.y, v.z};
}

bool finite(Direction d) { return std::isfinite(d.azimuth) && std::isfinite(d.elevation); }

} // namespace

Direction Direction::of(Vec3 v) {
    const double horizontal = std::hypot(v.x, v.y);
    // A vertical direction has no azimuth; 0 keeps the numbers tidy.
    const bool vertical = horizontal <= 1e-12 * std::abs(v.z);
    return {vertical ? 0.0 : std::atan2(v.y, v.x), std::atan2(v.z, horizontal)};
}

const char* kindName(ElementKind kind) {
    switch (kind) {
    case ElementKind::Uniform: return "Uniform flow";
    case ElementKind::Source: return "Source / sink";
    case ElementKind::Doublet: return "Doublet";
    case ElementKind::Wall: return "Symmetry wall";
    case ElementKind::Wing: return "Wing";
    case ElementKind::Body: return "Body";
    case ElementKind::VortexLine: return "Vortex line";
    case ElementKind::VortexRing: return "Vortex ring";
    }
    return "";
}

SceneElement defaultElement(ElementKind kind, Vec3 position) {
    switch (kind) {
    case ElementKind::Uniform: return UniformFlow{};
    case ElementKind::Source: return PointSource{.strength = k_fourPi, .position = position};
    case ElementKind::Doublet:
        return PointDoublet{.strength = sphereDoubletStrength(1.0, 1.0), .position = position, .axis = {}};
    case ElementKind::Wall: return SymmetryPlane{.point = position - Vec3{0.0, 0.0, 1.5}};
    case ElementKind::Wing: return Wing{.position = position};
    case ElementKind::Body: return Body{.position = position};
    case ElementKind::VortexLine: return VortexLine{.circulation = 2.0, .position = position, .axis = {}};
    case ElementKind::VortexRing: return VortexRing{.circulation = 4.0, .position = position, .axis = {}, .radius = 1.0};
    }
    return UniformFlow{};
}

std::string describe(const SceneElement& element) {
    return std::visit(
        Overloaded{
            [](const UniformFlow& e) { return std::format("V∞ = {:.4g}, {}", e.speed, directionText(e.direction)); },
            [](const PointSource& e) { return std::format("Λ = {:.4g} at {}", e.strength, pointText(e.position)); },
            [](const PointDoublet& e) {
                return std::format("μ = {:.4g} at {}, {}", e.strength, pointText(e.position), directionText(e.axis));
            },
            [](const SymmetryPlane& e) {
                return std::format("through {}, normal {}", pointText(e.point), directionText(e.normal));
            },
            [](const VortexLine& e) {
                return std::format("Γ = {:.4g} through {}, {}", e.circulation, pointText(e.position), directionText(e.axis));
            },
            [](const VortexRing& e) {
                return std::format("Γ = {:.4g}, radius {:.4g} at {}, {}", e.circulation, e.radius, pointText(e.position), directionText(e.axis));
            },
            [](const Wing& e) {
                const std::string section = e.nacaCamber != 0 ? std::format("NACA {}{}xx mean line", std::abs(e.nacaCamber), e.nacaPosition)
                                                              : std::string("flat section");
                return std::format("{}span {:.4g}, area {:.4g}, aspect ratio {:.4g}, {}{}, incidence {:.4g}° at {}",
                                   e.planform == Planform::Elliptical ? "elliptical, " : "", e.span, e.area(), e.aspectRatio(), section,
                                   e.nacaCamber < 0 ? " upside down" : "", e.incidence * k_degrees + 0.0, pointText(e.position));
            },
            [](const Body& e) {
                return std::format("{} {:.4g} long, {:.4g} wide and {:.4g} high, incidence {:.4g}° at {}", e.shape == BodyShape::Fuselage ? "fuselage" : "ellipsoid", e.length, e.width, e.height,
                                   e.incidence * k_degrees + 0.0, pointText(e.position));
            },
        },
        element);
}

std::optional<std::string> elementError(const SceneElement& element) {
    return std::visit(
        Overloaded{
            [](const UniformFlow& e) -> std::optional<std::string> {
                if (!std::isfinite(e.speed) || !finite(e.direction)) return "Every parameter must be a finite number.";
                if (e.speed < 0.0) return "The speed must not be negative; turn the direction instead.";
                return std::nullopt;
            },
            [](const PointSource& e) -> std::optional<std::string> {
                if (!std::isfinite(e.strength) || !isFinite(e.position)) return "Every parameter must be a finite number.";
                return std::nullopt;
            },
            [](const PointDoublet& e) -> std::optional<std::string> {
                if (!std::isfinite(e.strength) || !isFinite(e.position) || !finite(e.axis)) {
                    return "Every parameter must be a finite number.";
                }
                return std::nullopt;
            },
            [](const SymmetryPlane& e) -> std::optional<std::string> {
                if (!isFinite(e.point) || !finite(e.normal)) return "Every parameter must be a finite number.";
                return std::nullopt;
            },
            [](const VortexLine& e) -> std::optional<std::string> {
                if (!std::isfinite(e.circulation) || !isFinite(e.position) || !finite(e.axis)) return "Every parameter must be a finite number.";
                return std::nullopt;
            },
            [](const VortexRing& e) -> std::optional<std::string> {
                if (!std::isfinite(e.circulation) || !isFinite(e.position) || !finite(e.axis) || !std::isfinite(e.radius)) {
                    return "Every parameter must be a finite number.";
                }
                if (!(e.radius > 0.0)) return "The radius of the ring must be positive.";
                return std::nullopt;
            },
            [](const Wing& e) -> std::optional<std::string> {
                for (const double v : {e.span, e.rootChord, e.tipChord, e.sweep, e.dihedral, e.incidence, e.twist, e.bank, e.heading}) {
                    if (!std::isfinite(v)) return "Every parameter must be a finite number.";
                }
                if (!isFinite(e.position)) return "Every parameter must be a finite number.";
                if (!(e.span > 0.0) || !(e.rootChord > 0.0)) return "The span and the root chord must be positive.";
                if (!(e.tipChord >= 0.0)) return "The tip chord must not be negative.";
                if (std::abs(e.sweep) > k_maxWingAngle || std::abs(e.dihedral) > k_maxWingAngle) {
                    return "The sweep and the dihedral must be between -75° and 75°.";
                }
                if (std::abs(e.nacaCamber) > 9 || e.nacaPosition < 1 || e.nacaPosition > 9) {
                    return "The camber must be 0 to 9 % of the chord, at 1 to 9 tenths of it.";
                }
                if (e.chordPanels < 1 || e.chordPanels > k_maxChordPanels || e.spanPanels < 2 || e.spanPanels > k_maxSpanPanels ||
                    e.spanPanels % 2 != 0) {
                    return std::format("The lattice needs 1 to {} panels along the chord and an even number up to {} along the span.",
                                       k_maxChordPanels, k_maxSpanPanels);
                }
                return std::nullopt;
            },
            [](const Body& e) -> std::optional<std::string> {
                for (const double v : {e.length, e.width, e.height, e.incidence, e.bank, e.heading, e.noseShare, e.tailShare}) {
                    if (!std::isfinite(v)) return "Every parameter must be a finite number.";
                }
                if (!isFinite(e.position)) return "Every parameter must be a finite number.";
                if (!(e.length > 0.0) || !(e.width > 0.0) || !(e.height > 0.0)) return "The length, width and height must be positive.";
                // A little room for the rounding of percentages.
                if (e.noseShare < k_minBodyShare || e.tailShare < k_minBodyShare || e.noseShare + e.tailShare > 1.0 + 1e-9) {
                    return std::format("The nose and the tail must each be at least {:.0f}% of the length, and at most all of it together.", 100.0 * k_minBodyShare);
                }
                if (e.lengthPanels < k_minBodyPanels || e.lengthPanels > k_maxLengthPanels || e.roundPanels < k_minBodyPanels ||
                    e.roundPanels > k_maxRoundPanels || e.roundPanels % 4 != 0) {
                    return std::format("A body needs {} to {} panels along its length and a multiple of 4 from {} to {} round it.",
                                       k_minBodyPanels, k_maxLengthPanels, k_minBodyPanels, k_maxRoundPanels);
                }
                return std::nullopt;
            },
        },
        element);
}

std::optional<Vec3> anchorPoint(const SceneElement& element) {
    if (const auto* source = std::get_if<PointSource>(&element)) return source->position;
    if (const auto* doublet = std::get_if<PointDoublet>(&element)) return doublet->position;
    if (const auto* wall = std::get_if<SymmetryPlane>(&element)) return wall->point;
    if (const auto* wing = std::get_if<Wing>(&element)) return wing->position;
    if (const auto* body = std::get_if<Body>(&element)) return body->position;
    if (const auto* line = std::get_if<VortexLine>(&element)) return line->position;
    if (const auto* ring = std::get_if<VortexRing>(&element)) return ring->position;
    return std::nullopt;
}

void moveTo(SceneElement& element, Vec3 p) {
    if (auto* source = std::get_if<PointSource>(&element)) source->position = p;
    if (auto* doublet = std::get_if<PointDoublet>(&element)) doublet->position = p;
    if (auto* wall = std::get_if<SymmetryPlane>(&element)) wall->point = p;
    if (auto* wing = std::get_if<Wing>(&element)) wing->position = p;
    if (auto* body = std::get_if<Body>(&element)) body->position = p;
    if (auto* line = std::get_if<VortexLine>(&element)) line->position = p;
    if (auto* ring = std::get_if<VortexRing>(&element)) ring->position = p;
}

Direction* elementDirection(SceneElement& element) {
    if (auto* doublet = std::get_if<PointDoublet>(&element)) return &doublet->axis;
    if (auto* wall = std::get_if<SymmetryPlane>(&element)) return &wall->normal;
    if (auto* line = std::get_if<VortexLine>(&element)) return &line->axis;
    if (auto* ring = std::get_if<VortexRing>(&element)) return &ring->axis;
    return nullptr;
}

double Wing::area() const {
    return planform == Planform::Elliptical ? 0.25 * std::numbers::pi * span * rootChord : 0.5 * span * (rootChord + tipChord);
}

double Wing::meanChord() const {
    if (planform == Planform::Elliptical) return 8.0 * rootChord / (3.0 * std::numbers::pi);
    return 2.0 / 3.0 * (rootChord + tipChord - rootChord * tipChord / (rootChord + tipChord));
}

double Wing::chordAt(double eta) const {
    if (planform == Planform::Elliptical) return rootChord * std::sqrt(std::max(1.0 - eta * eta, 0.0));
    return rootChord + (tipChord - rootChord) * std::abs(eta);
}

Vec3 Wing::turned(Vec3 v) const { return bankedAndHeaded(v, bank, heading); }

Vec3 Wing::surfacePoint(double eta, double x) const {
    const double chord = chordAt(eta);
    const double y = 0.5 * span * eta;
    // The section about its quarter-chord point, turned by its twist; then the whole wing by its incidence.
    const double back = (x - 0.25) * chord;
    const double up = pfl::nacaCamber(0.01 * nacaCamber, 0.1 * nacaPosition, x) * chord;
    const double ct = std::cos(twist * std::abs(eta));
    const double st = std::sin(twist * std::abs(eta));
    const double px = std::abs(y) * std::tan(sweep) + ct * back + st * up;
    const double pz = std::abs(y) * std::tan(dihedral) + ct * up - st * back;
    const double ci = std::cos(incidence);
    const double si = std::sin(incidence);
    return position + turned({ci * px + si * pz, y, ci * pz - si * px});
}

Vec3 Wing::meanQuarterChord() const {
    const double y = planform == Planform::Elliptical ? 2.0 * span / (3.0 * std::numbers::pi)
                                                      : span / 6.0 * (rootChord + 2.0 * tipChord) / (rootChord + tipChord);
    const double px = y * std::tan(sweep);
    const double pz = y * std::tan(dihedral);
    return position + turned({std::cos(incidence) * px + std::sin(incidence) * pz, 0.0, std::cos(incidence) * pz - std::sin(incidence) * px});
}

Vec3 Body::turned(Vec3 v) const {
    const double ci = std::cos(incidence);
    const double si = std::sin(incidence);
    return bankedAndHeaded({ci * v.x + si * v.z, v.y, ci * v.z - si * v.x}, bank, heading);
}

double Body::widthAt(double share) const {
    if (!(share > 0.0) || !(share < 1.0)) return 0.0;
    if (shape == BodyShape::Ellipsoid) return 2.0 * std::sqrt(share * (1.0 - share));
    if (share < noseShare) {
        const double t = 1.0 - share / noseShare;
        return std::sqrt(1.0 - t * t);
    }
    const double t = std::max(1.0 - (1.0 - share) / tailShare, 0.0);
    return 1.0 - t * t;
}

double Body::volume() const {
    // The integral of widthAt()^2: 2/3 of the nose, all of the middle and 8/15 of the tail.
    const double filled = shape == BodyShape::Ellipsoid ? 2.0 / 3.0 : 1.0 - noseShare / 3.0 - 7.0 / 15.0 * tailShare;
    return filled * frontalArea() * length;
}

double angleOfAttack(const Body& body, Vec3 stream) { return std::atan2(dot(stream, body.heightAxis()), dot(stream, body.lengthAxis())); }

double angleOfAttack(const Wing& wing, Vec3 stream) { return std::atan2(dot(stream, wing.normalAxis()), dot(stream, wing.chordAxis())); }

Gradient& Gradient::operator+=(const Gradient& o) {
    xx += o.xx;
    yy += o.yy;
    zz += o.zz;
    xy += o.xy;
    xz += o.xz;
    yz += o.yz;
    return *this;
}

double Gradient::determinant() const {
    return xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
}

Vec3 operator*(const Gradient& g, Vec3 v) {
    return {g.xx * v.x + g.xy * v.y + g.xz * v.z, g.xy * v.x + g.yy * v.y + g.yz * v.z,
            g.xz * v.x + g.yz * v.y + g.zz * v.z};
}

std::optional<Vec3> solve(const Gradient& g, Vec3 b) {
    const double det = g.determinant();
    const double norm = std::sqrt(g.xx * g.xx + g.yy * g.yy + g.zz * g.zz + 2.0 * (g.xy * g.xy + g.xz * g.xz + g.yz * g.yz));
    if (!(std::abs(det) > 1e-12 * norm * norm * norm)) return std::nullopt; // also catches NaN
    // The inverse of a symmetric matrix is its (symmetric) matrix of cofactors over the determinant.
    const Gradient cofactors{g.yy * g.zz - g.yz * g.yz, g.xx * g.zz - g.xz * g.xz, g.xx * g.yy - g.xy * g.xy,
                             g.xz * g.yz - g.xy * g.zz, g.xy * g.yz - g.xz * g.yy, g.xy * g.xz - g.xx * g.yz};
    return cofactors * b / det;
}

Eigen eigen(const Gradient& g) {
    // Jacobi's method: rotate away the largest off-diagonal entry until none is left.
    double a[3][3] = {{g.xx, g.xy, g.xz}, {g.xy, g.yy, g.yz}, {g.xz, g.yz, g.zz}};
    double v[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    for (int sweep = 0; sweep < 60; ++sweep) {
        int p = 0;
        int q = 1;
        if (std::abs(a[0][2]) > std::abs(a[p][q])) q = 2;
        if (std::abs(a[1][2]) > std::abs(a[p][q])) {
            p = 1;
            q = 2;
        }
        const double scale = std::abs(a[0][0]) + std::abs(a[1][1]) + std::abs(a[2][2]);
        if (!(std::abs(a[p][q]) > 1e-15 * scale)) break;
        const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
        const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
        const double c = 1.0 / std::sqrt(t * t + 1.0);
        const double s = t * c;
        for (int k = 0; k < 3; ++k) {
            const double kp = a[k][p];
            const double kq = a[k][q];
            a[k][p] = c * kp - s * kq;
            a[k][q] = s * kp + c * kq;
        }
        for (int k = 0; k < 3; ++k) {
            const double pk = a[p][k];
            const double qk = a[q][k];
            a[p][k] = c * pk - s * qk;
            a[q][k] = s * pk + c * qk;
            const double vp = v[k][p];
            const double vq = v[k][q];
            v[k][p] = c * vp - s * vq;
            v[k][q] = s * vp + c * vq;
        }
    }
    std::array<int, 3> order = {0, 1, 2};
    std::ranges::sort(order, {}, [&a](int i) { return a[i][i]; });
    Eigen result;
    for (std::size_t i = 0; i < 3; ++i) {
        const int k = order[i];
        result.values[i] = a[k][k];
        result.vectors[i] = {v[0][k], v[1][k], v[2][k]};
    }
    return result;
}

Vec3 velocity(const PointSource& source, Vec3 p) {
    const Vec3 r = p - source.position;
    const double r2 = lengthSquared(r);
    return r * (source.strength / (k_fourPi * r2 * std::sqrt(r2)));
}

Vec3 velocity(const PointDoublet& doublet, Vec3 p) {
    const Vec3 r = p - doublet.position;
    const Vec3 a = doublet.axis.unit();
    const double r2 = lengthSquared(r);
    return (a - r * (3.0 * dot(a, r) / r2)) * (doublet.strength / (k_fourPi * r2 * std::sqrt(r2)));
}

double potential(const PointSource& source, Vec3 p) {
    return -source.strength / (k_fourPi * length(p - source.position));
}

double potential(const PointDoublet& doublet, Vec3 p) {
    const Vec3 r = p - doublet.position;
    const double r2 = lengthSquared(r);
    return doublet.strength * dot(doublet.axis.unit(), r) / (k_fourPi * r2 * std::sqrt(r2));
}

Gradient velocityGradient(const PointSource& source, Vec3 p) {
    const Vec3 r = p - source.position;
    const double r2 = lengthSquared(r);
    const double k = source.strength / (k_fourPi * r2 * std::sqrt(r2));
    const double q = -3.0 * k / r2;
    return {k + q * r.x * r.x, k + q * r.y * r.y, k + q * r.z * r.z, q * r.x * r.y, q * r.x * r.z, q * r.y * r.z};
}

Gradient velocityGradient(const PointDoublet& doublet, Vec3 p) {
    const Vec3 r = p - doublet.position;
    const Vec3 a = doublet.axis.unit();
    const double r2 = lengthSquared(r);
    const double k = -3.0 * doublet.strength / (k_fourPi * r2 * r2 * std::sqrt(r2));
    const double ar = dot(a, r);
    const double q = -5.0 * ar / r2;
    return {k * (2.0 * a.x * r.x + ar + q * r.x * r.x),       k * (2.0 * a.y * r.y + ar + q * r.y * r.y),
            k * (2.0 * a.z * r.z + ar + q * r.z * r.z),       k * (a.x * r.y + a.y * r.x + q * r.x * r.y),
            k * (a.x * r.z + a.z * r.x + q * r.x * r.z),      k * (a.y * r.z + a.z * r.y + q * r.y * r.z)};
}

Vec3 velocity(const VortexLine& line, Vec3 p) {
    const Vec3 a = line.axis.unit();
    const Vec3 round = cross(a, p - line.position);
    return round * (line.circulation / (2.0 * std::numbers::pi * lengthSquared(round)));
}

double potential(const VortexLine& line, Vec3 p) {
    const auto [u, v] = frameAround(line.axis.unit());
    const Vec3 r = p - line.position;
    return line.circulation / (2.0 * std::numbers::pi) * std::atan2(dot(r, v), dot(r, u));
}

Gradient velocityGradient(const VortexLine& line, Vec3 p) {
    const Vec3 a = line.axis.unit();
    const Vec3 r = p - line.position;
    const Vec3 d = r - a * dot(a, r);
    const Vec3 c = cross(a, d);
    const double d2 = lengthSquared(d);
    const double k = -line.circulation / (2.0 * std::numbers::pi * d2 * d2);
    return {2.0 * k * c.x * d.x,           2.0 * k * c.y * d.y,           2.0 * k * c.z * d.z,
            k * (c.x * d.y + c.y * d.x), k * (c.x * d.z + c.z * d.x), k * (c.y * d.z + c.z * d.y)};
}

namespace {

// The complete elliptic integrals of parameter m = k^2, by the arithmetic-geometric mean. `d` is K - E, which
// would lose its digits for small m if it were subtracted.
struct Elliptic {
    double k = 0.0;
    double e = 0.0;
    double d = 0.0;
};
Elliptic elliptic(double m, double complement) { // 1 - m, which the caller knows more accurately
    double a = 1.0;
    double b = std::sqrt(complement);
    double sum = 0.5 * m;
    double power = 0.5;
    for (int i = 0; i < 40; ++i) {
        const double c = 0.5 * (a - b);
        const double next = 0.5 * (a + b);
        b = std::sqrt(a * b);
        a = next;
        power *= 2.0;
        sum += power * c * c;
        if (std::abs(c) <= 1e-9 * a) break; // the next c is about c^2
    }
    Elliptic r;
    r.k = 0.5 * std::numbers::pi / a;
    r.d = r.k * sum;
    r.e = r.k - r.d;
    return r;
}

// A number with its derivatives along the radius and the axis of a ring.
struct Dual {
    double v = 0.0;
    double dr = 0.0;
    double dz = 0.0;
};
Dual operator+(Dual a, Dual b) { return {a.v + b.v, a.dr + b.dr, a.dz + b.dz}; }
Dual operator-(Dual a, Dual b) { return {a.v - b.v, a.dr - b.dr, a.dz - b.dz}; }
Dual operator*(Dual a, Dual b) { return {a.v * b.v, a.dr * b.v + a.v * b.dr, a.dz * b.v + a.v * b.dz}; }
Dual operator/(Dual a, Dual b) {
    const double q = a.v / b.v;
    return {q, (a.dr - q * b.dr) / b.v, (a.dz - q * b.dz) / b.v};
}
Dual operator*(double s, Dual a) { return {s * a.v, s * a.dr, s * a.dz}; }
Dual sqrt(Dual a) {
    const double root = std::sqrt(a.v);
    return {root, 0.5 * a.dr / root, 0.5 * a.dz / root};
}

// The flow of a ring of circulation 1 at the distance rho from its axis and z along it: the velocity away from the
// axis, divided by rho, and along it; and their derivatives.
struct RingFlow {
    double outOverRho = 0.0;
    double along = 0.0;
    double outByRho = 0.0; // d(out) / d(rho)
    double outByZ = 0.0;   // = d(along) / d(rho): there is no vorticity off the ring
    double alongByZ = 0.0;
};

RingFlow ringFlow(double radius, double rho, double z) {
    const double s2 = radius * radius + z * z;
    if (rho * rho < k_nearAxis * k_nearAxis * s2) {
        // The formulas below are 0 / 0 on the axis. A Taylor series in rho from the flow b(z) on it.
        const double s = std::sqrt(s2);
        const double c = 0.5 * radius * radius / (s2 * s);
        const double b1 = -3.0 * c * z / s2;
        const double b2 = c * (15.0 * z * z / s2 - 3.0) / s2;
        const double b3 = c * z * (45.0 - 105.0 * z * z / s2) / (s2 * s2);
        const double r2 = rho * rho;
        return {.outOverRho = -0.5 * b1 + r2 * b3 / 16.0,
                .along = c - 0.25 * r2 * b2,
                .outByRho = -0.5 * b1 + 3.0 * r2 * b3 / 16.0,
                .outByZ = -0.5 * rho * b2,
                .alongByZ = b1 - 0.25 * r2 * b3};
    }
    const Dual r{rho, 1.0, 0.0};
    const Dual h{z, 0.0, 1.0};
    const Dual a{radius, 0.0, 0.0};
    const Dual near2 = (a - r) * (a - r) + h * h; // squared distances to the nearest and farthest point of the ring
    const Dual far2 = (a + r) * (a + r) + h * h;
    const Dual m = 4.0 * (a * r) / far2;
    const double complement = near2.v / far2.v;
    const Elliptic value = elliptic(m.v, complement);
    const double byM = -0.5 * value.d / m.v;                                // dE/dm
    const double kByM = 0.5 * (value.k - value.d / m.v) / complement;       // dK/dm
    const auto chain = [&m](double v, double derivative) { return Dual{v, derivative * m.dr, derivative * m.dz}; };
    const Dual e = chain(value.e, byM);
    const Dual k = chain(value.k, kByM);
    const Dual d = chain(value.d, kByM - byM);

    const Dual scale = Dual{1.0 / (2.0 * std::numbers::pi), 0.0, 0.0} / sqrt(far2);
    const Dual along = scale * (k + (a * a - r * r - h * h) / near2 * e);
    const Dual out = scale * h / r * (2.0 * (a * r) / near2 * e - d);
    return {.outOverRho = out.v / rho, .along = along.v, .outByRho = out.dr, .outByZ = along.dr, .alongByZ = along.dz};
}

// p in the ring's own coordinates: along the axis, and away from it in the direction `out`.
struct RingPoint {
    Vec3 axis;
    double z = 0.0;
    Vec3 away;
    double rho = 0.0;
};
RingPoint ringPoint(const VortexRing& ring, Vec3 p) {
    RingPoint q;
    q.axis = ring.axis.unit();
    const Vec3 r = p - ring.position;
    q.z = dot(r, q.axis);
    q.away = r - q.axis * q.z;
    q.rho = length(q.away);
    return q;
}

// Bulirsch's general complete elliptic integral, for p > 0: the integral from 0 to infinity of
// (a + b t^2) / ((1 + p t^2) sqrt((1 + t^2) (1 + kc^2 t^2))) dt.
double cel(double kc, double p, double a, double b) {
    double e = kc;
    double m = 1.0;
    p = std::sqrt(p);
    b /= p;
    for (int i = 0; i < 40; ++i) {
        const double f = a;
        a += b / p;
        const double g = e / p;
        b = 2.0 * (b + f * g);
        p += g;
        const double last = m;
        m += kc;
        if (std::abs(last - kc) <= 1e-8 * last) break;
        kc = 2.0 * std::sqrt(e);
        e = kc * m;
    }
    return 0.5 * std::numbers::pi * (a * m + b) / (m * (m + p));
}

} // namespace

Vec3 velocity(const VortexRing& ring, Vec3 p) {
    const RingPoint q = ringPoint(ring, p);
    const RingFlow f = ringFlow(ring.radius, q.rho, q.z);
    return (q.away * f.outOverRho + q.axis * f.along) * ring.circulation;
}

Gradient velocityGradient(const VortexRing& ring, Vec3 p) {
    const RingPoint q = ringPoint(ring, p);
    const RingFlow f = ringFlow(ring.radius, q.rho, q.z);
    const Vec3 a = q.axis;
    const Vec3 e = normalized(q.away, frameAround(a).first);
    const double g = ring.circulation;
    // f.outOverRho across both, the rest along e and a.
    const double ee = g * (f.outByRho - f.outOverRho);
    const double aa = g * (f.alongByZ - f.outOverRho);
    const double ea = g * f.outByZ;
    const double all = g * f.outOverRho;
    return {all + ee * e.x * e.x + aa * a.x * a.x + 2.0 * ea * e.x * a.x,
            all + ee * e.y * e.y + aa * a.y * a.y + 2.0 * ea * e.y * a.y,
            all + ee * e.z * e.z + aa * a.z * a.z + 2.0 * ea * e.z * a.z,
            ee * e.x * e.y + aa * a.x * a.y + ea * (e.x * a.y + e.y * a.x),
            ee * e.x * e.z + aa * a.x * a.z + ea * (e.x * a.z + e.z * a.x),
            ee * e.y * e.z + aa * a.y * a.z + ea * (e.y * a.z + e.z * a.y)};
}

double potential(const VortexRing& ring, Vec3 p) {
    const RingPoint q = ringPoint(ring, p);
    const double R = ring.radius;
    const double height = std::abs(q.z);
    const double farthest = std::hypot(R + q.rho, height);
    const double complement = std::hypot(R - q.rho, height) / farthest; // sqrt(1 - m)
    const double ratio = (R - q.rho) / (R + q.rho);
    // Paxton's formula for the solid angle of a disc, K and Pi both being cel().
    const double k = cel(complement, 1.0, 1.0, 1.0);
    const double third = ratio != 0.0 ? ratio * cel(complement, ratio * ratio, 1.0, 1.0) : 0.0;
    const double base = q.rho < R ? 2.0 * std::numbers::pi : q.rho > R ? 0.0 : std::numbers::pi;
    const double solidAngle = base - 2.0 * height / farthest * (k + third);
    return -std::copysign(ring.circulation * solidAngle / k_fourPi, ring.circulation * q.z);
}

double singularDistance(const PointSource& source, Vec3 p) { return length(p - source.position); }
double singularDistance(const PointDoublet& doublet, Vec3 p) { return length(p - doublet.position); }
double singularDistance(const VortexLine& line, Vec3 p) { return length(cross(line.axis.unit(), p - line.position)); }
double singularDistance(const VortexRing& ring, Vec3 p) {
    const RingPoint q = ringPoint(ring, p);
    return std::hypot(q.rho - ring.radius, q.z);
}

double sphereDoubletStrength(double radius, double streamSpeed) {
    return 2.0 * std::numbers::pi * streamSpeed * radius * radius * radius;
}

double sphereRadius(double doubletStrength, double streamSpeed) {
    return std::cbrt(doubletStrength / (2.0 * std::numbers::pi * streamSpeed));
}

} // namespace pfl::flow3d
