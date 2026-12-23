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

constexpr double k_maxWingAngle = 75.001 / k_degrees; // of sweep and dihedral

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
            [](const Wing& e) {
                const std::string section = e.nacaCamber != 0 ? std::format("NACA {}{}xx mean line", std::abs(e.nacaCamber), e.nacaPosition)
                                                              : std::string("flat section");
                return std::format("{}span {:.4g}, area {:.4g}, aspect ratio {:.4g}, {}{}, incidence {:.4g}° at {}",
                                   e.planform == Planform::Elliptical ? "elliptical, " : "", e.span, e.area(), e.aspectRatio(), section,
                                   e.nacaCamber < 0 ? " upside down" : "", e.incidence * k_degrees + 0.0, pointText(e.position));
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
        },
        element);
}

std::optional<Vec3> anchorPoint(const SceneElement& element) {
    if (const auto* source = std::get_if<PointSource>(&element)) return source->position;
    if (const auto* doublet = std::get_if<PointDoublet>(&element)) return doublet->position;
    if (const auto* wall = std::get_if<SymmetryPlane>(&element)) return wall->point;
    if (const auto* wing = std::get_if<Wing>(&element)) return wing->position;
    return std::nullopt;
}

void moveTo(SceneElement& element, Vec3 p) {
    if (auto* source = std::get_if<PointSource>(&element)) source->position = p;
    if (auto* doublet = std::get_if<PointDoublet>(&element)) doublet->position = p;
    if (auto* wall = std::get_if<SymmetryPlane>(&element)) wall->point = p;
    if (auto* wing = std::get_if<Wing>(&element)) wing->position = p;
}

Direction* elementDirection(SceneElement& element) {
    if (auto* doublet = std::get_if<PointDoublet>(&element)) return &doublet->axis;
    if (auto* wall = std::get_if<SymmetryPlane>(&element)) return &wall->normal;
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

Vec3 Wing::turned(Vec3 v) const {
    const double cb = std::cos(bank);
    const double sb = std::sin(bank);
    v = {v.x, cb * v.y + sb * v.z, cb * v.z - sb * v.y};
    const double ch = std::cos(heading);
    const double sh = std::sin(heading);
    return {ch * v.x - sh * v.y, sh * v.x + ch * v.y, v.z};
}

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

double sphereDoubletStrength(double radius, double streamSpeed) {
    return 2.0 * std::numbers::pi * streamSpeed * radius * radius * radius;
}

double sphereRadius(double doubletStrength, double streamSpeed) {
    return std::cbrt(doubletStrength / (2.0 * std::numbers::pi * streamSpeed));
}

} // namespace pfl::flow3d
