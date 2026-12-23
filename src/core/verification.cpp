#include "core/verification.hpp"

#include "core/dye.hpp"
#include "core/flow_element.hpp"
#include "core/flow_field.hpp"
#include "core/image_system.hpp"
#include "core/particles.hpp"
#include "core/streamline.hpp"
#include "core/surface_pressure.hpp"
#include "core/sweep.hpp"
#include "core/vortex_motion.hpp"
#include "core/vortex_patch.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <format>
#include <functional>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <type_traits>
#include <utility>

namespace pfl {
namespace {

constexpr double pi = std::numbers::pi;
constexpr double deg = pi / 180.0;
constexpr double inf = std::numeric_limits<double>::infinity();

// Field comparisons use the default view sampled like the field CSV export (201 x 117 nodes).
const Rect k_view = PlotSettings{}.view;
constexpr int k_gridColumns = 201;
constexpr int k_gridRows = 117;

// Closed form against closed form: only rounding separates them.
constexpr double k_exactTolerance = 1e-12;

// --- Formatting ---------------------------------------------------------------------------

std::string num(double x) {
    if (x == 0.0) return "0";
    if (!std::isfinite(x)) return "—";
    if (std::abs(x) < 1e-4) return std::format("{:.1e}", x);
    return std::format("{:.6g}", x);
}

// Components below 1e-12 of `scale` are rounding and shown as 0.
std::string vec(Vec2 v, double scale = 1.0) {
    const auto snap = [scale](double x) { return std::abs(x) < 1e-12 * scale ? 0.0 : x; };
    return std::format("({}, {})", num(snap(v.x)), num(snap(v.y)));
}

std::string point(Vec2 p) { return std::format("({:.4g}, {:.4g})", p.x + 0.0, p.y + 0.0); }

// 23517 -> "23,517".
std::string count(int n) {
    std::string digits = std::to_string(n);
    for (int i = static_cast<int>(digits.size()) - 3; i > 0; i -= 3) digits.insert(static_cast<std::size_t>(i), ",");
    return digits;
}

VerificationResult finish(VerificationResult r) {
    r.passed = std::isfinite(r.error) && r.error <= r.tolerance && r.samples > 0;
    return r;
}

VerificationResult unable(std::string why) {
    VerificationResult r;
    r.error = inf;
    r.tolerance = 0.0;
    r.note = std::move(why);
    return r;
}

FlowModel modelOf(const Scene& scene) { return buildFlowModel(scene); }

// --- Exact solutions, in polar form about each element ------------------------------------

struct Polar {
    double r;
    double theta;
};

Polar polarAbout(Vec2 p, Vec2 centre) {
    const Vec2 d = p - centre;
    return {length(d), std::atan2(d.y, d.x)};
}

// Cartesian velocity from its radial and tangential components at polar angle theta.
Vec2 fromPolar(double vr, double vt, double theta) {
    const double c = std::cos(theta);
    const double s = std::sin(theta);
    return {vr * c - vt * s, vr * s + vt * c};
}

Vec2 exactUniform(double speed, double alpha) { return {speed * std::cos(alpha), speed * std::sin(alpha)}; }

// V_r = Λ / 2πr, V_θ = 0.
Vec2 exactSource(double strength, Vec2 centre, Vec2 p) {
    const auto [r, theta] = polarAbout(p, centre);
    return fromPolar(strength / (2.0 * pi * r), 0.0, theta);
}

// V_r = 0, V_θ = -Γ / 2πr: clockwise for Γ > 0.
Vec2 exactVortex(double circulation, Vec2 centre, Vec2 p) {
    const auto [r, theta] = polarAbout(p, centre);
    return fromPolar(0.0, -circulation / (2.0 * pi * r), theta);
}

// V_r = -μ cos(θ - β) / r², V_θ = -μ sin(θ - β) / r² (Anderson's doublet with μ = κ / 2π).
Vec2 exactDoublet(double strength, double beta, Vec2 centre, Vec2 p) {
    const auto [r, theta] = polarAbout(p, centre);
    return fromPolar(-strength * std::cos(theta - beta) / (r * r), -strength * std::sin(theta - beta) / (r * r), theta);
}

// Cylinder of radius a in a stream V∞ at angle α, with circulation Γ:
// V_r = V∞ (1 - a²/r²) cos(θ - α), V_θ = -V∞ (1 + a²/r²) sin(θ - α) - Γ / 2πr.
Vec2 exactCylinder(double speed, double alpha, double radius, double circulation, Vec2 centre, Vec2 p) {
    const auto [r, theta] = polarAbout(p, centre);
    const double a2 = radius * radius / (r * r);
    return fromPolar(speed * (1.0 - a2) * std::cos(theta - alpha),
                     -speed * (1.0 + a2) * std::sin(theta - alpha) - circulation / (2.0 * pi * r), theta);
}

// Flow in the wedge between the walls θ1 and θ2, n = π / (θ2 - θ1), with θ measured from θ1:
// V_r = n V r^(n-1) cos(nθ), V_θ = -n V r^(n-1) sin(nθ). nullopt outside the wedge.
std::optional<Vec2> exactSector(double strength, double wall1, double wall2, Vec2 vertex, Vec2 p) {
    constexpr double edge = 1e-9; // points this close to a wall count as on it
    const double opening = wall2 - wall1;
    const auto [r, theta] = polarAbout(p, vertex);
    double local = std::fmod(theta - wall1, 2.0 * pi);
    if (local < 0.0) local += 2.0 * pi;
    if (local > 2.0 * pi - edge && opening < 2.0 * pi - edge) local = 0.0;
    if (local > opening + edge) return std::nullopt;
    local = std::min(local, opening);
    const double n = pi / opening;
    const double magnitude = n * strength * std::pow(r, n - 1.0);
    return fromPolar(magnitude * std::cos(n * local), -magnitude * std::sin(n * local), theta);
}

// Cylinder of radius a at the origin in a stream V∞ along +x, with circulation Γ:
// ψ = V∞ (r − a²/r) sin θ + (Γ / 2π) ln(r / a), which is 0 on the cylinder.
double cylinderPsi(double speed, double radius, double circulation, Vec2 p) {
    const auto [r, theta] = polarAbout(p, {});
    return speed * (r - radius * radius / r) * std::sin(theta) + circulation / (2.0 * pi) * std::log(r / radius);
}

// Half-height h of the Rankine oval with V∞ = 1, b = 1, Λ = 2π: V∞ h = (Λ / 2π)(π − 2 atan(h / b)).
double ovalHalfHeight() {
    double lo = 0.0;
    double hi = 5.0;
    for (int k = 0; k < 200; ++k) {
        const double mid = 0.5 * (lo + hi);
        (mid - (pi - 2.0 * std::atan(mid)) > 0.0 ? hi : lo) = mid;
    }
    return 0.5 * (lo + hi);
}

bool at(Vec2 p, Vec2 singularity) { return length(p - singularity) < 1e-9; }

// --- Comparing a whole field with theory --------------------------------------------------

struct Exact {
    enum Kind { Value, Singular, Outside } kind = Value;
    Vec2 v;
};
using ExactField = std::function<Exact(Vec2)>;

Exact value(Vec2 v) { return {Exact::Value, v}; }
constexpr Exact k_singular{Exact::Singular, {}};
constexpr Exact k_outside{Exact::Outside, {}};

struct GridStats {
    double error = 0.0;
    int compared = 0;
    int singular = 0;   // nodes on a singular point, skipped
    int masked = 0;     // nodes outside the flow domain that the program masks, as it should
    int maskErrors = 0; // nodes masked when they should not be, or the other way round

    GridStats& operator+=(const GridStats& o) {
        error = std::max(error, o.error);
        compared += o.compared;
        singular += o.singular;
        masked += o.masked;
        maskErrors += o.maskErrors;
        return *this;
    }
};

// Every node of the grid over `view`: |V_program - V_exact| relative to |V_exact|, but to no less
// than the median exact speed, so that nodes where the flow nearly stops (stagnation points) do not
// turn rounding into large relative errors. The same measure as tools/report_figures.py.
GridStats compareGrid(const FlowField& field, const ExactField& exact, const Rect& view = k_view) {
    GridStats stats;
    std::vector<std::pair<Vec2, Vec2>> pairs; // program, exact
    pairs.reserve(static_cast<std::size_t>(k_gridColumns * k_gridRows));
    for (int j = 0; j < k_gridRows; ++j) {
        for (int i = 0; i < k_gridColumns; ++i) {
            const Vec2 p{view.min.x + view.size().x * i / (k_gridColumns - 1),
                         view.min.y + view.size().y * j / (k_gridRows - 1)};
            const Exact e = exact(p);
            if (e.kind == Exact::Singular) {
                ++stats.singular;
                continue;
            }
            const bool inside = field.inDomain(p);
            if (e.kind == Exact::Outside) {
                ++(inside ? stats.maskErrors : stats.masked);
                continue;
            }
            if (!inside) {
                ++stats.maskErrors;
                continue;
            }
            pairs.emplace_back(field.velocity(p), e.v);
        }
    }
    if (pairs.empty()) {
        stats.error = inf;
        return stats;
    }
    std::vector<double> speeds;
    speeds.reserve(pairs.size());
    for (const auto& [program, ex] : pairs) speeds.push_back(length(ex));
    const auto middle = speeds.begin() + static_cast<std::ptrdiff_t>(speeds.size() / 2);
    std::nth_element(speeds.begin(), middle, speeds.end());
    const double median = *middle;
    for (const auto& [program, ex] : pairs) {
        const double e = length(program - ex) / std::max(length(ex), median);
        stats.error = std::isfinite(e) ? std::max(stats.error, e) : inf;
    }
    stats.compared = static_cast<int>(pairs.size());
    if (stats.maskErrors > 0) stats.error = inf;
    return stats;
}

VerificationResult gridResult(const GridStats& g, std::vector<Comparison> comparisons, int fields = 1) {
    VerificationResult r;
    r.error = g.error;
    r.tolerance = k_exactTolerance;
    r.errorLabel = "max |V − V_exact| / |V_exact| over every grid node";
    r.samples = g.compared;
    r.comparisons = std::move(comparisons);
    r.note = fields == 1 ? std::format("{} grid nodes compared over the view", count(g.compared))
                         : std::format("{} grid nodes compared over the view, in {} flows", count(g.compared), fields);
    if (g.singular > 0) r.note += std::format("; {} on a singular point skipped", g.singular);
    if (g.masked > 0) r.note += std::format("; {} outside the flow domain, correctly masked", count(g.masked));
    if (g.maskErrors > 0) r.note += std::format("; {} masked wrongly", count(g.maskErrors));
    r.note += ".";
    return finish(std::move(r));
}

Comparison velocityAt(const FlowField& field, Vec2 p, Vec2 exact) {
    return {"V at " + point(p), vec(field.velocity(p)), vec(exact)};
}

// --- Scenes -------------------------------------------------------------------------------

Scene withPlot(Scene scene, void (*setup)(PlotSettings&)) {
    setup(scene.plot);
    return scene;
}

// A bit of everything, for the checks that hold for any flow.
Scene mixedScene() {
    return {.elements = {UniformFlow{.speed = 1.0, .angle = 15.0 * deg},
                         SourceSink{.strength = 2.5, .position = {-1.5, 0.6}},
                         SourceSink{.strength = -1.8, .position = {1.6, -0.4}},
                         Vortex{.circulation = 3.0, .position = {0.2, 1.1}},
                         Doublet{.strength = 0.3, .position = {0.4, -1.2}, .angle = 35.0 * deg}}};
}

Scene uniformScene() { return {.elements = {UniformFlow{.speed = 1.0, .angle = 45.0 * deg}}}; }
Scene sourceSinkScene() {
    return {.elements = {SourceSink{.strength = 2.0 * pi, .position = {-1.5, 0.0}},
                         SourceSink{.strength = -2.0 * pi, .position = {1.5, 0.0}}}};
}
Scene vortexScene() { return {.elements = {Vortex{.circulation = 2.0 * pi}}}; }
Scene doubletScene() { return {.elements = {Doublet{.strength = 1.0}}}; }
Scene cornerScene() {
    return withPlot({.elements = {SectorFlow{.strength = 1.0, .wall1 = 0.0, .wall2 = 90.0 * deg}}},
                    [](PlotSettings& p) { p.view = {{-1.0, -0.6}, {4.0, 2.5}}; });
}
Scene plateScene() { return {.elements = {SectorFlow{.strength = 1.0, .wall1 = 0.0, .wall2 = 2.0 * pi}}}; }
Scene cylinderScene() { return {.elements = {UniformFlow{}, Doublet{.strength = 1.0}}}; }
Scene liftingCylinderScene() {
    return {.elements = {UniformFlow{}, Doublet{.strength = 1.0}, Vortex{.circulation = 2.0 * pi}}};
}
Scene rankineOvalScene() {
    return {.elements = {UniformFlow{}, SourceSink{.strength = 2.0 * pi, .position = {-1.0, 0.0}},
                         SourceSink{.strength = -2.0 * pi, .position = {1.0, 0.0}}}};
}
Scene halfBodyScene() {
    return {.elements = {UniformFlow{}, SourceSink{.strength = 2.0 * pi, .position = {-1.0, 0.0}}}};
}
Scene sourceNearWallScene() {
    return {.elements = {SourceSink{.strength = 2.0 * pi, .position = {0.0, 1.0}}, SymmetryWall{}}};
}
Scene inclinedWallScene() {
    return {.elements = {UniformFlow{.speed = 1.0, .angle = 10.0 * deg},
                         SourceSink{.strength = 4.0, .position = {1.0, 1.0}},
                         Vortex{.circulation = -3.0, .position = {-1.5, 0.5}},
                         Doublet{.strength = 0.7, .position = {0.5, 2.0}, .angle = 70.0 * deg},
                         SymmetryWall{.point = {0.3, -0.8}, .angle = 25.0 * deg}}};
}
Scene cornerWallsScene() {
    return {.elements = {Vortex{.circulation = 1.0, .position = {1.0, 2.0}}, SymmetryWall{},
                         SymmetryWall{.angle = 90.0 * deg}}};
}
Scene channelSourceScene() {
    return {.elements = {SourceSink{.strength = 2.0 * pi, .position = {0.0, 0.4}}, SymmetryWall{.point = {0.0, -1.0}},
                         SymmetryWall{.point = {0.0, 1.0}}}};
}
Scene inclinedChannelScene() {
    const SymmetryWall lower{.point = {0.3, -0.8}, .angle = 25.0 * deg};
    return {.elements = {UniformFlow{.speed = 1.0, .angle = 10.0 * deg},
                         SourceSink{.strength = 4.0, .position = {1.0, 0.0}},
                         Vortex{.circulation = -3.0, .position = {-1.5, -0.5}},
                         Doublet{.strength = 0.7, .position = {0.5, 0.9}, .angle = 70.0 * deg}, lower,
                         SymmetryWall{.point = lower.point + lower.normal() * 2.0, .angle = lower.angle}}};
}
Scene surfacePressureScene() {
    return withPlot(liftingCylinderScene(), [](PlotSettings& p) { p.showSurfacePressure = true; });
}
Scene dragScene() { return withPlot(rankineOvalScene(), [](PlotSettings& p) { p.showSurfacePressure = true; }); }
Scene liftScene() {
    return withPlot({.elements = {UniformFlow{.speed = 2.0, .angle = 20.0 * deg},
                                  Doublet{.strength = 2.0, .position = {0.5, -0.3}, .angle = 20.0 * deg},
                                  Vortex{.circulation = 2.0 * pi, .position = {0.5, -0.3}}}},
                    [](PlotSettings& p) { p.showSurfacePressure = true; });
}
Scene equipotentialScene() {
    return withPlot({.elements = {UniformFlow{.speed = 1.0, .angle = 20.0 * deg},
                                  Doublet{.strength = 1.0, .angle = 20.0 * deg}}},
                    [](PlotSettings& p) { p.showEquipotentials = true; });
}

Scene offBodyStagnationScene() {
    return {.elements = {UniformFlow{}, Doublet{.strength = 1.0}, Vortex{.circulation = 6.0 * pi}}};
}
Scene twoSourcesScene() {
    return {.elements = {SourceSink{.strength = 2.0 * pi, .position = {-1.0, 0.0}},
                         SourceSink{.strength = 2.0 * pi, .position = {1.0, 0.0}}}};
}
const Vec2 k_wedgeElement{1.5 * std::cos(20.0 * deg), 1.5 * std::sin(20.0 * deg)};
Scene wedgeSourceScene() {
    return {.elements = {SourceSink{.strength = 2.0 * pi, .position = k_wedgeElement}, SymmetryWall{},
                         SymmetryWall{.angle = 60.0 * deg}}};
}
Scene channelVortexScene() {
    return {.elements = {Vortex{.circulation = 2.0 * pi}, SymmetryWall{.point = {0.0, -1.0}},
                         SymmetryWall{.point = {0.0, 1.0}}}};
}
Scene halfBodyPressureScene() {
    return withPlot(halfBodyScene(), [](PlotSettings& p) { p.showSurfacePressure = true; });
}
Scene obliqueSectorScene() {
    return {.elements = {SectorFlow{.strength = 1.3, .vertex = {0.31, -0.97}, .wall1 = 30.0 * deg, .wall2 = 120.0 * deg}}};
}
Scene radialScene() { return {.elements = {SourceSink{.strength = 2.0 * pi, .position = {0.3, -0.2}}}}; }
Scene dyeScene() {
    Scene scene = liftingCylinderScene();
    scene.rakes.push_back({.start = {-3.0, -1.5}, .end = {-3.0, 1.5}, .emitters = 5});
    return scene;
}

// Exact sum of the elements of mixedScene().
Vec2 exactMixed(Vec2 p) {
    return exactUniform(1.0, 15.0 * deg) + exactSource(2.5, {-1.5, 0.6}, p) + exactSource(-1.8, {1.6, -0.4}, p) +
           exactVortex(3.0, {0.2, 1.1}, p) + exactDoublet(0.3, 35.0 * deg, {0.4, -1.2}, p);
}

// --- Foundations ------------------------------------------------------------------------

// Points spread over the view, at least 0.25 from the singular points of mixedScene(). A fixed
// sequence, so every run checks the same points.
std::vector<Vec2> scatteredPoints(int count) {
    const Vec2 singular[] = {{-1.5, 0.6}, {1.6, -0.4}, {0.2, 1.1}, {0.4, -1.2}};
    std::uint32_t state = 20'240'601u;
    const auto uniform = [&state] {
        state = state * 1'664'525u + 1'013'904'223u;
        return static_cast<double>(state >> 8) / static_cast<double>(1u << 24);
    };
    std::vector<Vec2> points;
    while (static_cast<int>(points.size()) < count) {
        const Vec2 p{k_view.min.x + k_view.size().x * uniform(), k_view.min.y + k_view.size().y * uniform()};
        if (std::ranges::none_of(singular, [p](Vec2 s) { return length(p - s) < 0.25; })) points.push_back(p);
    }
    return points;
}

VerificationResult laplace() {
    const FlowField field = modelOf(mixedScene()).field;
    constexpr double h = 1e-5;
    double divergence = 0.0;
    double curl = 0.0;
    int samples = 0;
    for (const Vec2 p : scatteredPoints(2000)) {
        const Vec2 dx = (field.velocity(p + Vec2{h, 0.0}) - field.velocity(p - Vec2{h, 0.0})) / (2.0 * h);
        const Vec2 dy = (field.velocity(p + Vec2{0.0, h}) - field.velocity(p - Vec2{0.0, h})) / (2.0 * h);
        const double gradient = std::sqrt(lengthSquared(dx) + lengthSquared(dy));
        divergence = std::max(divergence, std::abs(dx.x + dy.y) / gradient);
        curl = std::max(curl, std::abs(dx.y - dy.x) / gradient);
        ++samples;
    }
    VerificationResult r;
    r.error = std::max(divergence, curl);
    r.tolerance = 1e-6;
    r.errorLabel = "max |div V| and |curl V| relative to the velocity gradient, by central differences";
    r.samples = samples;
    r.comparisons = {{"div V = ∂u/∂x + ∂v/∂y (incompressible)", num(divergence), "0"},
                     {"curl V = ∂v/∂x − ∂u/∂y (irrotational)", num(curl), "0"}};
    r.note = std::format("{} points spread over the view, at least 0.25 from every singular point. "
                         "The tolerance allows for the finite differences (step 10⁻⁵).",
                         count(samples));
    return finish(std::move(r));
}

VerificationResult cauchyRiemann() {
    const Vec2 c{0.3, -0.2};
    const FlowElement elements[] = {
        UniformFlow{.speed = 1.7, .angle = 25.0 * deg},
        SourceSink{.strength = -2.4, .position = c},
        Vortex{.circulation = 3.1, .position = c},
        Doublet{.strength = 0.8, .position = c, .angle = 40.0 * deg},
        SectorFlow{.strength = 1.2, .vertex = c, .wall1 = 30.0 * deg, .wall2 = 160.0 * deg},
        SectorFlow{.strength = 0.9, .vertex = c, .wall1 = -45.0 * deg, .wall2 = 225.0 * deg},
    };
    const char* names[] = {"Uniform flow", "Sink", "Vortex", "Doublet", "Sector, n ≈ 1.38", "Sector, n = 2/3"};
    // Inside every wedge and away from the branch cut of log along -x from c.
    const Vec2 points[] = {{1.1, 0.9}, {0.5, 1.4}, {-0.4, 0.8}, {1.6, 0.1}};
    constexpr double h = 1e-6;
    VerificationResult r;
    for (std::size_t k = 0; k < std::size(elements); ++k) {
        double worst = 0.0;
        for (const Vec2 p : points) {
            const Complex w = complexVelocity(elements[k], p);
            const Complex dFdx =
                (complexPotential(elements[k], p + Vec2{h, 0.0}) - complexPotential(elements[k], p - Vec2{h, 0.0})) / (2.0 * h);
            const Complex dFdy =
                (complexPotential(elements[k], p + Vec2{0.0, h}) - complexPotential(elements[k], p - Vec2{0.0, h})) / (2.0 * h);
            // dF/dz = ∂F/∂x = -i ∂F/∂y, i.e. u = ∂φ/∂x = ∂ψ/∂y and v = ∂φ/∂y = -∂ψ/∂x.
            const double scale = 1.0 + std::abs(w);
            worst = std::max({worst, std::abs(dFdx - w) / scale, std::abs(dFdy - Complex{0.0, 1.0} * w) / scale});
            r.samples += 2;
        }
        r.error = std::max(r.error, worst);
        r.comparisons.push_back({std::string(names[k]) + ": |dF/dz − W|", num(worst), "0"});
    }
    r.tolerance = 1e-6;
    r.errorLabel = "max |dF/dz − W| / (1 + |W|), dF/dz by central differences";
    r.note = "Every element type, at four points each, in x and in y. The tolerance allows for the finite "
             "differences (step 10⁻⁶).";
    return finish(std::move(r));
}

VerificationResult fluxAndCirculation() {
    const FlowField field = modelOf(mixedScene()).field;
    struct Contour {
        const char* name;
        Vec2 centre;
        double radius;
        double flux;        // the source strengths inside
        double circulation; // counter-clockwise, so minus the (clockwise) vortex strengths inside
    };
    const Contour contours[] = {
        {"Circle around the source", {-1.5, 0.6}, 0.4, 2.5, 0.0},
        {"Circle around the sink", {1.6, -0.4}, 0.4, -1.8, 0.0},
        {"Circle around the vortex", {0.2, 1.1}, 0.4, 0.0, -3.0},
        {"Circle around the doublet", {0.4, -1.2}, 0.4, 0.0, 0.0},
        {"Circle around everything", {0.0, 0.0}, 3.0, 0.7, -3.0},
        {"Circle around nothing", {2.6, 1.6}, 0.5, 0.0, 0.0},
    };
    constexpr int n = 1024; // the trapezoidal rule on a circle converges geometrically
    VerificationResult r;
    for (const Contour& c : contours) {
        double flux = 0.0;
        double circulation = 0.0;
        const double ds = 2.0 * pi * c.radius / n;
        for (int k = 0; k < n; ++k) {
            const double t = 2.0 * pi * k / n;
            const Vec2 normal{std::cos(t), std::sin(t)};
            const Vec2 v = field.velocity(c.centre + normal * c.radius);
            flux += dot(v, normal) * ds;
            circulation += dot(v, perp(normal)) * ds;
        }
        r.samples += n;
        r.error = std::max({r.error, std::abs(flux - c.flux) / 3.0, std::abs(circulation - c.circulation) / 3.0});
        const auto zero = [](double x) { return std::abs(x) < 1e-12 ? 0.0 : x; };
        r.comparisons.push_back({c.name, std::format("Q = {}, Γ = {}", num(zero(flux)), num(zero(circulation))),
                                 std::format("Q = {}, Γ = {}", num(c.flux), num(c.circulation))});
    }
    r.tolerance = 1e-9;
    r.errorLabel = "max |∫ v·n ds − ΣΛ| and |∫ v·t ds + ΣΓ| around each circle, relative to the largest strength";
    r.note = "Q = ∫ v·n ds is the volume flow out of the circle, Γ = ∫ v·t ds the circulation around it "
             "(counter-clockwise, so a clockwise vortex Γ = 3 gives −3). 1024 points per circle.";
    return finish(std::move(r));
}

VerificationResult superposition() {
    const FlowField field = modelOf(mixedScene()).field;
    const GridStats g = compareGrid(field, [](Vec2 p) {
        const bool singular = at(p, {-1.5, 0.6}) || at(p, {1.6, -0.4}) || at(p, {0.2, 1.1}) || at(p, {0.4, -1.2});
        return singular ? k_singular : value(exactMixed(p));
    });
    return gridResult(g, {velocityAt(field, {0.0, 0.0}, exactMixed({0.0, 0.0})),
                          velocityAt(field, {-3.0, -2.0}, exactMixed({-3.0, -2.0}))});
}

VerificationResult singularPoints() {
    using Term = std::function<Vec2(Vec2)>;
    const Term terms[] = {[](Vec2) { return exactUniform(1.0, 15.0 * deg); },
                          [](Vec2 p) { return exactSource(2.5, {-1.5, 0.6}, p); },
                          [](Vec2 p) { return exactSource(-1.8, {1.6, -0.4}, p); },
                          [](Vec2 p) { return exactVortex(3.0, {0.2, 1.1}, p); },
                          [](Vec2 p) { return exactDoublet(0.3, 35.0 * deg, {0.4, -1.2}, p); }};
    struct Centre {
        const char* name;
        Vec2 position;
        std::size_t term; // the element centred here
    };
    const Centre centres[] = {{"Source", {-1.5, 0.6}, 1}, {"Sink", {1.6, -0.4}, 2}, {"Vortex", {0.2, 1.1}, 3}, {"Doublet", {0.4, -1.2}, 4}};
    const FlowField field = modelOf(mixedScene()).field;
    VerificationResult r;
    for (const Centre& c : centres) {
        Vec2 others{};
        for (std::size_t k = 0; k < std::size(terms); ++k) {
            if (k != c.term) others += terms[k](c.position);
        }
        const Vec2 v = field.velocity(c.position);
        const double e = length(v - others) / length(others);
        r.error = std::isfinite(e) ? std::max(r.error, e) : inf;
        ++r.samples;
        r.comparisons.push_back({std::format("{}: V at its own centre", c.name), vec(v), vec(others) + " (the others)"});
    }
    // A plate edge is singular too: only the uniform flow is left at the vertex.
    const FlowField plate = modelOf({.elements = {UniformFlow{.speed = 1.0, .angle = 15.0 * deg},
                                                  SectorFlow{.strength = 1.0, .wall1 = 0.0, .wall2 = 2.0 * pi}}})
                                .field;
    const Vec2 v = plate.velocity({});
    const double e = length(v - exactUniform(1.0, 15.0 * deg));
    r.error = std::isfinite(e) ? std::max(r.error, e) : inf;
    ++r.samples;
    r.comparisons.push_back({"Plate edge: V at the vertex", vec(v), vec(exactUniform(1.0, 15.0 * deg)) + " (the stream)"});
    r.tolerance = k_exactTolerance;
    r.errorLabel = "max |V − V_others| / |V_others| at each singular point";
    r.note = "An element's own term is left out at its centre, so the velocity stays finite there.";
    return finish(std::move(r));
}

Vec2 turned(Vec2 v, double angle) {
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    return {c * v.x - s * v.y, s * v.x + c * v.y};
}

Vec2 mirroredInX(Vec2 v) { return {v.x, -v.y}; }

// `element` rotated about the origin.
SceneElement turnedElement(SceneElement element, double a) {
    std::visit(
        [a](auto& e) {
            using T = std::decay_t<decltype(e)>;
            if constexpr (std::is_same_v<T, UniformFlow>) {
                e.angle += a;
            } else if constexpr (std::is_same_v<T, SourceSink> || std::is_same_v<T, Vortex>) {
                e.position = turned(e.position, a);
            } else if constexpr (std::is_same_v<T, VortexPatch>) {
                std::vector<Vec2> points = patchVortices(e);
                for (Vec2& p : points) p = turned(p, a);
                setPatchVortices(e, points);
            } else if constexpr (std::is_same_v<T, Doublet>) {
                e.position = turned(e.position, a);
                e.angle += a;
            } else if constexpr (std::is_same_v<T, SectorFlow>) {
                e.vertex = turned(e.vertex, a);
                e.wall1 += a;
                e.wall2 += a;
            } else if constexpr (std::is_same_v<T, PanelBody> || std::is_same_v<T, ThinAirfoil>) {
                e.position = turned(e.position, a);
                e.angle += a;
            } else {
                e.point = turned(e.point, a);
                e.angle += a;
            }
        },
        element);
    return element;
}

// `element` reflected in the x axis. A vortex turns the other way, and a sector's flow runs in along
// what was its first wall, so both change sign.
SceneElement mirroredElement(SceneElement element) {
    std::visit(
        [](auto& e) {
            using T = std::decay_t<decltype(e)>;
            if constexpr (std::is_same_v<T, UniformFlow>) {
                e.angle = -e.angle;
            } else if constexpr (std::is_same_v<T, SourceSink>) {
                e.position = mirroredInX(e.position);
            } else if constexpr (std::is_same_v<T, Vortex>) {
                e.position = mirroredInX(e.position);
                e.circulation = -e.circulation;
            } else if constexpr (std::is_same_v<T, VortexPatch>) {
                std::vector<Vec2> points = patchVortices(e);
                for (Vec2& p : points) p = mirroredInX(p);
                setPatchVortices(e, points);
                e.circulation = -e.circulation;
            } else if constexpr (std::is_same_v<T, Doublet>) {
                e.position = mirroredInX(e.position);
                e.angle = -e.angle;
            } else if constexpr (std::is_same_v<T, SectorFlow>) {
                e.vertex = mirroredInX(e.vertex);
                e.strength = -e.strength;
                e.wall1 = -std::exchange(e.wall2, -e.wall1);
            } else if constexpr (std::is_same_v<T, PanelBody>) {
                // An ellipse and a rectangle are symmetric about their own axes; an airfoil turns over,
                // and an outline is mirrored in its own frame.
                e.position = mirroredInX(e.position);
                e.angle = -e.angle;
                if (e.shape == PanelShape::Naca) e.nacaCamber = -e.nacaCamber;
                for (Vec2& p : e.outline) p.y = -p.y;
            } else if constexpr (std::is_same_v<T, ThinAirfoil>) {
                // The camber line turns over.
                e.position = mirroredInX(e.position);
                e.angle = -e.angle;
                e.nacaCamber = -e.nacaCamber;
                e.arcCamber = -e.arcCamber;
            } else {
                e.point = mirroredInX(e.point);
                e.angle = -e.angle;
            }
        },
        element);
    return element;
}

// The flow of `scene` with every element mapped, against the flow of `scene` moved the same way.
// Both sides round the positions differently, which a doublet's 1/r² turns into an error growing as
// 1/r, so nodes within 0.01 of a singular point are left out.
GridStats compareMoved(const Scene& scene, const std::function<SceneElement(SceneElement)>& move,
                       const std::function<Vec2(Vec2)>& forward, const std::function<Vec2(Vec2)>& back) {
    const FlowField original = modelOf(scene).field;
    Scene moved = scene;
    for (SceneElement& element : moved.elements) element = move(std::move(element));
    return compareGrid(modelOf(moved).field, [&](Vec2 p) {
        const Vec2 q = back(p);
        if (original.nearSingularity(q, 0.01)) return k_singular;
        return original.inDomain(q) ? value(forward(original.velocity(q))) : k_outside;
    });
}

VerificationResult symmetries() {
    constexpr double a = 33.0 * deg;
    const Scene scenes[] = {inclinedWallScene(), inclinedChannelScene(), obliqueSectorScene()};
    GridStats g;
    for (const Scene& scene : scenes) {
        g += compareMoved(
            scene, [](SceneElement e) { return turnedElement(std::move(e), a); }, [](Vec2 v) { return turned(v, a); },
            [](Vec2 v) { return turned(v, -a); });
        g += compareMoved(scene, [](SceneElement e) { return mirroredElement(std::move(e)); }, mirroredInX, mirroredInX);
    }
    VerificationResult r = gridResult(g, {{"Flows compared", "6", "3 scenes, turned 33° and mirrored in the x axis"}}, 6);
    r.note += " Nodes within 0.01 of a singular point count as on it: the two sides round their positions differently, "
              "and next to a doublet that is all the difference there is.";
    return r;
}

// F(b) − F(a) = ∫ W dz along the straight line, from the velocity the plot uses (Simpson's rule).
Complex integrateVelocity(const FlowField& field, Vec2 a, Vec2 b) {
    constexpr int n = 4000;
    const auto w = [&](int k) {
        const Vec2 v = field.velocity(a + (b - a) * (static_cast<double>(k) / n));
        return Complex{v.x, -v.y};
    };
    Complex sum = w(0) + w(n);
    for (int k = 1; k < n; ++k) sum += w(k) * (k % 2 == 1 ? 4.0 : 2.0);
    return sum * toComplex(b - a) / (3.0 * n);
}

VerificationResult lineIntegrals() {
    struct Path {
        const FlowField* field;
        const char* name;
        Vec2 from;
        Vec2 to;
    };
    const FlowField mixed = modelOf(mixedScene()).field;
    const FlowField channel = modelOf(channelSourceScene()).field;
    // None crosses a branch cut of φ or ψ, which run along −x from a source or a vortex, and along
    // the channel from a channel's source.
    const Path paths[] = {{&mixed, "Above every element", {-3.0, 1.5}, {3.0, 1.6}},
                          {&mixed, "Below every element", {-3.0, -2.0}, {3.0, -1.5}},
                          {&mixed, "Right of every element", {2.0, -2.0}, {2.5, 2.0}},
                          {&channel, "Along a channel, below the source", {-3.0, -0.8}, {3.0, 0.2}},
                          {&channel, "Along a channel, above the source", {-3.0, 0.7}, {3.0, 0.9}}};
    VerificationResult r;
    for (const Path& path : paths) {
        const Complex program = path.field->complexPotential(path.to) - path.field->complexPotential(path.from);
        const Complex integral = integrateVelocity(*path.field, path.from, path.to);
        r.error = std::max(r.error, std::abs(program - integral) / 3.0);
        r.samples += 4001;
        r.comparisons.push_back({std::format("{}: Δφ, Δψ", path.name), std::format("{:.9f}, {:.9f}", program.real(), program.imag()),
                                 std::format("{:.9f}, {:.9f} (∫ V)", integral.real(), integral.imag())});
    }
    r.tolerance = 1e-9;
    r.errorLabel = "max |ΔF − ∫ W dz| along each path, relative to the largest strength";
    r.note = "Simpson's rule with 4,000 intervals, along paths that keep clear of the branch cuts of log z.";
    return finish(std::move(r));
}

VerificationResult bernoulliEuler() {
    const FlowModel model = modelOf(mixedScene());
    const FlowField& field = model.field;
    const double stream = model.freeStreamSpeed;
    constexpr double h = 1e-5;
    const auto cp = [&](Vec2 p) { return pressureCoefficient(length(field.velocity(p)), stream); };
    VerificationResult r;
    for (const Vec2 p : scatteredPoints(2000)) {
        const Vec2 ex{h, 0.0};
        const Vec2 ey{0.0, h};
        const Vec2 dx = (field.velocity(p + ex) - field.velocity(p - ex)) / (2.0 * h);
        const Vec2 dy = (field.velocity(p + ey) - field.velocity(p - ey)) / (2.0 * h);
        const Vec2 v = field.velocity(p);
        const Vec2 acceleration = dx * v.x + dy * v.y;
        // −∇p / ρ with p − p∞ = ½ ρ V∞² Cp.
        const Vec2 pressure = Vec2{cp(p + ex) - cp(p - ex), cp(p + ey) - cp(p - ey)} * (-0.25 * stream * stream / h);
        const double scale = length(v) * std::sqrt(lengthSquared(dx) + lengthSquared(dy));
        r.error = std::max(r.error, length(acceleration - pressure) / scale);
        ++r.samples;
    }
    r.tolerance = 1e-6;
    r.errorLabel = "max |(V·∇)V + ∇p/ρ| relative to |V| |∇V|, by central differences";
    r.comparisons = {{"max |(V·∇)V + ∇p/ρ|, relative", num(r.error), "0"}};
    r.note = std::format("{} points spread over the view, with p from the Cp the program shows. The tolerance allows for "
                         "the finite differences (step 10⁻⁵).",
                         count(r.samples));
    return finish(std::move(r));
}

// --- Elementary flows -------------------------------------------------------------------

VerificationResult uniform() {
    const FlowField field = modelOf(uniformScene()).field;
    const FlowField level = modelOf({.elements = {UniformFlow{.speed = 1.0, .angle = 0.0}}}).field;
    const Vec2 v = exactUniform(1.0, 45.0 * deg);
    const Vec2 along = exactUniform(1.0, 0.0);
    GridStats g = compareGrid(field, [v](Vec2) { return value(v); });
    g += compareGrid(level, [along](Vec2) { return value(along); });
    return gridResult(g, {velocityAt(field, {3.0, -2.0}, v), velocityAt(level, {3.0, -2.0}, along)}, 2);
}

VerificationResult sourceSink() {
    const FlowField source = modelOf({.elements = {SourceSink{.strength = 2.0 * pi}}}).field;
    const FlowField sink = modelOf({.elements = {SourceSink{.strength = -2.0 * pi, .position = {1.0, 0.5}}}}).field;
    const auto exactSourceAt = [](Vec2 p) { return at(p, {}) ? k_singular : value(exactSource(2.0 * pi, {}, p)); };
    const auto exactSinkAt = [](Vec2 p) {
        return at(p, {1.0, 0.5}) ? k_singular : value(exactSource(-2.0 * pi, {1.0, 0.5}, p));
    };
    GridStats g = compareGrid(source, exactSourceAt);
    g += compareGrid(sink, exactSinkAt);
    return gridResult(g,
                      {{"Source Λ = 2π: V at (1, 0)", vec(source.velocity({1.0, 0.0})), vec(exactSource(2.0 * pi, {}, {1.0, 0.0}))},
                       {"Sink Λ = −2π: V at (2, 0.5)", vec(sink.velocity({2.0, 0.5})),
                        vec(exactSource(-2.0 * pi, {1.0, 0.5}, {2.0, 0.5}))}},
                      2);
}

VerificationResult vortex() {
    const FlowField clockwise = modelOf(vortexScene()).field;
    const FlowField anticlockwise = modelOf({.elements = {Vortex{.circulation = -3.0, .position = {1.0, -0.5}}}}).field;
    GridStats g = compareGrid(clockwise, [](Vec2 p) { return at(p, {}) ? k_singular : value(exactVortex(2.0 * pi, {}, p)); });
    g += compareGrid(anticlockwise, [](Vec2 p) {
        return at(p, {1.0, -0.5}) ? k_singular : value(exactVortex(-3.0, {1.0, -0.5}, p));
    });
    return gridResult(g,
                      {{"Γ = 2π: V at (1, 0)", vec(clockwise.velocity({1.0, 0.0})), vec(exactVortex(2.0 * pi, {}, {1.0, 0.0}))},
                       {"Γ = 2π: V at (0, 1)", vec(clockwise.velocity({0.0, 1.0})), vec(exactVortex(2.0 * pi, {}, {0.0, 1.0}))}},
                      2);
}

VerificationResult doublet() {
    const FlowField axial = modelOf(doubletScene()).field;
    const Vec2 c{0.3, -0.2};
    const FlowField rotated = modelOf({.elements = {Doublet{.strength = 0.8, .position = c, .angle = 40.0 * deg}}}).field;
    GridStats g = compareGrid(axial, [](Vec2 p) { return at(p, {}) ? k_singular : value(exactDoublet(1.0, 0.0, {}, p)); });
    g += compareGrid(rotated, [c](Vec2 p) { return at(p, c) ? k_singular : value(exactDoublet(0.8, 40.0 * deg, c, p)); });
    return gridResult(g,
                      {{"μ = 1: V at (1, 0)", vec(axial.velocity({1.0, 0.0})), vec(exactDoublet(1.0, 0.0, {}, {1.0, 0.0}))},
                       {"μ = 1: V at (0, 1)", vec(axial.velocity({0.0, 1.0})), vec(exactDoublet(1.0, 0.0, {}, {0.0, 1.0}))}},
                      2);
}

ExactField sectorField(double strength, double wall1, double wall2, Vec2 vertex) {
    return [=](Vec2 p) {
        if (pi / (wall2 - wall1) < 1.0 && at(p, vertex)) return k_singular;
        const std::optional<Vec2> v = exactSector(strength, wall1, wall2, vertex, p);
        return v ? value(*v) : k_outside;
    };
}

VerificationResult corner() {
    const FlowField square = modelOf(cornerScene()).field;
    const Vec2 vertex{0.5, -1.0};
    const FlowField oblique =
        modelOf({.elements = {SectorFlow{.strength = 1.3, .vertex = vertex, .wall1 = 30.0 * deg, .wall2 = 120.0 * deg}}}).field;
    GridStats g = compareGrid(square, sectorField(1.0, 0.0, 90.0 * deg, {}));
    g += compareGrid(oblique, sectorField(1.3, 30.0 * deg, 120.0 * deg, vertex));
    return gridResult(g,
                      {velocityAt(square, {1.0, 1.0}, *exactSector(1.0, 0.0, 90.0 * deg, {}, {1.0, 1.0})),
                       velocityAt(square, {2.0, 0.5}, *exactSector(1.0, 0.0, 90.0 * deg, {}, {2.0, 0.5}))},
                      2);
}

VerificationResult plateEdge() {
    const FlowField field = modelOf(plateScene()).field;
    const GridStats g = compareGrid(field, sectorField(1.0, 0.0, 2.0 * pi, {}));
    return gridResult(g, {velocityAt(field, {-1.0, 0.0}, *exactSector(1.0, 0.0, 2.0 * pi, {}, {-1.0, 0.0})),
                          velocityAt(field, {1.0, 1.0}, *exactSector(1.0, 0.0, 2.0 * pi, {}, {1.0, 1.0})),
                          velocityAt(field, {1.0, -1.0}, *exactSector(1.0, 0.0, 2.0 * pi, {}, {1.0, -1.0}))});
}

// --- Superposition ----------------------------------------------------------------------

VerificationResult cylinder() {
    const FlowField straight = modelOf(cylinderScene()).field;
    const Vec2 c{1.0, -0.5};
    const double alpha = 30.0 * deg;
    const FlowField tilted = modelOf({.elements = {UniformFlow{.speed = 2.0, .angle = alpha},
                                                   Doublet{.strength = 2.0 * 0.49, .position = c, .angle = alpha}}})
                                 .field;
    GridStats g = compareGrid(straight, [](Vec2 p) {
        return at(p, {}) ? k_singular : value(exactCylinder(1.0, 0.0, 1.0, 0.0, {}, p));
    });
    g += compareGrid(tilted, [=](Vec2 p) { return at(p, c) ? k_singular : value(exactCylinder(2.0, alpha, 0.7, 0.0, c, p)); });

    // The circle r = a is a streamline: no flow through it.
    double radial = 0.0;
    for (int k = 0; k < 360; ++k) {
        const Vec2 n{std::cos(k * deg), std::sin(k * deg)};
        radial = std::max({radial, std::abs(dot(straight.velocity(n), n)), std::abs(dot(tilted.velocity(c + n * 0.7), n)) / 2.0});
    }
    VerificationResult r =
        gridResult(g,
                   {velocityAt(straight, {0.0, 1.0}, exactCylinder(1.0, 0.0, 1.0, 0.0, {}, {0.0, 1.0})),
                    velocityAt(straight, {-1.0, 0.0}, exactCylinder(1.0, 0.0, 1.0, 0.0, {}, {-1.0, 0.0})),
                    {"max |V_r| / V∞ on the surface r = a", num(radial), "0"}},
                   2);
    r.error = std::max(r.error, radial);
    return finish(std::move(r));
}

VerificationResult liftingCylinder() {
    const FlowField field = modelOf(liftingCylinderScene()).field;
    const auto exact = [](Vec2 p) { return exactCylinder(1.0, 0.0, 1.0, 2.0 * pi, {}, p); };
    const GridStats g = compareGrid(field, [&](Vec2 p) { return at(p, {}) ? k_singular : value(exact(p)); });
    return gridResult(g, {velocityAt(field, {0.0, 1.0}, exact({0.0, 1.0})), velocityAt(field, {0.0, -1.0}, exact({0.0, -1.0})),
                          velocityAt(field, {2.0, 1.0}, exact({2.0, 1.0}))});
}

VerificationResult cylinderStagnation() {
    struct Case {
        double circulation;
        Vec2 expected[2]; // sorted by x
    };
    // sin θ = -Γ / 4π a V∞: θ = 180° and 0° without circulation, 210° and 330° for Γ = 2π.
    const Case cases[] = {{0.0, {{-1.0, 0.0}, {1.0, 0.0}}},
                          {2.0 * pi, {{std::cos(210.0 * deg), std::sin(210.0 * deg)}, {std::cos(330.0 * deg), std::sin(330.0 * deg)}}}};
    VerificationResult r;
    for (const Case& c : cases) {
        const FlowField field =
            modelOf({.elements = {UniformFlow{}, Doublet{.strength = 1.0}, Vortex{.circulation = c.circulation}}}).field;
        std::vector<Vec2> found = findStagnationPoints(field, {{-3.0, -3.0}, {3.0, 3.0}}, 1.0);
        if (found.size() != 2) return unable(std::format("Found {} stagnation points for Γ = {}, expected 2.", found.size(), num(c.circulation)));
        std::ranges::sort(found, {}, &Vec2::x);
        for (int k = 0; k < 2; ++k) {
            r.error = std::max(r.error, length(found[static_cast<std::size_t>(k)] - c.expected[k]));
            ++r.samples;
            r.comparisons.push_back({std::format("Γ = {}: stagnation point {}", c.circulation == 0.0 ? "0" : "2π", k + 1),
                                     std::format("({:.9f}, {:.9f})", found[static_cast<std::size_t>(k)].x + 0.0,
                                                 found[static_cast<std::size_t>(k)].y + 0.0),
                                     std::format("({:.9f}, {:.9f})", c.expected[k].x + 0.0, c.expected[k].y + 0.0)});
        }
    }
    r.tolerance = 1e-9;
    r.errorLabel = "max distance from the exact stagnation point, in cylinder radii";
    r.note = "Found by Newton's method on W(z) = 0 from a grid of starting points; the exact points lie on "
             "the cylinder where sin θ = −Γ / 4πaV∞.";
    return finish(std::move(r));
}

VerificationResult stagnationOffBody() {
    // With s = Γ / 4πaV∞ > 1 the two roots leave the cylinder along the line θ = −90°, at
    // r = a (s ± √(s² − 1)); at s = 1 they meet at the bottom of it as a double root.
    const auto found = [](double circulation) {
        const FlowField field =
            modelOf({.elements = {UniformFlow{}, Doublet{.strength = 1.0}, Vortex{.circulation = circulation}}}).field;
        std::vector<Vec2> points = findStagnationPoints(field, {{-3.0, -3.0}, {3.0, 3.0}}, 1.0);
        std::ranges::sort(points, {}, &Vec2::y);
        return points;
    };
    const std::vector<Vec2> apart = found(6.0 * pi);
    const std::vector<Vec2> merged = found(4.0 * pi);
    if (apart.size() != 2) return unable(std::format("Found {} stagnation points for Γ = 6π, expected 2.", apart.size()));
    if (merged.size() != 1) return unable(std::format("Found {} stagnation points for Γ = 4π, expected 1.", merged.size()));

    const double s = 1.5;
    const Vec2 outer{0.0, -(s + std::sqrt(s * s - 1.0))};
    const Vec2 inner{0.0, -(s - std::sqrt(s * s - 1.0))};
    const Vec2 bottom{0.0, -1.0};
    const auto shown = [](Vec2 p) { return std::format("({:.9f}, {:.9f})", p.x + 0.0, p.y + 0.0); };
    VerificationResult r;
    r.error = std::max({length(apart[0] - outer), length(apart[1] - inner), length(merged[0] - bottom)});
    r.samples = 3;
    r.tolerance = 1e-6;
    r.errorLabel = "max distance from the exact stagnation point, in cylinder radii";
    r.comparisons = {{"Γ = 6π: in the flow", shown(apart[0]), shown(outer)},
                     {"Γ = 6π: its mirror inside the cylinder", shown(apart[1]), shown(inner)},
                     {"Γ = 4π: double root", shown(merged[0]), shown(bottom)}};
    r.note = "Newton's method converges only linearly at a double root, which sets the tolerance.";
    return finish(std::move(r));
}

VerificationResult dividingLines() {
    struct Case {
        const char* name;
        Scene scene;
        Vec2 point;    // the stagnation point
        std::size_t lines;
        double circulation; // of the cylinder; the lines are ψ = 0
        bool cylinder;      // otherwise two sources on the x axis: the lines are the axes
    };
    const Case cases[] = {{"Cylinder", cylinderScene(), {1.0, 0.0}, 4, 0.0, true},
                          {"Lifting cylinder, Γ = 2π", liftingCylinderScene(), {std::cos(330.0 * deg), std::sin(330.0 * deg)}, 4, 2.0 * pi, true},
                          {"Double point, Γ = 4π", {.elements = {UniformFlow{}, Doublet{.strength = 1.0}, Vortex{.circulation = 4.0 * pi}}}, {0.0, -1.0}, 6, 4.0 * pi, true},
                          {"Between two equal sources", twoSourcesScene(), {0.0, 0.0}, 4, 0.0, false}};
    VerificationResult r;
    double spread = 0.0; // largest departure from evenly spaced directions at the point
    for (const Case& c : cases) {
        const FlowField field = modelOf(c.scene).field;
        const std::vector<Vec2> stagnation = findStagnationPoints(field, k_view, 1.0);
        const auto nearest = std::ranges::min_element(stagnation, {}, [&](Vec2 q) { return length(q - c.point); });
        if (nearest == stagnation.end() || length(*nearest - c.point) > 1e-5) return unable(std::format("No stagnation point found: {}.", c.name));
        const StreamlineSet set = dividingStreamlines(field, *nearest, stagnation, k_view);
        if (set.lines.size() != c.lines) {
            return unable(std::format("{}: {} dividing streamlines, expected {}.", c.name, set.lines.size(), c.lines));
        }
        double offset = 0.0;
        std::vector<double> directions;
        for (const auto& line : set.lines) {
            for (const Vec2 p : line) {
                // Near the centre ψ grows like 1/r, so its rounding says nothing about the line.
                if (c.cylinder && length(p) < 0.3) continue;
                offset = std::max(offset, c.cylinder ? std::abs(cylinderPsi(1.0, 1.0, c.circulation, p))
                                                     : std::min(std::abs(p.x), std::abs(p.y)));
                ++r.samples;
            }
            // The direction a line takes at the point, a short way along it, at each end that is at
            // the point: both, for a line that goes around a body and comes back.
            const auto direction = [&](auto first, auto last) {
                if (length(*first - c.point) > 1e-2) return;
                auto q = first;
                while (q + 1 != last && length(*q - c.point) < 0.03) ++q;
                directions.push_back(std::atan2(q->y - c.point.y, q->x - c.point.x));
            };
            direction(line.begin(), line.end());
            direction(line.rbegin(), line.rend());
        }
        // A line around a body is traced from both of its ends, so each direction may come twice.
        std::ranges::sort(directions);
        const auto duplicates = std::ranges::unique(directions, [](double a, double b) { return b - a < 5.0 * deg; });
        directions.erase(duplicates.begin(), duplicates.end());
        if (directions.size() != c.lines) {
            return unable(std::format("{}: {} directions at the point, expected {}.", c.name, directions.size(), c.lines));
        }
        directions.push_back(directions.front() + 2.0 * pi);
        double worst = 0.0;
        for (std::size_t k = 0; k + 1 < directions.size(); ++k) {
            worst = std::max(worst, std::abs(directions[k + 1] - directions[k] - 2.0 * pi / static_cast<double>(c.lines)));
        }
        spread = std::max(spread, worst);
        r.error = std::max(r.error, offset);
        r.comparisons.push_back({std::format("{}: lines through the point", c.name), std::to_string(c.lines), std::to_string(c.lines)});
        r.comparisons.push_back({std::format("{}: largest step between directions", c.name),
                                 std::format("{:.2f}°", (2.0 * pi / static_cast<double>(c.lines) + worst) / deg),
                                 std::format("{:.0f}°", 360.0 / static_cast<double>(c.lines))});
    }
    r.tolerance = 1e-5;
    r.errorLabel = "max |ψ| along the lines of the cylinders (distance from the axes for the two sources)";
    r.note = std::format("{} points of the lines drawn when a stagnation point is clicked. Directions are read 0.03 from "
                         "the point, where a line on a circle of radius 1 has turned by about 1°, and must be within 2° of even spacing.",
                         count(r.samples));
    if (spread > 2.0 * deg) r.error = inf;
    return finish(std::move(r));
}

// The one closed (or open) body found in `scene`, or nullopt.
std::optional<BodySurface> onlyBody(const FlowModel& model, bool closed) {
    const std::vector<BodySurface> bodies = findBodySurfaces(model, k_view);
    if (bodies.size() != 1 || bodies.front().closed != closed) return std::nullopt;
    return bodies.front();
}

VerificationResult rankineOval() {
    const FlowModel model = modelOf(rankineOvalScene());
    const std::optional<BodySurface> body = onlyBody(model, true);
    if (!body) return unable("Expected one closed body.");
    if (body->stagnationPoints.size() != 2) return unable("Expected two stagnation points on the oval.");

    // ψ = V∞ y + (Λ / 2π)(θ₁ − θ₂), with θ₁ and θ₂ the angles seen from the source and the sink.
    const auto psi = [](Vec2 p) { return p.y + (std::atan2(p.y, p.x + 1.0) - std::atan2(p.y, p.x - 1.0)); };
    double psiError = 0.0;
    double halfHeight = 0.0;
    for (const Vec2 p : body->points) {
        psiError = std::max(psiError, std::abs(psi(p)));
        halfHeight = std::max(halfHeight, std::abs(p.y));
    }
    // Stagnation points at x = ±√(b² + Λb / πV∞) = ±√3 (Anderson eq. 3.82); the half-height h solves
    // V∞ h = (Λ / 2π)(π − 2 atan(h / b)).
    double stagnation = 0.0;
    for (const Vec2 s : body->stagnationPoints) stagnation = std::max({stagnation, std::abs(std::abs(s.x) - std::sqrt(3.0)), std::abs(s.y)});
    const BodyForces forces = bodyForces(*body, model);

    VerificationResult r;
    r.error = std::max(psiError, stagnation);
    r.tolerance = 1e-6;
    r.errorLabel = "max |ψ| over the traced surface (should be 0), and the stagnation-point error, per unit b";
    r.samples = static_cast<int>(body->points.size());
    r.comparisons = {{"Stagnation points x", std::format("±{:.9f}", std::abs(body->stagnationPoints[0].x)), std::format("±√3 = ±{:.9f}", std::sqrt(3.0))},
                     {"Chord", std::format("{:.6f}", forces.chord), std::format("2√3 = {:.6f}", 2.0 * std::sqrt(3.0))},
                     {"Half-height h", std::format("{:.6f}", halfHeight), std::format("{:.6f}", ovalHalfHeight())},
                     {"max |ψ| on the surface", num(psiError), "0 (dividing streamline)"}};
    r.note = std::format("The surface is traced from the stagnation points with RK4 ({} points). The half-height "
                         "is the highest traced point, so it may fall short of h by a little.",
                         count(r.samples));
    return finish(std::move(r));
}

VerificationResult halfBody() {
    const FlowModel model = modelOf(halfBodyScene());
    const std::optional<BodySurface> body = onlyBody(model, false);
    if (!body) return unable("Expected one open body.");
    if (body->stagnationPoints.size() != 1) return unable("Expected one stagnation point.");

    // ψ = V∞ y + Λ θ / 2π about the source: ±Λ/2 on the upper and lower halves of the body.
    double psiError = 0.0;
    for (const Vec2 p : body->points) {
        const double psi = p.y + std::atan2(p.y, p.x + 1.0);
        psiError = std::max(psiError, std::abs(std::abs(psi) - pi));
    }
    const Vec2 s = body->stagnationPoints.front();
    const Vec2 end = body->points.back();
    VerificationResult r;
    r.error = std::max(psiError, length(s - Vec2{-2.0, 0.0}));
    r.tolerance = 1e-6;
    r.errorLabel = "max ||ψ| − Λ/2| over the traced surface, and the stagnation-point error, per unit Λ/2πV∞";
    r.samples = static_cast<int>(body->points.size());
    r.comparisons = {{"Stagnation point", std::format("({:.9f}, {:.9f})", s.x, s.y + 0.0), "(−2, 0): Λ/2πV∞ upstream of the source"},
                     {std::format("Half-width at x = {:.3g}", end.x), std::format("{:.6f}", std::abs(end.y)),
                      std::format("{:.6f}; → π far downstream", pi - std::atan2(end.y, end.x + 1.0))},
                     {"max ||ψ| − Λ/2| on the surface", num(psiError), "0 (dividing streamline)"}};
    r.note = std::format("{} traced surface points checked against ψ = ±Λ/2.", count(r.samples));
    return finish(std::move(r));
}

VerificationResult sourceNearWall() {
    const FlowModel model = modelOf(sourceNearWallScene());
    const auto exact = [](Vec2 p) { return exactSource(2.0 * pi, {0.0, 1.0}, p) + exactSource(2.0 * pi, {0.0, -1.0}, p); };
    const GridStats g = compareGrid(model.field, [&](Vec2 p) {
        return at(p, {0.0, 1.0}) || at(p, {0.0, -1.0}) ? k_singular : value(exact(p));
    });
    VerificationResult r = gridResult(g, {velocityAt(model.field, {1.0, 0.0}, exact({1.0, 0.0})),
                                          velocityAt(model.field, {0.0, 2.0}, exact({0.0, 2.0})),
                                          {"Image elements", std::to_string(model.images.size()), "1: a source Λ = 2π at (0, −1)"}});
    if (model.images.size() != 1) r.error = inf;
    return finish(std::move(r));
}

// --- Symmetry walls ---------------------------------------------------------------------

// Largest |v · n| / max |v| at `samples` points along the wall inside a 10 x 10 box.
double wallLeak(const FlowField& field, const SymmetryWall& wall, int samples, int& counted) {
    double leak = 0.0;
    double speed = 0.0;
    for (int k = 0; k < samples; ++k) {
        const Vec2 p = wall.point + wall.direction() * (-5.0 + 10.0 * (k + 0.5) / samples);
        const Vec2 v = field.velocity(p);
        leak = std::max(leak, std::abs(dot(v, wall.normal())));
        speed = std::max(speed, length(v));
        ++counted;
    }
    return speed > 0.0 ? leak / speed : inf;
}

VerificationResult inclinedWall() {
    const Scene scene = inclinedWallScene();
    const FlowModel model = modelOf(scene);
    const SymmetryWall wall = std::get<SymmetryWall>(scene.elements.back());
    VerificationResult r;
    const double leak = wallLeak(model.field, wall, 400, r.samples);
    const double along = std::cos(15.0 * deg); // the 10° stream keeps its component along the 25° wall
    r.error = std::max(leak, std::abs(model.freeStreamSpeed - along));
    r.tolerance = k_exactTolerance;
    r.errorLabel = "max |v·n| / max |v| along the wall";
    r.comparisons = {{"max |v·n| / max |v| on the wall", num(leak), "0"},
                     {"Image elements", std::to_string(model.images.size()), "3 (source, vortex, doublet)"},
                     {"Free stream left along the wall", std::format("{:.9f}", model.freeStreamSpeed), std::format("cos 15° = {:.9f}", along)}};
    r.note = "A wall at 25° through (0.3, −0.8), with a uniform flow, a source, a vortex and a doublet on one side. "
             "400 points along the wall.";
    if (model.images.size() != 3) r.error = inf;
    return finish(std::move(r));
}

VerificationResult cornerWalls() {
    const FlowModel model = modelOf(cornerWallsScene());
    // The images of a vortex in the corner of two perpendicular walls: -Γ in the neighbouring
    // quadrants, +Γ in the opposite one.
    const Vec2 p0{1.0, 2.0};
    const auto exact = [p0](Vec2 p) {
        return exactVortex(1.0, p0, p) + exactVortex(-1.0, {-p0.x, p0.y}, p) + exactVortex(-1.0, {p0.x, -p0.y}, p) +
               exactVortex(1.0, -p0, p);
    };
    const GridStats g = compareGrid(model.field, [&](Vec2 p) {
        return at(p, p0) || at(p, {-p0.x, p0.y}) || at(p, {p0.x, -p0.y}) || at(p, -p0) ? k_singular : value(exact(p));
    });
    int counted = 0;
    const double floor = wallLeak(model.field, SymmetryWall{}, 200, counted);
    const double side = wallLeak(model.field, SymmetryWall{.angle = 90.0 * deg}, 200, counted);
    VerificationResult r = gridResult(g, {{"Image elements", std::to_string(model.images.size()), "3 vortices: −Γ, −Γ, +Γ"},
                                          {"max |v·n| / max |v| on y = 0", num(floor), "0"},
                                          {"max |v·n| / max |v| on x = 0", num(side), "0"},
                                          velocityAt(model.field, {2.0, 0.0}, exact({2.0, 0.0}))});
    r.error = std::max({r.error, floor, side});
    if (model.images.size() != 3 || !model.imagesExact) r.error = inf;
    return finish(std::move(r));
}

// Velocity of one row of sources Λ at (x0, y0 + 2hn), n over all integers, summed by hand:
// u = Λ/4h sinh 2X / D, v = Λ/4h sin 2Y / D, X = π(x − x0)/2h, Y = π(y − y0)/2h, with
// D = cosh 2X − cos 2Y = 2 (sinh²X + sin²Y), which keeps its digits next to the source.
Vec2 exactSourceRow(double strength, double h, Vec2 centre, Vec2 p) {
    const double x = pi * (p.x - centre.x) / (2.0 * h);
    const double y = pi * (p.y - centre.y) / (2.0 * h);
    const double sx = std::sinh(x);
    const double sy = std::sin(y);
    const double scale = strength / (8.0 * h) / (sx * sx + sy * sy);
    return {scale * std::sinh(2.0 * x), scale * std::sin(2.0 * y)};
}

VerificationResult channelSource() {
    const Scene scene = channelSourceScene();
    const FlowModel model = modelOf(scene);
    const double h = 2.0;
    const double strength = 2.0 * pi;
    const Vec2 own{0.0, 0.4};
    const Vec2 image{0.0, -2.4}; // across y = −1
    const auto exact = [&](Vec2 p) {
        return exactSourceRow(strength, h, own, p) + exactSourceRow(strength, h, image, p);
    };
    const GridStats g = compareGrid(model.field, [&](Vec2 p) {
        return at(p, own) || at(p, image) || at(p, image + Vec2{0.0, 2.0 * h}) ? k_singular : value(exact(p));
    });
    int counted = 0;
    const double lower = wallLeak(model.field, std::get<SymmetryWall>(scene.elements[1]), 200, counted);
    const double upper = wallLeak(model.field, std::get<SymmetryWall>(scene.elements[2]), 200, counted);
    const double far = length(model.field.velocity({30.0, 0.0}));
    const double endSpeed = strength / (2.0 * h);
    VerificationResult r = gridResult(g, {{"Speed at (30, 0)", std::format("{:.9f}", far),
                                           std::format("Λ/2h = {:.9f}", endSpeed)},
                                          {"max |v·n| / max |v| on y = −1", num(lower), "0"},
                                          {"max |v·n| / max |v| on y = 1", num(upper), "0"},
                                          velocityAt(model.field, {1.0, 0.0}, exact({1.0, 0.0}))});
    r.error = std::max({r.error, lower, upper, std::abs(far - endSpeed) / endSpeed});
    if (!model.imagesExact || model.field.rows.size() != 2) r.error = inf;
    return finish(std::move(r));
}

VerificationResult inclinedChannel() {
    const Scene scene = inclinedChannelScene();
    const FlowModel model = modelOf(scene);
    const SymmetryWall lower = std::get<SymmetryWall>(scene.elements[4]);
    const SymmetryWall upper = std::get<SymmetryWall>(scene.elements[5]);
    const Vec2 t = lower.direction();
    const Vec2 n = lower.normal();
    const double h = 2.0;
    const double phi = 25.0 * deg;
    const double stream = std::cos(15.0 * deg);

    // Every copy in cell m of the row, written out with the polar forms: the element at z + 2hm n,
    // its mirror image across the lower wall at the same distance on the other side.
    const auto cell = [&](Vec2 p, int m) {
        const Vec2 shift = n * (2.0 * h * m);
        const auto across = [&](Vec2 q) { return q - n * (2.0 * dot(q - lower.point, n)); };
        const Vec2 source{1.0, 0.0};
        const Vec2 vortex{-1.5, -0.5};
        const Vec2 doublet{0.5, 0.9};
        const double beta = 70.0 * deg;
        return exactSource(4.0, source + shift, p) + exactSource(4.0, across(source) + shift, p) +
               exactVortex(-3.0, vortex + shift, p) + exactVortex(3.0, across(vortex) + shift, p) +
               exactDoublet(0.7, beta, doublet + shift, p) +
               exactDoublet(0.7, 2.0 * phi - beta, across(doublet) + shift, p);
    };
    // The partial sums over |m| <= N approach the limit as c / (N + 1/2), with the next term of order
    // 1 / N^3, so two of them give the limit far more closely than either.
    constexpr int shortSum = 1023;
    constexpr int longSum = 2047;
    const auto seriesSum = [&](Vec2 p) {
        Vec2 total = cell(p, 0);
        Vec2 first{};
        for (int m = 1; m <= longSum; ++m) {
            total += cell(p, m) + cell(p, -m);
            if (m == shortSum) first = total;
        }
        return (total * (longSum + 0.5) - first * (shortSum + 0.5)) / static_cast<double>(longSum - shortSum);
    };

    VerificationResult r;
    double worst = 0.0;
    double scale = 0.0;
    Vec2 sampleAt;
    Vec2 sample;
    for (int j = 0; j < 8; ++j) {
        for (int i = 0; i < 16; ++i) {
            const Vec2 p = lower.point + t * (-4.0 + 8.0 * (i + 0.5) / 16.0) + n * (h * (j + 0.5) / 8.0);
            const Vec2 sum = seriesSum(p) + t * stream;
            worst = std::max(worst, length(model.field.velocity(p) - sum));
            scale = std::max(scale, length(sum));
            sampleAt = p;
            sample = sum;
            ++r.samples;
        }
    }
    const double series = worst / scale;
    const double lowerLeak = wallLeak(model.field, lower, 200, r.samples);
    const double upperLeak = wallLeak(model.field, upper, 200, r.samples);
    r.error = std::max({series, lowerLeak, upperLeak, std::abs(model.freeStreamSpeed - stream)});
    r.tolerance = 1e-7; // what is left of the series after extrapolating, not the closed form
    r.errorLabel = "max |V − V_series| / max |V| in the channel, and |v·n| / max |v| on the walls";
    r.comparisons = {{"max |v·n| / max |v| on the lower wall", num(lowerLeak), "0"},
                     {"max |v·n| / max |v| on the upper wall", num(upperLeak), "0"},
                     {"max |V − V_series| / max |V|", num(series), "0 (to the series' own accuracy)"},
                     {"Rows of images", std::to_string(model.field.rows.size()), "6 (each element and its mirror)"},
                     velocityAt(model.field, sampleAt, sample)};
    r.note = std::format("{} copies of each element summed at {} points in a channel at 25°, 2 wide, with a uniform "
                         "flow, a source, a vortex and a doublet, and 400 points along the walls.",
                         count(2 * (2 * longSum + 1)), r.samples - 400);
    if (!model.imagesExact || model.field.rows.size() != 6) r.error = inf;
    return finish(std::move(r));
}

VerificationResult wedgeCorner() {
    // ζ = z³ opens the wedge 0 < θ < 60° onto the upper half plane, where one image at the conjugate
    // point closes the flow, so F(z) = G(z³) with no sum over images at all:
    // W = (Λ / 2π) 3z² [1 / (ζ − ζ₀) + 1 / (ζ − ζ̄₀)], and for a vortex iΓ/2π and a minus sign.
    const Complex z0 = toComplex(k_wedgeElement);
    const Complex zeta0 = z0 * z0 * z0;
    const auto exactW = [zeta0](Vec2 p, Complex strength, double image) {
        const Complex z = toComplex(p);
        const Complex zeta = z * z * z;
        return strength / (2.0 * pi) * 3.0 * z * z * (1.0 / (zeta - zeta0) + image / (zeta - std::conj(zeta0)));
    };
    const auto toVelocity = [](Complex w) { return Vec2{w.real(), -w.imag()}; };
    const auto exactSourcePair = [&](Vec2 p) { return toVelocity(exactW(p, 2.0 * pi, 1.0)); };
    const auto exactVortexPair = [&](Vec2 p) { return toVelocity(exactW(p, Complex{0.0, 2.0 * pi}, -1.0)); };
    // The element and its five images: its point turned through 120° and 240°, and their mirrors.
    std::vector<Vec2> singular;
    for (const double a : {0.0, 120.0 * deg, 240.0 * deg}) {
        singular.push_back(turned(k_wedgeElement, a));
        singular.push_back(mirroredInX(turned(k_wedgeElement, a)));
    }
    const auto onCopy = [&](Vec2 p) { return std::ranges::any_of(singular, [p](Vec2 q) { return at(p, q); }); };

    const Scene withSource = wedgeSourceScene();
    Scene withVortex = withSource;
    withVortex.elements[0] = Vortex{.circulation = 2.0 * pi, .position = k_wedgeElement};
    const FlowModel sourceModel = modelOf(withSource);
    const FlowModel vortexModel = modelOf(withVortex);
    GridStats g = compareGrid(sourceModel.field, [&](Vec2 p) { return onCopy(p) ? k_singular : value(exactSourcePair(p)); });
    g += compareGrid(vortexModel.field, [&](Vec2 p) { return onCopy(p) ? k_singular : value(exactVortexPair(p)); });
    const SymmetryWall floor = std::get<SymmetryWall>(withSource.elements[1]);
    const SymmetryWall side = std::get<SymmetryWall>(withSource.elements[2]);
    int counted = 0;
    const double leak = std::max({wallLeak(sourceModel.field, floor, 200, counted), wallLeak(sourceModel.field, side, 200, counted),
                                  wallLeak(vortexModel.field, floor, 200, counted), wallLeak(vortexModel.field, side, 200, counted)});
    VerificationResult r = gridResult(g,
                                      {{"Image elements", std::to_string(sourceModel.images.size()), "5"},
                                       {"max |v·n| / max |v| on both walls", num(leak), "0"},
                                       velocityAt(sourceModel.field, {1.0, 0.0}, exactSourcePair({1.0, 0.0})),
                                       velocityAt(vortexModel.field, {1.0, 0.0}, exactVortexPair({1.0, 0.0}))},
                                      2);
    r.error = std::max(r.error, leak);
    if (sourceModel.images.size() != 5 || vortexModel.images.size() != 5 || !sourceModel.imagesExact || !vortexModel.imagesExact) {
        r.error = inf;
    }
    return finish(std::move(r));
}

VerificationResult channelVortex() {
    const Scene scene = channelVortexScene();
    const FlowModel model = modelOf(scene);
    const double h = 2.0;
    const double gamma = 2.0 * pi;
    // Images of alternating sign every h along y sum to W = iΓ / (2h sinh(πz/h)). In real form, with
    // a = πx/h, b = πy/h: u = Γ/2h cosh a sin b / D, v = −Γ/2h sinh a cos b / D, D = sinh²a + sin²b.
    const auto exact = [=](Vec2 p) {
        const double a = pi * p.x / h;
        const double b = pi * p.y / h;
        const double sa = std::sinh(a);
        const double sb = std::sin(b);
        const double d = sa * sa + sb * sb;
        return Vec2{gamma / (2.0 * h) * std::cosh(a) * sb / d, -gamma / (2.0 * h) * sa * std::cos(b) / d};
    };
    const GridStats g = compareGrid(model.field, [&](Vec2 p) {
        const bool copy = at(p, {}) || at(p, {0.0, 2.0}) || at(p, {0.0, -2.0});
        return copy ? k_singular : value(exact(p));
    });
    int counted = 0;
    const double lower = wallLeak(model.field, std::get<SymmetryWall>(scene.elements[1]), 200, counted);
    const double upper = wallLeak(model.field, std::get<SymmetryWall>(scene.elements[2]), 200, counted);
    // On the wall the speed falls off as a hyperbolic secant, far faster than a lone vortex's 1/r.
    const auto wallSpeed = [=](double x) { return gamma / (2.0 * h) / std::cosh(pi * x / h); };
    double slip = 0.0;
    for (int k = 0; k <= 40; ++k) {
        const double x = -4.0 + 0.2 * k;
        slip = std::max(slip, std::abs(model.field.velocity({x, 1.0}).x - wallSpeed(x)) / wallSpeed(0.0));
        ++counted;
    }
    VerificationResult r = gridResult(g, {{"Speed on the wall at x = 0", std::format("{:.9f}", length(model.field.velocity({0.0, 1.0}))), std::format("Γ/2h = {:.9f}", wallSpeed(0.0))},
                                          {"Speed on the wall at x = 2", std::format("{:.9f}", length(model.field.velocity({2.0, 1.0}))), std::format("Γ/2h sech π = {:.9f}", wallSpeed(2.0))},
                                          {"max |v·n| / max |v| on y = ±1", num(std::max(lower, upper)), "0"}});
    r.error = std::max({r.error, lower, upper, slip});
    if (!model.imagesExact || model.field.rows.size() != 2) r.error = inf;
    return finish(std::move(r));
}

// --- Pressure and forces ----------------------------------------------------------------

VerificationResult surfacePressure() {
    VerificationResult r;
    for (const double gamma : {0.0, 2.0 * pi}) {
        const FlowModel model = modelOf({.elements = {UniformFlow{}, Doublet{.strength = 1.0}, Vortex{.circulation = gamma}}});
        const std::optional<BodySurface> body = onlyBody(model, true);
        if (!body) return unable("Expected one closed body for each cylinder.");
        // Cp = 1 − (2 sin θ + Γ / 2πaV∞)² on the cylinder r = a = 1.
        double cpError = 0.0;
        double radius = 0.0;
        for (std::size_t k = 0; k < body->points.size(); ++k) {
            const Vec2 p = body->points[k];
            const double q = 2.0 * std::sin(std::atan2(p.y, p.x)) + gamma / (2.0 * pi);
            cpError = std::max(cpError, std::abs(body->cp[k] - (1.0 - q * q)));
            radius = std::max(radius, std::abs(length(p) - 1.0));
        }
        r.error = std::max({r.error, cpError, radius});
        r.samples += static_cast<int>(body->points.size());
        const char* name = gamma == 0.0 ? "Γ = 0" : "Γ = 2π";
        r.comparisons.push_back({std::format("{}: lowest Cp", name), std::format("{:.6f}", *std::ranges::min_element(body->cp)),
                                 gamma == 0.0 ? "−3 (|V| = 2V∞ at the top)" : "−8 (|V| = 3V∞ at the top)"});
        r.comparisons.push_back({std::format("{}: highest Cp", name), std::format("{:.6f}", *std::ranges::max_element(body->cp)),
                                 "1 (stagnation)"});
        r.comparisons.push_back({std::format("{}: max |Cp − Cp_exact|", name), num(cpError), "0"});
    }
    r.tolerance = 1e-6;
    r.errorLabel = "max |Cp − Cp_exact| and max |r − a| / a over the traced surfaces";
    r.note = std::format("{} surface points of the traced dividing streamlines, with and without circulation.", count(r.samples));
    return finish(std::move(r));
}

VerificationResult rankinePressure() {
    VerificationResult r;
    // The oval: Bernoulli with the velocity written out; the top of it is the fastest point, where
    // the source and the sink each add Λ/2π · b / (b² + h²) to V∞.
    const FlowModel ovalModel = modelOf(rankineOvalScene());
    const std::optional<BodySurface> oval = onlyBody(ovalModel, true);
    if (!oval) return unable("Expected one closed body.");
    for (std::size_t k = 0; k < oval->points.size(); ++k) {
        const Vec2 p = oval->points[k];
        const Vec2 v = Vec2{1.0, 0.0} + exactSource(2.0 * pi, {-1.0, 0.0}, p) + exactSource(-2.0 * pi, {1.0, 0.0}, p);
        r.error = std::max(r.error, std::abs(oval->cp[k] - (1.0 - lengthSquared(v))));
        ++r.samples;
    }
    const double h = ovalHalfHeight();
    const double fastest = 1.0 + 2.0 / (1.0 + h * h);
    const double ovalLowest = *std::ranges::min_element(oval->cp);
    const double ovalExact = 1.0 - fastest * fastest;
    r.error = std::max(r.error, std::abs(ovalLowest - ovalExact));

    // The half-body: on its surface r = b (π − θ) / sin θ about the source (b = Λ/2πV∞ = 1), so Cp
    // depends on θ alone: Cp = −[sin²θ / (π − θ)² + 2 sin θ cos θ / (π − θ)].
    const auto cpAt = [](double theta) {
        const double q = std::sin(theta) / (pi - theta);
        return -(q * q + 2.0 * q * std::cos(theta));
    };
    const FlowModel halfModel = modelOf(halfBodyScene());
    const std::optional<BodySurface> half = onlyBody(halfModel, false);
    if (!half) return unable("Expected one open body.");
    for (std::size_t k = 0; k < half->points.size(); ++k) {
        const double theta = std::abs(std::atan2(half->points[k].y, half->points[k].x + 1.0));
        if (pi - theta < 1e-3) continue; // 0 / 0 at the stagnation point itself
        r.error = std::max(r.error, std::abs(half->cp[k] - cpAt(theta)));
        ++r.samples;
    }
    double halfExact = 1.0;
    for (int k = 1; k < 20000; ++k) halfExact = std::min(halfExact, cpAt(pi * k / 20000.0));
    const double halfLowest = *std::ranges::min_element(half->cp);
    r.error = std::max(r.error, std::abs(halfLowest - halfExact));

    r.tolerance = 1e-5;
    r.errorLabel = "max |Cp − Cp_exact| over the traced surfaces, and the error of the lowest Cp";
    r.comparisons = {{"Oval: lowest Cp, at the top", std::format("{:.6f}", ovalLowest), std::format("1 − (1 + 2b²/(b² + h²))² = {:.6f}", ovalExact)},
                     {"Half-body: lowest Cp", std::format("{:.6f}", halfLowest), std::format("{:.6f}", halfExact)},
                     {"Half-body: fastest speed", std::format("{:.4f} V∞", std::sqrt(1.0 - halfLowest)), "1.26 V∞ (textbook)"}};
    r.note = std::format("{} surface points. The half-body's formula depends only on the angle seen from the source, so "
                         "it tests where the surface was traced as well as the pressure.",
                         count(r.samples));
    return finish(std::move(r));
}

// F_x − i F_y = (iρ/2) ∮ W² dz counter-clockwise around a circle, with ρ = 1 (trapezoidal rule,
// which converges geometrically on a circle clear of every singular point).
Complex blasiusForce(const FlowField& field, Vec2 centre, double radius) {
    constexpr int n = 4096;
    Complex sum{};
    for (int k = 0; k < n; ++k) {
        const Complex offset = std::polar(radius, 2.0 * pi * k / n);
        const Complex w = field.complexVelocity(centre + Vec2{offset.real(), offset.imag()});
        sum += w * w * Complex{0.0, 1.0} * offset;
    }
    return Complex{0.0, 0.5} * sum * (2.0 * pi / n);
}

VerificationResult blasius() {
    struct Case {
        const char* name;
        Scene scene;
        Vec2 centre;
        double radius;
        double speed;
        double alpha;
        double strength;    // total source strength inside the circle
        double circulation; // total clockwise circulation inside the circle
    };
    const Case cases[] = {{"Lifting cylinder at 20°", liftScene(), {0.5, -0.3}, 2.0, 2.0, 20.0 * deg, 0.0, 2.0 * pi},
                          {"Rankine oval", rankineOvalScene(), {}, 3.0, 1.0, 0.0, 0.0, 0.0},
                          {"Half-body", halfBodyScene(), {-1.0, 0.0}, 1.5, 1.0, 0.0, 2.0 * pi, 0.0},
                          {"Every element", mixedScene(), {}, 3.0, 1.0, 15.0 * deg, 0.7, 3.0}};
    VerificationResult r;
    for (const Case& c : cases) {
        const FlowField field = modelOf(c.scene).field;
        const Complex program = blasiusForce(field, c.centre, c.radius);
        // Only the 1/z term of W² has a residue: F_x − i F_y = −ρ W∞ (ΣΛ + iΣΓ).
        const Complex exact = -std::polar(c.speed, -c.alpha) * Complex{c.strength, c.circulation};
        r.error = std::max(r.error, std::abs(program - exact) / std::max(std::abs(exact), 1.0));
        r.samples += 4096;
        const auto force = [](Complex f) {
            const auto zero = [](double x) { return std::abs(x) < 1e-11 ? 0.0 : x; };
            return std::format("({}, {})", num(zero(f.real())), num(zero(-f.imag())));
        };
        r.comparisons.push_back({std::format("{}: (F_x, F_y) / ρ", c.name), force(program), force(exact)});
    }
    r.tolerance = 1e-10;
    r.errorLabel = "max |F − F_exact| / max(|F_exact|, 1), F from ∮ W² dz on a circle around the elements";
    r.note = "No surface is traced: the force comes from the flow on a circle well away from the body. A net source feels "
             "a force −ρV∞Λ along the stream (Lagally), and circulation the Kutta–Joukowski lift.";
    return finish(std::move(r));
}

VerificationResult sweepForces() {
    const Scene scene = liftingCylinderScene();
    const ParameterRef circulation{.element = 2, .parameter = 0};
    const std::vector<double> values = sweepValues(-3.0 * pi, 3.0 * pi, 7);
    VerificationResult r;
    double liftError = 0.0;
    double dragError = 0.0;
    double stagnationError = 0.0;
    for (const double gamma : values) {
        const std::optional<SweepSample> sample = sampleSweep(scene, circulation, gamma, k_view);
        if (!sample) return unable("The sweep refused a value of Γ.");
        const auto closed = std::ranges::find_if(sample->bodies, &SweepBody::closed);
        if (closed == sample->bodies.end()) return unable(std::format("No closed body at Γ = {}.", num(gamma)));
        if (sample->stagnationPoints.size() != 2) return unable(std::format("{} stagnation points at Γ = {}, expected 2.", sample->stagnationPoints.size(), num(gamma)));
        const double exactLift = 2.0 * gamma; // 2Γ/V∞
        const double scale = std::max(std::abs(exactLift), 1.0);
        liftError = std::max({liftError, std::abs(closed->lift - exactLift) / scale, std::abs(closed->exactLift - exactLift) / scale});
        dragError = std::max(dragError, std::abs(closed->drag) / closed->chord);
        for (const Vec2 p : sample->stagnationPoints) {
            // On the circle, at sin θ = −Γ / 4πaV∞.
            stagnationError = std::max({stagnationError, std::abs(length(p) - 1.0), std::abs(p.y + gamma / (4.0 * pi))});
        }
        r.samples += 3;
        r.comparisons.push_back({std::format("Γ = {:.4f}: L′/q∞", gamma), std::format("{:.6f}", closed->lift), std::format("{:.6f}", exactLift)});
    }
    r.error = std::max({liftError, dragError, stagnationError});
    r.tolerance = 1e-4;
    r.errorLabel = "max lift and drag errors, and the stagnation-point error, over the sweep";
    r.comparisons.push_back({"Largest |D′/q∞| / c", num(dragError), "0"});
    r.comparisons.push_back({"Largest stagnation-point error", num(stagnationError), "0"});
    r.note = "The numbers the sweep exports, for Γ from −3π to 3π on a cylinder a = 1 in V∞ = 1. Lift is linear in Γ, "
             "and the stagnation points slide around the circle.";
    return finish(std::move(r));
}

VerificationResult dAlembert() {
    struct Case {
        const char* name;
        Scene scene;
    };
    const Case cases[] = {{"Cylinder", cylinderScene()}, {"Lifting cylinder, Γ = 2π", liftingCylinderScene()},
                          {"Rankine oval", rankineOvalScene()}};
    VerificationResult r;
    for (const Case& c : cases) {
        const FlowModel model = modelOf(c.scene);
        const std::optional<BodySurface> body = onlyBody(model, true);
        if (!body) return unable(std::format("Expected one closed body: {}.", c.name));
        const BodyForces forces = bodyForces(*body, model);
        r.error = std::max(r.error, std::abs(forces.drag) / forces.chord);
        r.samples += static_cast<int>(body->points.size());
        r.comparisons.push_back({std::format("{}: D′/q∞", c.name), num(forces.drag), "0"});
    }
    r.tolerance = 1e-5;
    r.errorLabel = "max |D′/q∞| / c, the drag from integrating −Cp n around the surface";
    r.note = "The trapezoidal rule over the traced surface; its error, not the flow, sets how close to 0 the drag comes.";
    return finish(std::move(r));
}

VerificationResult kuttaJoukowski() {
    struct Case {
        const char* name;
        Scene scene;
        double gamma;
        double speed;
    };
    const Case cases[] = {
        {"V∞ = 2 at 20°, Γ = 2π", liftScene(), 2.0 * pi, 2.0},
        {"V∞ = 1.5, Γ = −π (downforce)",
         {.elements = {UniformFlow{.speed = 1.5}, Doublet{.strength = 1.5}, Vortex{.circulation = -pi}}},
         -pi,
         1.5},
        {"V∞ = 1, Γ = 6π (stagnation point off the body)", {.elements = {UniformFlow{}, Doublet{.strength = 1.0}, Vortex{.circulation = 6.0 * pi}}}, 6.0 * pi, 1.0},
    };
    VerificationResult r;
    for (const Case& c : cases) {
        const FlowModel model = modelOf(c.scene);
        const std::vector<BodySurface> bodies = findBodySurfaces(model, k_view);
        const auto closed = std::ranges::find_if(bodies, &BodySurface::closed);
        if (closed == bodies.end()) return unable(std::format("No closed body found: {}.", c.name));
        const BodyForces forces = bodyForces(*closed, model);
        const double exact = 2.0 * c.gamma / c.speed; // L′ = ρ V∞ Γ, so L′ / q∞ = 2Γ / V∞
        r.error = std::max(r.error, std::abs(forces.lift - exact) / std::abs(exact));
        r.samples += static_cast<int>(closed->points.size());
        r.comparisons.push_back({std::format("{}: L′/q∞", c.name), std::format("{:.6f}", forces.lift), std::format("2Γ/V∞ = {:.6f}", exact)});
    }
    r.tolerance = 1e-4;
    r.errorLabel = "max |L′ − L′_exact| / |L′_exact|, the lift from integrating −Cp n around the surface";
    r.note = "With Γ > 4πaV∞ the body found is the closed dividing streamline around the cylinder, which carries "
             "the same lift. The trapezoidal rule over the traced surface sets the tolerance.";
    return finish(std::move(r));
}

// --- Streamlines and equipotentials -----------------------------------------------------

// Lines over the default view spaced as in the plot, with arrows.
StreamlineSettings plotSettings(double arrowSpacing = 0.7) {
    StreamlineSettings settings;
    settings.bounds = k_view.expanded(0.05);
    settings.separation = k_view.size().y / PlotSettings{}.streamlineDensity;
    settings.singularRadius = 0.02;
    settings.arrowSpacing = arrowSpacing;
    return settings;
}

VerificationResult uniformLines() {
    VerificationResult r;
    double crossing = 0.0; // |sin| of the angle between a step and the stream
    for (const double alpha : {0.0, 45.0 * deg}) {
        const FlowField field = modelOf({.elements = {UniformFlow{.speed = 1.0, .angle = alpha}}}).field;
        const Vec2 stream = exactUniform(1.0, alpha);
        const StreamlineSet set = computeStreamlines(field, plotSettings());
        bool downstream = !set.lines.empty();
        for (const auto& line : set.lines) {
            for (std::size_t k = 0; k + 1 < line.size(); ++k) {
                const Vec2 d = line[k + 1] - line[k];
                crossing = std::max(crossing, std::abs(cross(d, stream)) / length(d));
                downstream = downstream && dot(d, stream) > 0.0;
                ++r.samples;
            }
        }
        double arrows = 0.0;
        for (const Arrow& a : set.arrows) arrows = std::max(arrows, length(a.direction - stream));
        r.error = std::max(r.error, arrows);
        if (!downstream || set.arrows.empty()) r.error = inf;
        r.comparisons.push_back({std::format("α = {:.0f}°: {} lines, steps run", alpha / deg, set.lines.size()),
                                 downstream ? "downstream" : "upstream", "downstream"});
        r.comparisons.push_back({std::format("α = {:.0f}°: largest arrow error", alpha / deg), num(arrows), "0"});
    }
    r.error = std::max(r.error, crossing);
    r.comparisons.push_back({"Largest angle between a line and the stream", std::format("{}°", num(std::asin(std::min(crossing, 1.0)) / deg)), "0°"});
    r.tolerance = k_exactTolerance;
    r.errorLabel = "max |sin| of the angle between any step and the stream, and max arrow error";
    r.note = std::format("{} steps of the lines the plot draws, at α = 0° and 45°.", count(r.samples));
    return finish(std::move(r));
}

VerificationResult radialLines() {
    const Vec2 centre{0.3, -0.2};
    VerificationResult r;
    double offRay = 0.0; // largest distance from the ray through the line's far end
    for (const double strength : {2.0 * pi, -2.0 * pi}) {
        const FlowField field = modelOf({.elements = {SourceSink{.strength = strength, .position = centre}}}).field;
        const double outward = strength > 0.0 ? 1.0 : -1.0;
        const StreamlineSet set = computeStreamlines(field, plotSettings());
        bool direction = set.lines.size() >= 8;
        for (const auto& line : set.lines) {
            const Vec2 far = length(line.front() - centre) > length(line.back() - centre) ? line.front() : line.back();
            const Vec2 ray = (far - centre) / length(far - centre);
            for (std::size_t k = 0; k < line.size(); ++k) {
                offRay = std::max(offRay, std::abs(cross(line[k] - centre, ray)));
                if (k > 0) direction = direction && outward * (length(line[k] - centre) - length(line[k - 1] - centre)) > 0.0;
                ++r.samples;
            }
        }
        for (const Arrow& a : set.arrows) {
            const Vec2 radial = (a.position - centre) / length(a.position - centre);
            r.error = std::max(r.error, length(a.direction - radial * outward));
        }
        if (!direction || set.arrows.empty()) r.error = inf;
        r.comparisons.push_back({std::format("{}: {} lines run", strength > 0.0 ? "Source" : "Sink", set.lines.size()),
                                 direction ? (strength > 0.0 ? "outwards" : "inwards") : "the wrong way",
                                 strength > 0.0 ? "outwards" : "inwards"});
    }
    r.error = std::max(r.error, offRay);
    r.comparisons.push_back({"Largest distance from a straight ray", num(offRay), "0"});
    r.tolerance = 1e-9;
    r.errorLabel = "max distance of any point from its ray, and max arrow error";
    r.note = std::format("{} points of the lines the plot draws, for Λ = ±2π. RK4 keeps a straight line straight, so only "
                         "rounding and the direction at the seed are left.",
                         count(r.samples));
    return finish(std::move(r));
}

VerificationResult vortexCircles() {
    const FlowField field = modelOf(vortexScene()).field;
    const FlowField reversed = modelOf({.elements = {Vortex{.circulation = -2.0 * pi}}}).field;
    StreamlineSettings settings;
    settings.bounds = {{-2.0, -2.0}, {2.0, 2.0}};
    settings.separation = 0.3;
    const StreamlineSet set = computeStreamlines(field, settings);
    const StreamlineSet reversedSet = computeStreamlines(reversed, settings);
    const auto turning = [](const StreamlineSet& lines, double sign) {
        return !lines.arrows.empty() && std::ranges::all_of(lines.arrows, [sign](const Arrow& a) {
            return sign * cross(a.position, a.direction) > 0.0;
        });
    };
    const bool clockwise = turning(set, -1.0);
    const bool anticlockwise = turning(reversedSet, 1.0);
    VerificationResult r;
    int closed = 0;
    for (const auto& line : set.lines) {
        const double radius = length(line.front());
        for (const Vec2 p : line) r.error = std::max(r.error, std::abs(length(p) - radius) / radius);
        r.samples += static_cast<int>(line.size());
        if (line.front() == line.back() && line.size() > 10) ++closed;
    }
    r.tolerance = 1e-5;
    r.errorLabel = "max |r − r₀| / r₀ along each traced streamline";
    r.comparisons = {{"Streamlines traced", std::to_string(set.lines.size()), "—"},
                     {"Closed on themselves", std::to_string(closed), "every complete circle"},
                     {"Largest radius drift", num(r.error), "0 (circles r = const)"},
                     {"Γ = 2π: every arrow turns", clockwise ? "clockwise" : "the wrong way", "clockwise"},
                     {"Γ = −2π: every arrow turns", anticlockwise ? "counter-clockwise" : "the wrong way", "counter-clockwise"}};
    r.note = "RK4 in arc-length steps; its truncation error over one loop sets the tolerance.";
    if (closed < 3 || !clockwise || !anticlockwise) r.error = inf;
    return finish(std::move(r));
}

// The largest change of `psi` along any line that stays `clearance` away from the origin.
double psiDrift(const StreamlineSet& set, const std::function<double(Vec2)>& psi, double clearance, int& samples, int& lines) {
    double drift = 0.0;
    for (const auto& line : set.lines) {
        if (!std::ranges::all_of(line, [clearance](Vec2 p) { return length(p) > clearance; })) continue;
        ++lines;
        const double start = psi(line.front());
        for (const Vec2 p : line) drift = std::max(drift, std::abs(psi(p) - start));
        samples += static_cast<int>(line.size());
    }
    return drift;
}

VerificationResult streamFunction() {
    const double gamma = 2.0 * pi;
    const StreamlineSettings settings = plotSettings(0.0);
    const auto cylinderStream = [gamma](Vec2 p) { return cylinderPsi(1.0, 1.0, gamma, p); };
    const auto field = [](double circulation) {
        return modelOf({.elements = {UniformFlow{}, Doublet{.strength = 1.0}, Vortex{.circulation = circulation}}}).field;
    };
    VerificationResult r;
    int lines = 0;
    const double cylinderDrift = psiDrift(computeStreamlines(field(gamma), settings), cylinderStream, 0.5, r.samples, lines);

    // ψ = V r² sin 2θ = 2V xy: the streamlines of a corner are hyperbolas xy = const.
    StreamlineSettings cornerSettings = settings;
    cornerSettings.bounds = {{0.0, 0.0}, {4.0, 2.5}};
    const double cornerDrift = psiDrift(computeStreamlines(modelOf(cornerScene()).field, cornerSettings),
                                        [](Vec2 p) { return 2.0 * p.x * p.y; }, 0.0, r.samples, lines);

    // Lines kept from frame to frame during a sweep are still streamlines of the final flow.
    StreamlineSet kept = computeStreamlines(field(0.9 * gamma), settings);
    for (int k = 1; k <= 20; ++k) kept = computeStreamlines(field((0.9 + 0.005 * k) * gamma), settings, kept.seeds);
    const double keptDrift = psiDrift(kept, cylinderStream, 0.5, r.samples, lines);

    r.error = std::max({cylinderDrift, cornerDrift, keptDrift}) / settings.separation;
    r.tolerance = 1e-3;
    r.errorLabel = "max change of ψ along a line, in units of the spacing Δψ ≈ V∞ · separation";
    r.comparisons = {{"Lifting cylinder: largest change of ψ", num(cylinderDrift), "0"},
                     {"Corner: largest change of xy along a line", num(0.5 * cornerDrift), "0 (hyperbolas)"},
                     {"Lines kept through a sweep: largest change of ψ", num(keptDrift), "0"},
                     {"Lines checked", std::to_string(lines), "—"}};
    r.note = "ψ is written out in polar form, independently of the velocity that the lines are traced along. Lines "
             "passing within 0.5 of the cylinder's centre are left out.";
    if (lines < 20) r.error = inf;
    return finish(std::move(r));
}

VerificationResult evenSpacing() {
    VerificationResult r;
    // A uniform flow: neighbouring lines exactly one separation apart.
    const Vec2 normal{-std::sin(30.0 * deg), std::cos(30.0 * deg)};
    const StreamlineSettings settings = plotSettings();
    const double separation = settings.separation;
    const StreamlineSet parallel =
        computeStreamlines(modelOf({.elements = {UniformFlow{.speed = 1.0, .angle = 30.0 * deg}}}).field, settings);
    std::vector<double> offsets;
    for (const auto& line : parallel.lines) offsets.push_back(dot(line.front(), normal));
    std::ranges::sort(offsets);
    double spacing = 0.0;
    for (std::size_t k = 0; k + 1 < offsets.size(); ++k) {
        spacing = std::max(spacing, std::abs(offsets[k + 1] - offsets[k] - separation) / separation);
        ++r.samples;
    }

    // Around a cylinder: no two lines closer than half a separation (where a line stops), and no
    // point of the plot further from a line than a seed would need to fit one.
    const StreamlineSet curved = computeStreamlines(modelOf(liftingCylinderScene()).field, settings);
    double closest = inf;
    for (std::size_t a = 0; a < curved.lines.size(); ++a) {
        for (std::size_t b = a + 1; b < curved.lines.size(); ++b) {
            for (const Vec2 p : curved.lines[a]) {
                for (const Vec2 q : curved.lines[b]) closest = std::min(closest, lengthSquared(p - q));
            }
        }
    }
    closest = std::sqrt(closest);
    double widest = 0.0;
    for (int j = 0; j < 24; ++j) {
        for (int i = 0; i < 40; ++i) {
            const Vec2 p{k_view.min.x + k_view.size().x * (i + 0.5) / 40.0, k_view.min.y + k_view.size().y * (j + 0.5) / 24.0};
            double nearest = inf;
            for (const auto& line : curved.lines) {
                for (const Vec2 q : line) nearest = std::min(nearest, lengthSquared(p - q));
            }
            widest = std::max(widest, std::sqrt(nearest));
            ++r.samples;
        }
    }
    r.error = spacing;
    r.tolerance = 1e-9;
    r.errorLabel = "max |gap − d| / d in a uniform flow (lines closer than d/2 or further than d apart around a cylinder fail outright)";
    r.comparisons = {{"Uniform flow: spacing", std::format("{:.6f}", separation * (1.0 + spacing)), std::format("d = {:.6f}", separation)},
                     {"Cylinder: closest two lines", std::format("{:.3f} d", closest / separation), "at least 0.5 d"},
                     {"Cylinder: furthest point from a line", std::format("{:.3f} d", widest / separation), "at most 1 d"}};
    r.note = std::format("{} lines in the uniform flow and {} around the lifting cylinder, seeded as the plot does "
                         "(Jobard and Lefer), with d the streamline separation.",
                         parallel.lines.size(), curved.lines.size());
    if (closest < 0.5 * separation || widest > separation) r.error = inf;
    return finish(std::move(r));
}

VerificationResult arrows() {
    // On a curved line: along the flow where the arrow stands.
    const FlowField field = modelOf(liftingCylinderScene()).field;
    const StreamlineSettings settings = plotSettings();
    const StreamlineSet curved = computeStreamlines(field, settings);
    double angle = 0.0;
    VerificationResult r;
    for (const Arrow& a : curved.arrows) {
        if (length(a.position) < 0.5) continue;
        const Vec2 v = field.velocity(a.position);
        const double along = dot(a.direction, v) / length(v);
        if (along <= 0.0) r.error = inf;
        angle = std::max(angle, std::abs(cross(a.direction, v)) / length(v));
        ++r.samples;
    }
    // On straight lines: one every arrowSpacing along each.
    const StreamlineSet straight = computeStreamlines(modelOf({.elements = {UniformFlow{}}}).field, settings);
    double spacing = 0.0;
    std::vector<Arrow> sorted = straight.arrows;
    std::ranges::sort(sorted, [](const Arrow& a, const Arrow& b) {
        return a.position.y != b.position.y ? a.position.y < b.position.y : a.position.x < b.position.x;
    });
    for (std::size_t k = 0; k + 1 < sorted.size(); ++k) {
        if (std::abs(sorted[k + 1].position.y - sorted[k].position.y) > 1e-9) continue;
        spacing = std::max(spacing, std::abs(sorted[k + 1].position.x - sorted[k].position.x - settings.arrowSpacing) / settings.arrowSpacing);
        ++r.samples;
    }
    r.error = std::max({r.error, angle, spacing});
    r.tolerance = 0.05;
    r.errorLabel = "max |sin| of the angle between an arrow and the velocity at its foot, and the arrow spacing error";
    r.comparisons = {{"Largest angle from the flow", std::format("{:.3f}°", std::asin(std::min(angle, 1.0)) / deg), "0°, to the chord of a step"},
                     {"Arrows pointing upstream", std::isinf(r.error) ? "some" : "none", "none"},
                     {"Largest spacing error on straight lines", num(spacing), "0"}};
    r.note = "An arrow lies along a straight step of the traced line, so on a curved line it can differ from the local "
             "flow by half the angle the line turns in a step. The tolerance is that angle for a step of d/6 on a line "
             "of radius 0.35, about 3°. Arrows within 0.5 of the centre are left out.";
    return finish(std::move(r));
}

VerificationResult equipotentials() {
    const Scene scene = equipotentialScene();
    const FlowField field = modelOf(scene).field;
    StreamlineSettings settings;
    settings.bounds = {{-3.0, -3.0}, {3.0, 3.0}};
    settings.separation = 0.25;
    settings.arrowSpacing = 0.0;
    settings.orthogonal = true;
    const StreamlineSet set = computeStreamlines(field, settings);

    // Away from the stagnation points on the cylinder, where the direction field turns fastest.
    double angle = 0.0; // |cos| of the angle between a step and the velocity
    double drift = 0.0; // of φ along a line, in units of the spacing Δφ ≈ V∞ · separation
    int lines = 0;
    VerificationResult r;
    for (const auto& line : set.lines) {
        if (!std::ranges::all_of(line, [](Vec2 p) { return length(p) > 1.2; })) continue;
        ++lines;
        const double phi0 = field.complexPotential(line.front()).real();
        for (std::size_t i = 0; i + 1 < line.size(); ++i) {
            const Vec2 d = line[i + 1] - line[i];
            const Vec2 v = field.velocity((line[i] + line[i + 1]) * 0.5);
            if (length(d) <= 0.0) continue;
            angle = std::max(angle, std::abs(dot(d / length(d), v / length(v))));
            drift = std::max(drift, std::abs(field.complexPotential(line[i + 1]).real() - phi0) / settings.separation);
            ++r.samples;
        }
    }
    r.error = std::max(angle, drift);
    r.tolerance = 1e-3;
    r.errorLabel = "max |cos| of the crossing angle, and max φ drift along a line in units of Δφ";
    r.comparisons = {{"Equipotential lines checked", std::to_string(lines), "—"},
                     {"Largest departure from 90°", std::format("{:.4f}°", std::asin(std::min(angle, 1.0)) / deg), "0°"},
                     {"Largest change of φ along a line", std::format("{} Δφ", num(drift)), "0"}};
    r.note = "Lines of constant φ around a cylinder at 20°, traced as curves normal to the velocity.";
    if (lines < 10) r.error = inf;
    return finish(std::move(r));
}

// --- Particles and dye ------------------------------------------------------------------

constexpr double k_plotStep = 8.0 / 300.0;   // the plot's largest particle step in the default view
constexpr double k_frame = 1.0 / 60.0;

VerificationResult particles() {
    VerificationResult r;
    // A vortex Γ = 2π: circles at the angular speed Γ / 2πr² = 1 / r², clockwise.
    const FlowField vortexField = modelOf(vortexScene()).field;
    ParticleSettings settings;
    settings.bounds = {{-3.0, -3.0}, {3.0, 3.0}};
    settings.maxAge = 1e9;
    settings.maxStepLength = k_plotStep;
    ParticleSystem orbiting(1000, settings);
    const auto inRing = [](Vec2 p) { return length(p) > 0.5 && length(p) < 2.9; };
    const auto vortexVelocity = [&](Vec2 p) { return vortexField.velocity(p); };
    orbiting.respawnAll(inRing);
    const std::vector<Particle> start(orbiting.particles().begin(), orbiting.particles().end());
    constexpr int steps = 360;
    const double elapsed = steps * k_frame;
    for (int k = 0; k < steps; ++k) orbiting.step(k_frame, vortexVelocity, inRing);
    double orbit = 0.0;
    const std::span<const Particle> moved = orbiting.particles();
    for (std::size_t k = 0; k < moved.size(); ++k) {
        const auto [radius, theta] = polarAbout(start[k].pos, {});
        const double later = theta - elapsed / (radius * radius);
        const Vec2 exact{radius * std::cos(later), radius * std::sin(later)};
        orbit = std::max(orbit, length(moved[k].pos - exact) / radius);
        ++r.samples;
    }

    // A cylinder: each particle stays on its streamline, whatever the speed along it. Those that
    // left the box are back at age 0 and do not count.
    const FlowField cylinderField = modelOf(cylinderScene()).field;
    settings.bounds = {{-4.0, -2.5}, {4.0, 2.5}};
    ParticleSystem streaming(1000, settings);
    const auto outside = [](Vec2 p) { return length(p) > 1.05; };
    const auto cylinderVelocity = [&](Vec2 p) { return cylinderField.velocity(p); };
    streaming.respawnAll(outside);
    const std::vector<Particle> first(streaming.particles().begin(), streaming.particles().end());
    for (int k = 0; k < steps; ++k) streaming.step(k_frame, cylinderVelocity, outside);
    double psi = 0.0;
    int followed = 0;
    const std::span<const Particle> last = streaming.particles();
    for (std::size_t k = 0; k < last.size(); ++k) {
        if (last[k].age < elapsed) continue;
        psi = std::max(psi, std::abs(cylinderPsi(1.0, 1.0, 0.0, last[k].pos) - cylinderPsi(1.0, 1.0, 0.0, first[k].pos)));
        ++followed;
        ++r.samples;
    }
    r.error = std::max(orbit, psi);
    r.tolerance = 5e-3;
    r.errorLabel = "max position error per unit radius after 6 s around a vortex, and max change of ψ past a cylinder";
    r.comparisons = {{"Vortex: largest error, relative to r", num(orbit), "0"},
                     {"Cylinder: largest change of ψ", num(psi), "0"},
                     {"Particles followed past the cylinder", std::to_string(followed), "—"}};
    r.note = "Midpoint RK2 with the plot's limits on the step: the phase error is about (ωh)²/6 per radian turned, which "
             "comes to 0.4% for a particle at r = 0.5 over these 6 s. That sets the tolerance.";
    if (followed < 100) r.error = inf;
    return finish(std::move(r));
}

VerificationResult dyeStreaks() {
    VerificationResult r;
    DyeSettings settings;
    settings.bounds = k_view.expanded(0.25);
    settings.maxAge = 15.0;
    settings.maxStepLength = k_plotStep;

    // A uniform flow: every point at V∞ × its age from the emitter, a release interval apart, however
    // unevenly the frames fall: a frame is rarely a whole number of release intervals long.
    const double speed = 1.5;
    const Vec2 stream = exactUniform(speed, 30.0 * deg);
    const FlowField uniformField = modelOf({.elements = {UniformFlow{.speed = speed, .angle = 30.0 * deg}}}).field;
    const DyeEmitter emitter{.position = {-3.0, -1.5}};
    DyeSystem straight;
    straight.settings() = settings;
    const auto always = [](Vec2) { return true; };
    const auto uniformVelocity = [&](Vec2 p) { return uniformField.velocity(p); };
    const double frames[] = {1.0 / 60.0, 1.0 / 37.0, 1.0 / 20.0};
    for (int k = 0; k < 120; ++k) straight.step(frames[k % 3], std::span(&emitter, 1), uniformVelocity, always);
    if (straight.streaks().size() != 1) return unable("Expected one streak.");
    double position = 0.0;
    double gap = 0.0;
    const std::deque<DyePoint>& points = straight.streaks().front().points;
    for (std::size_t k = 0; k < points.size(); ++k) {
        position = std::max(position, length(points[k].pos - (emitter.position + stream * points[k].age)));
        if (k > 0) gap = std::max(gap, std::abs(length(points[k].pos - points[k - 1].pos) - speed * settings.releaseInterval));
        ++r.samples;
    }

    // A lifting cylinder: in a steady flow a streakline is the streamline through its emitter.
    const Scene scene = dyeScene();
    const FlowField cylinderField = modelOf(scene).field;
    std::vector<DyeEmitter> emitters;
    for (const Vec2 p : emitterPositions(scene.rakes.front())) emitters.push_back({.position = p});
    DyeSystem curved;
    curved.settings() = settings;
    const auto velocity = [&](Vec2 p) { return cylinderField.velocity(p); };
    const auto valid = [&](Vec2 p) { return cylinderField.inDomain(p) && !cylinderField.nearSingularity(p, 0.03); };
    for (int k = 0; k < 480; ++k) curved.step(k_frame, emitters, velocity, valid);
    double psi = 0.0;
    bool past = false; // some dye got past the cylinder
    for (std::size_t i = 0; i < curved.streaks().size() && i < emitters.size(); ++i) {
        const double start = cylinderPsi(1.0, 1.0, 2.0 * pi, emitters[i].position);
        for (const DyePoint& p : curved.streaks()[i].points) {
            if (!p.alive) continue;
            psi = std::max(psi, std::abs(cylinderPsi(1.0, 1.0, 2.0 * pi, p.pos) - start));
            past = past || p.pos.x > 0.0;
            ++r.samples;
        }
    }
    r.error = std::max({position, gap, psi});
    r.tolerance = 1e-3;
    r.errorLabel = "max position and gap errors in a uniform flow, and max change of ψ along the streaks past a cylinder";
    r.comparisons = {{"Uniform flow: position error", num(position), "0"},
                     {"Uniform flow: spacing of the dye", std::format("{:.6f}", length(points[1].pos - points[0].pos)),
                      std::format("V∞ Δt = {:.6f}", speed * settings.releaseInterval)},
                     {"Cylinder: largest change of ψ along a streak", num(psi), "0"}};
    r.note = "Dye moves by midpoint RK2 with the plot's step; its second-order error sets the tolerance. Because dye is "
             "released at a steady rate, its spacing shows the speed.";
    if (!past) r.error = inf;
    return finish(std::move(r));
}


// --- Panel methods ----------------------------------------------------------------------

// The exact side for an ellipse with semi-axes a > b, in the body's own frame and in elliptic
// coordinates z = c cosh(ξ + iη), c² = a² − b², the surface being ξ = ξ₀ with tanh ξ₀ = b/a.
struct EllipseFrame {
    Vec2 centre;
    double angle = 0.0; // of the a axis, counter-clockwise from +x
    double a = 1.0;
    double b = 1.0;
};

EllipseFrame frameOf(const PanelBody& body) {
    return {.centre = body.position, .angle = body.angle, .a = body.semiAxisA, .b = body.semiAxisB};
}

Vec2 toBodyFrame(const EllipseFrame& e, Vec2 p) { return turned(p - e.centre, -e.angle); }

// Eccentric anomaly η of a point (x = a cos η, y = b sin η for a point on the surface; the control
// points lie on the chords, a little inside, at the same η as the middle of their arc).
double eccentricAnomaly(const EllipseFrame& e, Vec2 p) {
    const Vec2 q = toBodyFrame(e, p);
    return std::atan2(q.y / e.b, q.x / e.a);
}

// Surface speed, stream V∞ at α to the a axis, circulation Γ (clockwise > 0):
// |V| = |2V∞ sin(η − α) + Γ / π(a + b)| · ½(a + b) / √(a² sin²η + b² cos²η). For a = b it is the cylinder's.
double ellipseSurfaceSpeed(const EllipseFrame& e, double speed, double alpha, double gamma, double eta) {
    const double s = std::sin(eta);
    const double c = std::cos(eta);
    return std::abs(2.0 * speed * std::sin(eta - (alpha - e.angle)) + gamma / (pi * (e.a + e.b))) * 0.5 * (e.a + e.b) /
           std::sqrt(e.a * e.a * s * s + e.b * e.b * c * c);
}

// Velocity outside the ellipse (a > b), no circulation: F = V∞ (a + b) cosh(w − ξ₀ − iα) with z = c cosh w,
// so W = V∞ (a + b) sinh(w − ξ₀ − iα) / (c sinh w). α is the stream direction in the plot.
Vec2 exactEllipse(const EllipseFrame& e, double speed, double alpha, Vec2 p) {
    const Vec2 q = toBodyFrame(e, p);
    const double c = std::sqrt(e.a * e.a - e.b * e.b);
    const double xi0 = std::atanh(e.b / e.a);
    const std::complex<double> w = std::acosh(std::complex<double>(q.x, q.y) / c);
    const std::complex<double> big =
        speed * (e.a + e.b) * std::sinh(w - xi0 - std::complex<double>(0.0, alpha - e.angle)) / (c * std::sinh(w));
    return turned(Vec2{big.real(), -big.imag()}, e.angle);
}

// Outside the ellipse scaled up by `factor` about its centre.
bool beyond(const EllipseFrame& e, Vec2 p, double factor) {
    const Vec2 q = toBodyFrame(e, p);
    return (q.x / e.a) * (q.x / e.a) + (q.y / e.b) * (q.y / e.b) >= factor * factor;
}

// The surface of the one panel body of a flow, if it has exactly one.
std::optional<BodySurface> panelSurfaceOf(const FlowModel& model) {
    const std::vector<BodySurface> bodies = findBodySurfaces(model, k_view);
    if (bodies.size() != 1 || !bodies.front().panelBody) return std::nullopt;
    return bodies.front();
}

// Largest |Cp − Cp_exact| over the control points of a panel ellipse (or circle) alone in a stream.
std::optional<double> panelCpError(const Scene& scene, double gamma = 0.0) {
    const FlowModel model = modelOf(scene);
    const std::optional<BodySurface> body = panelSurfaceOf(model);
    if (!body) return std::nullopt;
    const EllipseFrame e = frameOf(model.field.panelBodies.front().body);
    const double alpha = std::atan2(model.freeStream.y, model.freeStream.x);
    double worst = 0.0;
    for (std::size_t k = 0; k < body->points.size(); ++k) {
        const double v = ellipseSurfaceSpeed(e, model.freeStreamSpeed, alpha, gamma, eccentricAnomaly(e, body->points[k]));
        worst = std::max(worst, std::abs(body->cp[k] - (1.0 - v * v / (model.freeStreamSpeed * model.freeStreamSpeed))));
    }
    return worst;
}

Scene withPanels(Scene scene, int panels) {
    for (SceneElement& element : scene.elements) {
        if (auto* body = std::get_if<PanelBody>(&element)) body->panels = panels;
    }
    return scene;
}

void showSurface(PlotSettings& p) { p.showSurfacePressure = true; }

Scene panelCylinderScene() { return withPlot({.elements = {UniformFlow{}, PanelBody{.panels = 8}}}, showSurface); }
Scene panelEllipseScene() {
    return withPlot({.elements = {UniformFlow{.speed = 1.0, .angle = 20.0 * deg},
                                  PanelBody{.semiAxisA = 2.0, .semiAxisB = 0.5, .angle = 10.0 * deg, .panels = 64}}},
                    showSurface);
}
Scene panelLiftingScene() {
    return withPlot({.elements = {UniformFlow{}, PanelBody{.panels = 64}, Vortex{.circulation = 2.0 * pi}}}, showSurface);
}
Scene panelBluffScene() {
    return withPlot({.elements = {UniformFlow{.speed = 1.0, .angle = 15.0 * deg},
                                  PanelBody{.shape = PanelShape::Rectangle, .position = {-1.6, -0.2}, .semiAxisA = 0.6,
                                            .semiAxisB = 0.6, .panels = 48},
                                  PanelBody{.position = {1.4, 0.4}, .semiAxisA = 1.0, .semiAxisB = 0.4, .angle = 30.0 * deg,
                                            .panels = 48}}},
                    showSurface);
}

// Observed order of convergence from two errors at N and 2N.
double order(double coarse, double fine) { return std::log2(coarse / fine); }

VerificationResult panelCylinder() {
    VerificationResult r;
    // Anderson's example: 8 panels, the first facing the stream.
    const FlowModel eight = modelOf(panelCylinderScene());
    if (eight.field.panelBodies.size() != 1) return unable("Expected one panel body.");
    const std::vector<double>& lambda = eight.field.panelBodies.front().strengths;
    const auto ratio = [&](std::size_t j) {
        const double x = lambda[j] / (2.0 * pi);
        return std::format("{:.4f}", std::abs(x) < 5e-5 ? 0.0 : x);
    };
    r.comparisons.push_back({"N = 8: λ/2πV∞ on the panels facing the stream, at 45° and at the top",
                             std::format("{}, {}, {}", ratio(0), ratio(1), ratio(2)), "0.3765, 0.2662, 0 (Anderson)"});

    struct Case {
        const char* name;
        Scene scene;
    };
    const Case cases[] = {
        {"N = 8, V∞ = 1 along x", panelCylinderScene()},
        {"N = 40, a = 0.8 off the origin, V∞ = 1.3 at 30°",
         {.elements = {UniformFlow{.speed = 1.3, .angle = 30.0 * deg},
                       PanelBody{.position = {0.3, -0.2}, .semiAxisA = 0.8, .semiAxisB = 0.8, .angle = 11.0 * deg, .panels = 40}}}},
        {"N = 9 (odd), V∞ = 1 along x", withPanels(panelCylinderScene(), 9)},
    };
    for (const Case& c : cases) {
        const std::optional<double> error = panelCpError(c.scene);
        if (!error) return unable(std::format("Expected one panel body: {}.", c.name));
        r.error = std::max(r.error, *error);
        r.samples += std::get<PanelBody>(c.scene.elements[1]).panels;
        r.comparisons.push_back({std::format("{}: max |Cp − Cp_exact|", c.name), num(*error), "0"});
    }
    const std::optional<BodySurface> body = panelSurfaceOf(eight);
    if (!body) return unable("Expected one panel body.");
    r.comparisons.push_back({"N = 8: lowest Cp (at the top)", std::format("{:.6f}", *std::ranges::min_element(body->cp)),
                             "−3 (1 − 4 sin² 90°: a control point lies at the top)"});
    r.tolerance = k_exactTolerance * 10.0;
    r.errorLabel = "max |Cp − Cp_exact| at the control points";
    r.note = "On a regular polygon the constant-strength panels give the exact cylinder Cp at every control point, for any "
             "N and any stream direction; between the control points and away from the surface they do not (see the "
             "ellipse checks).";
    return finish(std::move(r));
}

VerificationResult panelEllipse() {
    VerificationResult r;
    std::vector<double> errors;
    for (const int n : {32, 64, 128, 256}) {
        const std::optional<double> error = panelCpError(withPanels(panelEllipseScene(), n));
        if (!error) return unable("Expected one panel body.");
        errors.push_back(*error);
        r.samples += n;
        r.comparisons.push_back({std::format("N = {}: max |Cp − Cp_exact|", n), num(*error),
                                 errors.size() > 1 ? std::format("order {:.2f}", order(errors[errors.size() - 2], *error))
                                                   : std::string("—")});
    }
    r.error = errors.back();
    r.tolerance = 1e-3;
    r.errorLabel = "max |Cp − Cp_exact| at the control points for N = 256";
    r.note = "Constant-strength panels with midpoint collocation: the error falls about 4× each time N doubles "
             "(second order). Most of it is at the pointed ends, where the curvature is largest.";
    if (order(errors[2], errors[3]) < 1.7) {
        r.error = inf;
        r.note += " The observed order is below 1.7.";
    }
    return finish(std::move(r));
}

// The continuous source sheet on an ellipse that makes the exact outside flow. Its potential is
// continuous, so inside it is the harmonic function with the outside surface values
// 2V∞R cos(η − α), R = (a + b)/2: φ = 2V∞R (x cos α / a + y sin α / b), a uniform flow. The sheet
// strength is the jump of v·n across it, outside (0) minus inside.
double exactSheetStrength(const EllipseFrame& e, double speed, double alpha, double eta) {
    const double local = alpha - e.angle;
    const double radius = 0.5 * (e.a + e.b);
    const Vec2 inside{2.0 * speed * radius * std::cos(local) / e.a, 2.0 * speed * radius * std::sin(local) / e.b};
    const Vec2 gradient{std::cos(eta) / e.a, std::sin(eta) / e.b}; // of x²/a² + y²/b², along the outward normal
    return -dot(inside, gradient) / length(gradient);
}

VerificationResult panelStrengths() {
    VerificationResult r;
    struct Case {
        const char* name;
        Scene scene;
    };
    const Case cases[] = {{"Circle", withPlot({.elements = {UniformFlow{.speed = 1.0, .angle = 20.0 * deg}, PanelBody{}}},
                                              showSurface)},
                          {"4:1 ellipse", panelEllipseScene()}};
    double worst = 0.0;
    for (const Case& c : cases) {
        std::vector<double> errors;
        for (const int n : {50, 100, 200, 400}) {
            const FlowModel model = modelOf(withPanels(c.scene, n));
            if (model.field.panelBodies.size() != 1) return unable("Expected one panel body.");
            const SourcePanels& body = model.field.panelBodies.front();
            const EllipseFrame e = frameOf(body.body);
            const double alpha = std::atan2(model.freeStream.y, model.freeStream.x);
            double error = 0.0;
            for (std::size_t j = 0; j < body.size(); ++j) {
                const double exact = exactSheetStrength(e, model.freeStreamSpeed, alpha, eccentricAnomaly(e, body.controlPoints[j]));
                error = std::max(error, std::abs(body.strengths[j] - exact) / model.freeStreamSpeed);
            }
            errors.push_back(error);
            r.samples += n;
            r.comparisons.push_back({std::format("{}, N = {}: max |λ − λ_exact| / V∞", c.name, n), num(error),
                                     errors.size() > 1 ? std::format("order {:.2f}", order(errors[errors.size() - 2], error))
                                                       : std::string("—")});
        }
        worst = std::max(worst, errors.back());
        if (order(errors[2], errors[3]) < 0.8) {
            r.error = inf;
            r.note = std::format("{}: the observed order is below 0.8. ", c.name);
        }
    }
    if (std::isfinite(r.error)) r.error = worst;
    r.tolerance = 0.05;
    r.errorLabel = "max |λ − λ_exact| / V∞ for N = 400";
    r.note += "The strengths converge at first order: on a circle λ = −2V∞ cos(θ − α), but 8 panels give 2.366 V∞ on the "
              "panel facing the stream, 18% high. The Cp at the control points converges faster (second order, and exactly "
              "on a circle).";
    return finish(std::move(r));
}

VerificationResult panelSums() {
    // Each panel on its own: W = (λ/2π) conj(t) log((z − z₁)/(z − z₂)), summed directly.
    const FlowModel model = modelOf(panelBluffScene());
    if (model.field.panelBodies.size() != 2) return unable("Expected two panel bodies.");
    VerificationResult r;
    double nearError = 0.0;
    double farError = 0.0;
    for (int j = 0; j < k_gridRows; ++j) {
        for (int i = 0; i < k_gridColumns; ++i) {
            const Vec2 p = k_view.min + Vec2{k_view.size().x * i / (k_gridColumns - 1.0), k_view.size().y * j / (k_gridRows - 1.0)};
            for (const SourcePanels& body : model.field.panelBodies) {
                if (body.contains(p)) continue;
                const std::size_t n = body.size();
                std::complex<double> direct{};
                for (std::size_t k = 0; k < n; ++k) {
                    const Vec2 z1 = body.vertices[k];
                    const Vec2 z2 = body.vertices[(k + 1) % n];
                    const std::complex<double> t = std::complex<double>(z2.x - z1.x, z2.y - z1.y) / length(z2 - z1);
                    const std::complex<double> ratio = std::complex<double>(p.x - z1.x, p.y - z1.y) /
                                                       std::complex<double>(p.x - z2.x, p.y - z2.y);
                    direct += body.strengths[k] / (2.0 * pi) * std::conj(t) * std::log(ratio);
                }
                const double error = std::abs(body.complexVelocity(p) - direct);
                (length(p - body.centre) > 2.0 * body.radius ? farError : nearError) =
                    std::max(length(p - body.centre) > 2.0 * body.radius ? farError : nearError, error);
                ++r.samples;
            }
        }
    }
    r.error = std::max(nearError, farError);
    r.tolerance = k_exactTolerance;
    r.errorLabel = "max |W − W_direct| / V∞ over every node outside the bodies";
    r.comparisons = {{"Nearer than 2 radii (groups of 16 panels: series, or panel by panel)", num(nearError), "0"},
                     {"Farther (the body's Laurent series)", num(farError), "0"}};
    r.note = std::format("{} evaluations, two bodies of 48 panels each (a square and an ellipse).", count(r.samples));
    return finish(std::move(r));
}

VerificationResult panelField() {
    VerificationResult r;
    const Scene base = panelEllipseScene();
    const EllipseFrame e = frameOf(std::get<PanelBody>(base.elements[1]));
    std::vector<double> errors;
    for (const int n : {50, 100, 200}) {
        const FlowModel model = modelOf(withPanels(base, n));
        double worst = 0.0;
        int nodes = 0;
        for (int j = 0; j < k_gridRows; ++j) {
            for (int i = 0; i < k_gridColumns; ++i) {
                const Vec2 p = k_view.min + Vec2{k_view.size().x * i / (k_gridColumns - 1.0), k_view.size().y * j / (k_gridRows - 1.0)};
                if (!beyond(e, p, 1.25)) continue;
                worst = std::max(worst, length(model.field.velocity(p) - exactEllipse(e, 1.0, 20.0 * deg, p)));
                ++nodes;
            }
        }
        errors.push_back(worst);
        r.samples += nodes;
        r.comparisons.push_back({std::format("N = {}: max |V − V_exact| / V∞", n), num(worst),
                                 errors.size() > 1 ? std::format("order {:.2f}", order(errors[errors.size() - 2], worst))
                                                   : std::string("—")});
    }
    r.error = errors.back();
    r.tolerance = 1e-2;
    r.errorLabel = "max |V − V_exact| / V∞ for N = 200, over the nodes outside 1.25 times the ellipse";
    r.note = "The exact flow is the conformal map of the cylinder flow. The field converges only at first order, slower than "
             "the surface Cp: constant-strength panels misjudge the strengths by O(1/N) (the 8-panel cylinder's first "
             "strength is 18% above 2V∞), which shows in the body's far field.";
    if (order(errors[1], errors[2]) < 0.8) {
        r.error = inf;
        r.note += " The observed order is below 0.8.";
    }
    return finish(std::move(r));
}

VerificationResult panelLifting() {
    VerificationResult r;
    std::vector<double> errors;
    for (const int n : {64, 128, 256}) {
        const Scene scene = withPanels(panelLiftingScene(), n);
        const std::optional<double> cpError = panelCpError(scene, 2.0 * pi);
        const FlowModel model = modelOf(scene);
        const std::optional<BodySurface> body = panelSurfaceOf(model);
        if (!cpError || !body) return unable("Expected one panel body.");
        const BodyForces forces = bodyForces(*body, model);
        const double liftError = std::abs(forces.lift - 4.0 * pi) / (4.0 * pi);
        errors.push_back(std::max(*cpError, liftError));
        r.samples += n;
        r.comparisons.push_back({std::format("N = {}: L′/q∞ and max |Cp − Cp_exact|", n),
                                 std::format("{:.5f}, {}", forces.lift, num(*cpError)), "2Γ/V∞ = 4π = 12.56637, 0"});
    }
    r.error = errors.back();
    r.tolerance = 1e-3;
    r.errorLabel = "max of |Cp − Cp_exact| and the relative lift error, for N = 256";
    r.note = "A vortex Γ = 2π at the centre of a source-panel circle: the panels cancel the stream's flow through the surface "
             "and the vortex adds the circulation, which is the lifting cylinder. Both errors fall at second order. Nothing "
             "in the source panel method fixes Γ; a vortex panel method sets it with the Kutta condition.";
    if (order(errors[1], errors[2]) < 1.7) {
        r.error = inf;
        r.note += " The observed order is below 1.7.";
    }
    return finish(std::move(r));
}

VerificationResult panelBoundary() {
    VerificationResult r;
    // The boundary condition, on bodies that feel each other.
    const FlowModel pair = modelOf(panelBluffScene());
    if (pair.field.panelBodies.size() != 2) return unable("Expected two panel bodies.");
    double residual = 0.0;
    for (const SourcePanels& body : pair.field.panelBodies) {
        for (std::size_t i = 0; i < body.size(); ++i) {
            residual = std::max(residual, std::abs(dot(pair.field.velocity(body.controlPoints[i]), body.normals[i])));
            ++r.samples;
        }
    }
    r.comparisons.push_back({"Square and ellipse together: max |v·n| / V∞ at the control points", num(residual), "0"});

    // d'Alembert, alone in the stream. Both shapes are symmetric about their centre, and so is the
    // panel solution, so the pressure forces on opposite panels cancel exactly.
    double force = 0.0;
    double source = 0.0;
    for (std::size_t b = 1; b <= 2; ++b) {
        const Scene alone{.elements = {panelBluffScene().elements[0], panelBluffScene().elements[b]}};
        const FlowModel model = modelOf(alone);
        const std::optional<BodySurface> body = panelSurfaceOf(model);
        if (!body) return unable("Expected one panel body.");
        const BodyForces forces = bodyForces(*body, model);
        const SourcePanels& panels = model.field.panelBodies.front();
        const double net = std::abs(panels.netSource) / panels.perimeter();
        force = std::max({force, std::abs(forces.drag) / forces.chord, std::abs(forces.lift) / forces.chord});
        source = std::max(source, net);
        r.comparisons.push_back({std::format("{} alone: D′/q∞, L′/q∞", b == 1 ? "Square" : "Ellipse at 15° to the stream"),
                                 std::format("{}, {}", num(forces.drag), num(forces.lift)), "0, 0"});
        r.comparisons.push_back({std::format("{} alone: Σλs / V∞ perimeter", b == 1 ? "Square" : "Ellipse"), num(net), "0"});
    }
    r.error = std::max({residual, force, source});
    r.tolerance = k_exactTolerance * 10.0;
    r.errorLabel = "max |v·n| / V∞ at the control points, |D′|/q∞c and |L′|/q∞c alone, and |Σλs| / V∞ perimeter";
    r.note = "The strengths come from a direct solve, so the condition holds to rounding at every control point. Σλs is the "
             "check Anderson suggests: a closed body adds no fluid.";
    return finish(std::move(r));
}

// An outline body that fits the bounding box of its points (as a drawn one does).
PanelBody outlineOf(std::vector<Vec2> points, bool smooth, int panels, double angle = 0.0) {
    Vec2 lo = points.front();
    Vec2 hi = points.front();
    for (const Vec2 p : points) {
        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y)};
        hi = {std::max(hi.x, p.x), std::max(hi.y, p.y)};
    }
    PanelBody body{.shape = PanelShape::Custom, .position = (lo + hi) * 0.5, .semiAxisA = 0.5 * (hi.x - lo.x),
                   .semiAxisB = 0.5 * (hi.y - lo.y), .angle = angle, .panels = panels};
    body.outline = std::move(points);
    body.smooth = smooth;
    body.name = "points on an ellipse";
    return body;
}

std::vector<Vec2> pointsOnEllipse(int count, double a, double b) {
    std::vector<Vec2> points;
    for (int k = 0; k < count; ++k) points.push_back({a * std::cos(2.0 * pi * k / count), b * std::sin(2.0 * pi * k / count)});
    return points;
}

// A crescent with sharp horns, which no point inside it sees whole.
std::vector<Vec2> crescentPoints() {
    std::vector<Vec2> points;
    for (int k = 0; k <= 40; ++k) {
        const double t = pi * (0.15 + 1.7 * k / 40.0);
        points.push_back({std::cos(t), std::sin(t)});
    }
    for (int k = 40; k >= 0; --k) {
        const double t = pi * (0.15 + 1.7 * k / 40.0);
        points.push_back({0.5 * std::cos(t) - 0.3, 0.5 * std::sin(t)});
    }
    return points;
}

Scene drawnEllipseScene() {
    return withPlot({.elements = {UniformFlow{.speed = 1.0, .angle = 20.0 * deg},
                                  outlineOf(pointsOnEllipse(200, 1.6, 0.8), true, 100, 25.0 * deg)}},
                    showSurface);
}
Scene nacaScene() {
    PanelBody airfoil{.shape = PanelShape::Naca, .semiAxisA = 1.5, .semiAxisB = 0.18, .angle = -5.0 * deg, .panels = 100};
    airfoil.nacaCamber = 2;
    airfoil.nacaPosition = 4;
    return withPlot({.elements = {UniformFlow{}, airfoil}}, [](PlotSettings& p) {
        p.showSurfacePressure = true;
        p.showPanelStrengths = true;
    });
}
Scene crescentScene() {
    PanelBody body = outlineOf(crescentPoints(), false, 120);
    body.name = "crescent";
    return withPlot({.elements = {UniformFlow{.speed = 1.0, .angle = 10.0 * deg}, body}},
                    [](PlotSettings& p) { p.showPanelStrengths = true; });
}

VerificationResult panelOutline() {
    VerificationResult r;
    // The smooth outline through the points: how far it strays from the ellipse they lie on.
    for (const int count : {24, 48, 96}) {
        const PanelBody body = outlineOf(pointsOnEllipse(count, 1.6, 0.8), true, 200);
        double worst = 0.0;
        for (const Vec2 p : panelVertices(body)) {
            const Vec2 q = p - body.position;
            worst = std::max(worst, std::abs(std::hypot(q.x / 1.6, q.y / 0.8) - 1.0));
        }
        r.comparisons.push_back({std::format("{} points: max |r/r_ellipse − 1| of the panel vertices", count), num(worst), "0"});
    }
    // The flow past it, with N panels laid along it.
    const Scene base = drawnEllipseScene();
    const PanelBody& body = std::get<PanelBody>(base.elements[1]);
    const EllipseFrame e{.centre = body.position, .angle = body.angle, .a = 1.6, .b = 0.8};
    std::vector<double> errors;
    for (const int n : {50, 100, 200, 400}) {
        const FlowModel model = modelOf(withPanels(base, n));
        const std::optional<BodySurface> surface = panelSurfaceOf(model);
        if (!surface) return unable("Expected one panel body.");
        double worst = 0.0;
        for (std::size_t k = 0; k < surface->points.size(); ++k) {
            const double v = ellipseSurfaceSpeed(e, 1.0, 20.0 * deg, 0.0, eccentricAnomaly(e, surface->points[k]));
            worst = std::max(worst, std::abs(surface->cp[k] - (1.0 - v * v)));
        }
        errors.push_back(worst);
        r.samples += n;
        r.comparisons.push_back({std::format("N = {}: max |Cp − Cp_exact|", n), num(worst),
                                 errors.size() > 1 ? std::format("order {:.2f}", order(errors[errors.size() - 2], worst))
                                                   : std::string("—")});
    }
    r.error = errors.back();
    r.tolerance = 2.5e-3;
    r.errorLabel = "max |Cp − Cp_exact| at the control points for N = 400";
    r.note = "200 points on a 2:1 ellipse at 25°, joined by the smooth outline (a cubic spline), and N panels laid along it as "
             "for a drawn body. The spline is fourth-order accurate in the point spacing. On this general spacing the "
             "constant-strength panels converge at first order; the ellipse preset's equal steps in η are special (second "
             "order).";
    if (order(errors[2], errors[3]) < 0.8) {
        r.error = inf;
        r.note += " The observed order is below 0.8.";
    }
    return finish(std::move(r));
}

VerificationResult panelAirfoil() {
    VerificationResult r;
    // NACA 0012: the vertices on y = ±y_t(x) of the formula, written out here again.
    const auto halfThickness = [](double t, double x) {
        return t / 0.2 * (0.2969 * std::sqrt(x) - 0.1260 * x - 0.3516 * x * x + 0.2843 * std::pow(x, 3) - 0.1036 * std::pow(x, 4));
    };
    const PanelBody symmetric{.shape = PanelShape::Naca, .semiAxisA = 0.5, .semiAxisB = 0.06, .panels = 120, .nacaCamber = 0};
    double geometry = 0.0;
    for (const Vec2 p : panelVertices(symmetric)) {
        const double x = p.x + 0.5; // chord 1 from the leading edge
        geometry = std::max(geometry, std::abs(std::abs(p.y) - halfThickness(0.12, std::clamp(x, 0.0, 1.0))));
    }
    r.comparisons.push_back({"NACA 0012, 120 panels: max ||y| − y_t(x)| / c", num(geometry), "0"});

    // NACA 2412 at 5°: a closed body adds no fluid, Σλs → 0.
    std::vector<double> errors;
    double drag = 0.0;
    for (const int n : {50, 100, 200}) {
        const FlowModel model = modelOf(withPanels(nacaScene(), n));
        const std::optional<BodySurface> surface = panelSurfaceOf(model);
        if (!surface) return unable("Expected one panel body.");
        const SourcePanels& panels = model.field.panelBodies.front();
        errors.push_back(std::abs(panels.netSource) / panels.perimeter());
        drag = bodyForces(*surface, model).drag / 3.0;
        r.samples += n;
        r.comparisons.push_back({std::format("NACA 2412 at 5°, N = {}: Σλs / V∞ perimeter", n), num(errors.back()),
                                 errors.size() > 1 ? std::format("order {:.2f}", order(errors[errors.size() - 2], errors.back()))
                                                   : std::string("0")});
    }
    r.comparisons.push_back({"NACA 2412 at 5°, N = 200: c_d from Cp", num(drag), "0, slowly (see the note)"});
    r.error = errors.back();
    r.tolerance = 1e-3;
    r.errorLabel = "|Σλs| / V∞ perimeter of the NACA 2412 for N = 200";
    r.note = "An airfoil is not symmetric, so Σλs = 0 is a real test here, not a symmetry. Without circulation the flow has to "
             "turn round the sharp trailing edge, where the exact speed is infinite: the force from Cp approaches d'Alembert's "
             "zero only slowly, and the airfoil gets no lift. The Kutta condition, which needs vortex panels, removes that "
             "singularity.";
    if (geometry > 1e-12 || order(errors[1], errors[2]) < 0.8) {
        r.error = inf;
        r.note += geometry > 1e-12 ? " The vertices are off the NACA formula." : " The observed order is below 0.8.";
    }
    return finish(std::move(r));
}

VerificationResult panelConcave() {
    VerificationResult r;
    const FlowModel model = modelOf(crescentScene());
    if (model.field.panelBodies.size() != 1) return unable("Expected one panel body.");
    const SourcePanels& body = model.field.panelBodies.front();
    if (body.starShaped) return unable("The crescent should not be star-shaped.");
    double residual = 0.0;
    for (std::size_t i = 0; i < body.size(); ++i) {
        residual = std::max(residual, std::abs(dot(model.field.velocity(body.controlPoints[i]), body.normals[i])));
    }
    // Every node outside the body against the panels summed directly.
    double sum = 0.0;
    int nodes = 0;
    for (int j = 0; j < k_gridRows; ++j) {
        for (int i = 0; i < k_gridColumns; ++i) {
            const Vec2 p = k_view.min + Vec2{k_view.size().x * i / (k_gridColumns - 1.0), k_view.size().y * j / (k_gridRows - 1.0)};
            if (body.contains(p)) continue;
            std::complex<double> direct{};
            for (std::size_t k = 0; k < body.size(); ++k) {
                const Vec2 z1 = body.vertices[k];
                const Vec2 z2 = body.vertices[(k + 1) % body.size()];
                const std::complex<double> t = std::complex<double>(z2.x - z1.x, z2.y - z1.y) / length(z2 - z1);
                direct += body.strengths[k] / (2.0 * pi) * std::conj(t) *
                          std::log(std::complex<double>(p.x - z1.x, p.y - z1.y) / std::complex<double>(p.x - z2.x, p.y - z2.y));
            }
            sum = std::max(sum, std::abs(body.complexVelocity(p) - direct));
            ++nodes;
        }
    }
    r.samples = nodes + static_cast<int>(body.size());
    r.error = std::max(residual, sum);
    r.tolerance = k_exactTolerance;
    r.errorLabel = "max |v·n| / V∞ at the control points, and max |W − W_direct| / V∞ over every node outside";
    r.comparisons = {{"Crescent, 120 panels: max |v·n| / V∞ at the control points", num(residual), "0"},
                     {"Every node outside: max |W − W_direct| / V∞", num(sum), "0"},
                     {"Inside the hollow of the crescent", model.field.inDomain({-0.3, 0.0}) ? "fluid" : "body", "fluid"}};
    r.note = std::format("{} nodes. No point inside the crescent sees all of its outline, so its complex potential sums the "
                         "panels one by one instead of by vertex; the velocity always does (in groups of 16 with their own "
                         "series, and far away by the body's series).", count(nodes));
    if (!model.field.inDomain({-0.3, 0.0})) r.error = inf;
    return finish(std::move(r));
}


// --- Thin airfoils ------------------------------------------------------------------------

// A thin airfoil of chord 2 at the origin, at angle of attack `alpha` in a unit stream along +x.
Scene thinScene(CamberLine camber, double alpha, int panels, double arcCamber = 0.05) {
    ThinAirfoil airfoil{.camber = camber, .chord = 2.0, .angle = -alpha, .panels = panels, .arcCamber = arcCamber};
    return withPlot({.elements = {UniformFlow{}, airfoil}}, [](PlotSettings& p) {
        p.showSurfacePressure = true;
        p.showPanelStrengths = true;
    });
}
Scene thinPlateScene() { return thinScene(CamberLine::Flat, 5.0 * deg, 40); }
Scene thinNacaScene() { return thinScene(CamberLine::Naca, 4.0 * deg, 60); }
Scene thinArcScene() { return thinScene(CamberLine::Arc, 3.0 * deg, 60); }
Scene thinWithBodyScene() {
    ThinAirfoil airfoil{.position = {-0.4, 0.6}, .chord = 2.0, .angle = -6.0 * deg, .panels = 50};
    return withPlot({.elements = {UniformFlow{.speed = 1.2, .angle = 8.0 * deg}, airfoil,
                                  PanelBody{.position = {1.4, -0.7}, .semiAxisA = 0.6, .semiAxisB = 0.6, .panels = 40},
                                  Vortex{.circulation = 1.5, .position = {-2.2, -1.0}}, SymmetryWall{.point = {0.0, -2.0}}}},
                    showSurface);
}

// The one airfoil of a scene, solved, with its loading.
struct SolvedAirfoil {
    FlowModel model;
    AirfoilLoading loading;
};
std::optional<SolvedAirfoil> solveAirfoil(const Scene& scene) {
    SolvedAirfoil s{.model = modelOf(scene), .loading = {}};
    if (s.model.field.vortexSheets.size() != 1) return std::nullopt;
    std::optional<AirfoilLoading> loading = airfoilLoading(s.model.field, 0, s.model.freeStream);
    if (!loading) return std::nullopt;
    s.loading = std::move(*loading);
    return s;
}

Scene withSheetPanels(Scene scene, int panels) {
    for (SceneElement& element : scene.elements) {
        if (auto* airfoil = std::get_if<ThinAirfoil>(&element)) airfoil->panels = panels;
    }
    return scene;
}

std::string orderText(const std::vector<double>& errors) {
    return errors.size() > 1 ? std::format("order {:.2f}", order(errors[errors.size() - 2], errors.back())) : std::string("—");
}

// The exact potential flow past a circular-arc camber line of chord c, camber h (a flat plate for
// h = 0), with the Kutta condition, by the Joukowski map z = ζ + a²/ζ, c = 4a, of the circle through
// ζ = ±a centred at i a tan β, tan β = 2h/c, radius R = a / cos β; Γ = 4πRV∞ sin(α + β). In the
// airfoil's frame (chord along x, the middle of the chord at 0), stream V∞ at α to the chord.
struct ArcFlow {
    double a = 0.5;
    double beta = 0.0;
    double speed = 1.0;
    double alpha = 0.0;

    double radius() const { return a / std::cos(beta); }
    double circulation() const { return 4.0 * pi * radius() * speed * std::sin(alpha + beta); }
    double cl() const { return 2.0 * circulation() / (speed * 4.0 * a); }

    std::complex<double> w(std::complex<double> z) const {
        const std::complex<double> centre{0.0, a * std::tan(beta)};
        const std::complex<double> root = std::sqrt(z * z - 4.0 * a * a);
        const std::complex<double> z1 = 0.5 * (z + root);
        const std::complex<double> z2 = 0.5 * (z - root);
        const std::complex<double> zeta = std::abs(z1 - centre) >= std::abs(z2 - centre) ? z1 : z2; // outside the circle
        const double r = radius();
        const std::complex<double> u = zeta - centre;
        const std::complex<double> dF = speed * std::polar(1.0, -alpha) - speed * std::polar(1.0, alpha) * r * r / (u * u) +
                                        std::complex<double>(0.0, circulation() / (2.0 * pi)) / u;
        return dF / (1.0 - a * a / (zeta * zeta));
    }
};

VerificationResult thinPlateLift() {
    VerificationResult r;
    const double alpha = 5.0 * deg;
    const double exact = 2.0 * pi * std::sin(alpha);
    std::vector<double> errors;
    double slopeError = 0.0;
    double zeroLift = 0.0;
    double moment = 0.0;
    for (const int n : {20, 40, 80, 160, 320}) {
        const std::optional<SolvedAirfoil> s = solveAirfoil(withSheetPanels(thinPlateScene(), n));
        if (!s || !s->loading.liftSlope || !s->loading.alphaZeroLift) return unable("Expected one airfoil in a uniform stream.");
        errors.push_back(std::abs(s->loading.clKuttaJoukowski - exact) / exact);
        slopeError = std::abs(*s->loading.liftSlope - 2.0 * pi * std::cos(alpha)) / (2.0 * pi * std::cos(alpha));
        zeroLift = std::abs(*s->loading.alphaZeroLift);
        moment = s->loading.cmQuarter;
        r.samples += n;
        r.comparisons.push_back({std::format("α = 5°, N = {}: c_l", n), std::format("{:.7f}", s->loading.clKuttaJoukowski),
                                 std::format("2π sin α = {:.7f}, {}", exact, orderText(errors))});
    }
    r.comparisons.push_back({"N = 320: dc_l/dα (per radian)", "", std::format("2π cos α = {:.6f}, error {}", 2.0 * pi * std::cos(alpha),
                                                                               num(slopeError))});
    r.comparisons.push_back({"N = 320: α_L0, c_m,c/4", std::format("{}, {}", num(zeroLift), num(moment)), "0, 0"});
    const std::optional<SolvedAirfoil> small = solveAirfoil(thinScene(CamberLine::Flat, 2.0 * deg, 320));
    if (!small) return unable("Expected one airfoil.");
    r.comparisons.push_back({"α = 2°, N = 320: c_l", std::format("{:.7f}", small->loading.clKuttaJoukowski),
                             std::format("2π sin α = {:.7f}; thin-airfoil theory 2πα = {:.7f}", 2.0 * pi * std::sin(2.0 * deg),
                                         2.0 * pi * 2.0 * deg)});
    r.error = std::max(errors.back(), slopeError);
    r.tolerance = 1e-5;
    r.errorLabel = "|c_l − 2π sin α| / 2π sin α and the lift slope's relative error, for N = 320";
    r.note = "The vortex panels lie on the plate itself and are solved with its exact boundary condition, so they converge to the "
             "exact potential flow, c_l = 2π sin α, at second order (the error falls 4× each time N doubles). Thin-airfoil theory "
             "linearizes that to 2πα, a relative difference of α²/6: 4·10⁻⁴ at 5°, 2·10⁻⁴ at 2°. The plate's centre of pressure "
             "is at the quarter chord (c_m,c/4 = 0) and α_L0 = 0.";
    if (order(errors[3], errors[4]) < 1.8 || zeroLift > 1e-12 || std::abs(moment) > 1e-5) {
        r.error = inf;
        r.note += " The order, α_L0 or c_m is off.";
    }
    return finish(std::move(r));
}

VerificationResult thinPlateStrength() {
    VerificationResult r;
    const double alpha = 5.0 * deg;
    const double scale = 2.0 * std::sin(alpha); // 2 V∞ sin α
    std::vector<double> errors;
    std::vector<double> trailing;
    double kutta = 0.0;
    for (const int n : {40, 80, 160, 320}) {
        const std::optional<SolvedAirfoil> s = solveAirfoil(withSheetPanels(thinPlateScene(), n));
        if (!s) return unable("Expected one airfoil.");
        const VortexSheet& sheet = s->model.field.vortexSheets.front();
        double worst = 0.0;
        for (std::size_t k = 0; k < sheet.gamma.size(); ++k) {
            // Along the plate from the leading edge, written out from the vertices.
            const double x = length(sheet.vertices[k] - sheet.vertices.front()) / 2.0;
            if (x < 0.05) continue;
            const double exact = scale * std::sqrt((1.0 - x) / x);
            worst = std::max(worst, std::abs(sheet.gamma[k] - exact) / scale);
            ++r.samples;
        }
        errors.push_back(worst);
        trailing.push_back(std::abs(s->loading.trailingEdgeGamma));
        kutta = std::max(kutta, std::abs(sheet.gamma.back()));
        r.comparisons.push_back({std::format("N = {}: max |γ − γ_exact| / 2V∞ sin α, x/c ≥ 0.05", n), num(worst), orderText(errors)});
    }
    r.comparisons.push_back({"γ at the trailing edge (every N)", num(kutta), "0 (Kutta)"});
    r.comparisons.push_back({"γ / V∞ at the last control point, N = 40 and 320", std::format("{}, {}", num(trailing.front()),
                                                                                            num(trailing.back())),
                             "→ 0 like √(c − x), first order"});
    r.error = errors.back();
    r.tolerance = 2e-3;
    r.errorLabel = "max |γ − γ_exact| / 2V∞ sin α over the vertices with x/c ≥ 0.05, for N = 320";
    r.note = "The exact plate has γ(x) = 2V∞ sin α √((c − x)/x): infinite at the leading edge, where the panels keep it finite "
             "(the largest value there grows with N), and 0 at the trailing edge. Away from the leading edge the panels converge "
             "at second order. γ(TE) = 0 is the Kutta condition, set on the trailing-edge vertex; at the last control point γ "
             "falls like √(c − x).";
    if (kutta != 0.0 || order(errors[2], errors[3]) < 1.7 || trailing.back() >= trailing.front()) {
        r.error = inf;
        r.note += " The Kutta condition or the order is off.";
    }
    return finish(std::move(r));
}

// Thin-airfoil theory for the NACA 4-digit mean line of camber m at p, written out again: the
// integrals in θ₀ by Gauss–Legendre on [0, θ_p] and [θ_p, π] (dz/dx is smooth on each, with a kink at
// x = p). Returns ∫₀^π dz/dx cos nθ₀ dθ₀ for n = 0 .. 3 and ∫ dz/dx (cos θ₀ − 1) dθ₀.
std::array<double, 5> nacaMeanLineIntegrals(double m, double p) {
    const auto slope = [m, p](double x) {
        return x < p ? 2.0 * m / (p * p) * (p - x) : 2.0 * m / ((1.0 - p) * (1.0 - p)) * (p - x);
    };
    // 20-point Gauss–Legendre, nodes from Newton on P_20.
    constexpr int points = 20;
    std::array<double, points> node{};
    std::array<double, points> weight{};
    for (int i = 0; i < points; ++i) {
        double x = std::cos(pi * (i + 0.75) / (points + 0.5));
        double dp = 0.0;
        for (int it = 0; it < 60; ++it) {
            double p0 = 1.0;
            double p1 = x;
            for (int k = 2; k <= points; ++k) {
                const double p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = points * (x * p1 - p0) / (x * x - 1.0);
            x -= p1 / dp;
        }
        node[static_cast<std::size_t>(i)] = x;
        weight[static_cast<std::size_t>(i)] = 2.0 / ((1.0 - x * x) * dp * dp);
    }
    const double thetaP = std::acos(1.0 - 2.0 * p);
    std::array<double, 5> sums{};
    for (const auto& [a, b] : {std::pair{0.0, thetaP}, std::pair{thetaP, pi}}) {
        for (int i = 0; i < points; ++i) {
            const double theta = 0.5 * (a + b) + 0.5 * (b - a) * node[static_cast<std::size_t>(i)];
            const double w = 0.5 * (b - a) * weight[static_cast<std::size_t>(i)];
            const double f = slope(0.5 * (1.0 - std::cos(theta)));
            for (int n = 0; n < 4; ++n) sums[static_cast<std::size_t>(n)] += w * f * std::cos(n * theta);
            sums[4] += w * f * (std::cos(theta) - 1.0);
        }
    }
    return sums;
}

VerificationResult thinNaca() {
    VerificationResult r;
    const double alpha = 4.0 * deg;
    // Thin-airfoil theory, written out.
    const std::array<double, 5> integrals = nacaMeanLineIntegrals(0.02, 0.4);
    const double a0 = alpha - integrals[0] / pi;
    const double a1 = 2.0 * integrals[1] / pi;
    const double a2 = 2.0 * integrals[2] / pi;
    const double a3 = 2.0 * integrals[3] / pi;
    const double zeroLift = -integrals[4] / pi;
    const double moment = 0.25 * pi * (a2 - a1);
    const ThinAirfoilTheory program = thinAirfoilTheory(ThinAirfoil{.camber = CamberLine::Naca}, alpha);
    const double theoryError = std::max({std::abs(program.A[0] - a0), std::abs(program.A[1] - a1), std::abs(program.A[2] - a2),
                                         std::abs(program.A[3] - a3), std::abs(program.alphaZeroLift - zeroLift),
                                         std::abs(program.cmQuarter - moment)});
    r.comparisons.push_back({"Theory at 4°: A₀, A₁, A₂, A₃",
                             std::format("{:.6f}, {:.6f}, {:.6f}, {:.6f}", program.A[0], program.A[1], program.A[2], program.A[3]),
                             std::format("{:.6f}, {:.6f}, {:.6f}, {:.6f}", a0, a1, a2, a3)});
    r.comparisons.push_back({"Theory: α_L0, c_m,c/4", std::format("{:.4f}°, {:.5f}", program.alphaZeroLift / deg, program.cmQuarter),
                             std::format("{:.4f}°, {:.5f} (Anderson: −2.077°, −0.0532)", zeroLift / deg, moment)});

    std::vector<double> zero;
    std::vector<double> cm;
    std::vector<double> zeroSteps;
    std::vector<double> cmSteps;
    for (const int n : {40, 80, 160, 320}) {
        const std::optional<SolvedAirfoil> s = solveAirfoil(withSheetPanels(thinNacaScene(), n));
        if (!s || !s->loading.alphaZeroLift) return unable("Expected one airfoil in a uniform stream.");
        zero.push_back(*s->loading.alphaZeroLift);
        cm.push_back(s->loading.cmQuarter);
        if (zero.size() > 1) {
            zeroSteps.push_back(std::abs(zero[zero.size() - 1] - zero[zero.size() - 2]));
            cmSteps.push_back(std::abs(cm[cm.size() - 1] - cm[cm.size() - 2]));
        }
        r.samples += n;
        r.comparisons.push_back({std::format("Panels, N = {}: α_L0, c_m,c/4", n), std::format("{:.5f}°, {:.6f}", zero.back() / deg, cm.back()),
                                 zeroSteps.size() > 1 ? std::format("change from N/2: {}, {}", orderText(zeroSteps), orderText(cmSteps))
                                                      : std::string("—")});
    }
    const double zeroDifference = std::abs(zero.back() - zeroLift) / std::abs(zeroLift);
    const double cmDifference = std::abs(cm.back() - moment) / std::abs(moment);
    r.comparisons.push_back({"N = 320 against thin-airfoil theory: relative difference of α_L0, c_m,c/4",
                             std::format("{}, {}", num(zeroDifference), num(cmDifference)), "of order (dz/dx)² ≤ 0.01"});
    r.error = std::max(zeroDifference, cmDifference);
    r.tolerance = 1e-2;
    r.errorLabel = "relative difference of α_L0 and c_m,c/4 between the panels (N = 320) and thin-airfoil theory";
    r.note = "The theory's coefficients are computed by the program in closed form and here again by Gauss–Legendre quadrature "
             "(they agree to rounding). The panels apply the boundary condition on the curved camber line itself, which the "
             "theory moves onto the chord: what is left between them is the linearization, of the order of the camber line's "
             "slope squared (at most 0.1² for the NACA 2412). The panels themselves converge at second order: the change from "
             "one N to the next falls 4× each time.";
    if (theoryError > 1e-12 || order(zeroSteps[1], zeroSteps[2]) < 1.7 || order(cmSteps[1], cmSteps[2]) < 1.7) {
        r.error = inf;
        r.note += theoryError > 1e-12 ? " The program's theory differs from the quadrature." : " The order is below 1.7.";
    }
    return finish(std::move(r));
}

VerificationResult thinArc() {
    VerificationResult r;
    const double alpha = 3.0 * deg;
    const ArcFlow exact{.a = 0.5, .beta = std::atan(2.0 * 0.05), .speed = 1.0, .alpha = alpha};
    std::vector<double> clErrors;
    std::vector<double> fieldErrors;
    for (const int n : {40, 80, 160, 320}) {
        const std::optional<SolvedAirfoil> s = solveAirfoil(withSheetPanels(thinArcScene(), n));
        if (!s) return unable("Expected one airfoil.");
        clErrors.push_back(std::abs(s->loading.clKuttaJoukowski - exact.cl()) / exact.cl());
        // Every node at least 0.1c from the camber line, against the conformal map (the airfoil is
        // at the origin, turned by -α).
        const VortexSheet& sheet = s->model.field.vortexSheets.front();
        double worst = 0.0;
        for (int j = 0; j < k_gridRows; ++j) {
            for (int i = 0; i < k_gridColumns; ++i) {
                const Vec2 p = k_view.min + Vec2{k_view.size().x * i / (k_gridColumns - 1.0), k_view.size().y * j / (k_gridRows - 1.0)};
                if (sheet.distanceTo(p) < 0.2) continue;
                const Vec2 local = turned(p, alpha);
                const std::complex<double> w = exact.w({local.x, local.y}) * std::polar(1.0, alpha);
                worst = std::max(worst, std::abs(s->model.field.complexVelocity(p) - w));
                if (n == 320) ++r.samples;
            }
        }
        fieldErrors.push_back(worst);
        r.comparisons.push_back({std::format("N = {}: c_l, max |V − V_exact| / V∞ (≥ 0.1c away)", n),
                                 std::format("{:.7f}, {}", s->loading.clKuttaJoukowski, num(worst)),
                                 std::format("{:.7f}; {}, {}", exact.cl(), orderText(clErrors), orderText(fieldErrors))});
    }
    const std::optional<SolvedAirfoil> fine = solveAirfoil(withSheetPanels(thinArcScene(), 320));
    if (!fine || !fine->loading.alphaZeroLift) return unable("Expected one airfoil in a uniform stream.");
    r.comparisons.push_back({"N = 320: α_L0", std::format("{:.5f}°", *fine->loading.alphaZeroLift / deg),
                             std::format("−β = {:.5f}° (thin-airfoil theory −2h/c = {:.5f}°)", -exact.beta / deg, -0.1 / deg)});
    r.comparisons.push_back({"Thin-airfoil theory's c_l: on the arc's own slope, and on a parabola of the same camber",
                             std::format("{:.7f}", fine->loading.theory.cl), std::format("2π(α + 2h/c) = {:.7f}", 2.0 * pi * (alpha + 0.1))});
    r.error = std::max(clErrors.back(), fieldErrors.back());
    r.tolerance = 1e-4;
    r.errorLabel = "|c_l − c_l,exact| / c_l,exact and max |V − V_exact| / V∞ at least 0.1c from the arc, for N = 320";
    r.note = "The Joukowski map z = ζ + a²/ζ turns a circle through ζ = ±a, centred at i a tan β, into a circular arc of chord "
             "4a and camber h/c = ½ tan β; with the Kutta condition at the trailing edge, c_l = 2π sin(α + β) / cos β and "
             "α_L0 = −β, exactly. The panels converge to it at second order, at the surface and away from it; thin-airfoil "
             "theory, 2π(α + 2h/c), is the linearization.";
    if (order(clErrors[2], clErrors[3]) < 1.7 || order(fieldErrors[2], fieldErrors[3]) < 0.9 ||
        std::abs(*fine->loading.alphaZeroLift + exact.beta) > 1e-5) {
        r.error = inf;
        r.note += " The order or α_L0 is off.";
    }
    return finish(std::move(r));
}

VerificationResult thinKuttaJoukowski() {
    VerificationResult r;
    const std::optional<SolvedAirfoil> naca = solveAirfoil(withSheetPanels(thinNacaScene(), 80));
    const std::optional<SolvedAirfoil> plate = solveAirfoil(withSheetPanels(thinPlateScene(), 80));
    if (!naca || !plate) return unable("Expected one airfoil.");
    const VortexSheet& sheet = naca->model.field.vortexSheets.front();
    const double gamma = sheet.circulation;

    // ∮ V·dl counter-clockwise on a circle around the airfoil: −Γ (Γ > 0 is clockwise).
    double worst = 0.0;
    for (const double radius : {1.2, 4.0}) { // inside and beyond the Laurent series' two radii
        constexpr int n = 4096;
        double circulation = 0.0;
        for (int k = 0; k < n; ++k) {
            const double t = 2.0 * pi * k / n;
            const Vec2 tangent{-std::sin(t), std::cos(t)};
            circulation += dot(naca->model.field.velocity(Vec2{std::cos(t), std::sin(t)} * radius), tangent) * radius * 2.0 * pi / n;
        }
        worst = std::max(worst, std::abs(-circulation - gamma) / gamma);
        r.samples += n;
        r.comparisons.push_back({std::format("−∮ V·dl on the circle r = {}", radius), std::format("{:.12f}", -circulation),
                                 std::format("Γ = ∫γ ds = {:.12f}", gamma)});
    }
    // Blasius on the same circles: L′ = ρV∞Γ across the stream, no drag.
    for (const double radius : {1.2, 4.0}) {
        const Complex f = blasiusForce(naca->model.field, {}, radius);
        const double drag = f.real();
        const double lift = -f.imag();
        worst = std::max({worst, std::abs(lift - gamma) / gamma, std::abs(drag) / gamma});
        r.samples += 4096;
        r.comparisons.push_back({std::format("Blasius on r = {}: (D′, L′) / ρ", radius), std::format("({}, {:.12f})", num(drag), lift),
                                 std::format("(0, V∞Γ = {:.12f})", gamma)});
    }
    // Lift from ΔCp along the chord: on a plate it is the Kutta–Joukowski lift; with camber dx = ds cos ε.
    const double plateDifference =
        std::abs(plate->loading.clPressure - plate->loading.clKuttaJoukowski) / plate->loading.clKuttaJoukowski;
    worst = std::max(worst, plateDifference);
    r.comparisons.push_back({"Flat plate at 5°: c_l from ∫ΔCp d(x/c) and 2Γ/(V∞c)",
                             std::format("{:.12f}, {:.12f}", plate->loading.clPressure, plate->loading.clKuttaJoukowski), "equal"});
    double bound = 0.0; // (2 / V∞c) max(1 − cos ε) ∫|γ| ds
    double integral = 0.0;
    double slope = 0.0;
    for (std::size_t j = 0; j < sheet.size(); ++j) {
        const Vec2 d = sheet.vertices[j + 1] - sheet.vertices[j];
        slope = std::max(slope, 1.0 - std::abs(dot(d, chordDirection(sheet.airfoil))) / length(d));
        integral += 0.5 * (std::abs(sheet.gamma[j]) + std::abs(sheet.gamma[j + 1])) * length(d);
    }
    bound = 2.0 * slope * integral / 2.0;
    const double nacaDifference = std::abs(naca->loading.clPressure - naca->loading.clKuttaJoukowski);
    r.comparisons.push_back({"NACA 2412 at 4°: c_l from ΔCp and 2Γ/(V∞c)",
                             std::format("{:.6f}, {:.6f}", naca->loading.clPressure, naca->loading.clKuttaJoukowski),
                             std::format("differ by {} ≤ (2/V∞c) max(1 − cos ε) ∫|γ| ds = {}", num(nacaDifference), num(bound))});
    r.error = worst;
    r.tolerance = 1e-10;
    r.errorLabel = "relative errors of ∮ V·dl against Γ, of the Blasius lift against ρV∞Γ, the Blasius drag, and of the plate's "
                   "ΔCp lift against Kutta–Joukowski";
    r.note = "The circulation and the force come from the velocity the plot uses, on circles around the airfoil (the trapezoidal "
             "rule, which converges geometrically there): close in, where the panels are summed, and far out, where the Laurent "
             "series is. ∮ W² dz only sees the 1/z term of W, so the whole force is the Kutta–Joukowski lift ρV∞Γ, with no drag "
             "(the leading-edge suction included). Thin-airfoil theory integrates ΔCp = 2γ/V∞ along the chord; γ is per unit "
             "length of the camber line, so with camber that falls short of 2Γ/(V∞c) by terms of order ε², within the bound.";
    if (nacaDifference > bound) {
        r.error = inf;
        r.note += " The ΔCp lift is outside the bound.";
    }
    return finish(std::move(r));
}

VerificationResult thinSums() {
    // The Biot–Savart integral W = (i/2π) ∫ γ(s) ds / (z − z(s)) along each panel, by 64-point
    // Gauss–Legendre quadrature, against the program's closed form (and Laurent series far away).
    const FlowModel model = modelOf(withSheetPanels(thinNacaScene(), 80));
    if (model.field.vortexSheets.size() != 1) return unable("Expected one airfoil.");
    const VortexSheet& sheet = model.field.vortexSheets.front();
    constexpr int points = 64;
    std::array<double, points> node{};
    std::array<double, points> weight{};
    for (int i = 0; i < points; ++i) {
        double x = std::cos(pi * (i + 0.75) / (points + 0.5));
        double dp = 0.0;
        for (int it = 0; it < 60; ++it) {
            double p0 = 1.0;
            double p1 = x;
            for (int k = 2; k <= points; ++k) {
                const double p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = points * (x * p1 - p0) / (x * x - 1.0);
            x -= p1 / dp;
        }
        node[static_cast<std::size_t>(i)] = 0.5 * (1.0 + x);
        weight[static_cast<std::size_t>(i)] = 1.0 / ((1.0 - x * x) * dp * dp);
    }
    VerificationResult r;
    double nearError = 0.0;
    double farError = 0.0;
    for (int j = 0; j < k_gridRows; ++j) {
        for (int i = 0; i < k_gridColumns; ++i) {
            const Vec2 p = k_view.min + Vec2{k_view.size().x * i / (k_gridColumns - 1.0), k_view.size().y * j / (k_gridRows - 1.0)};
            if (sheet.distanceTo(p) < 0.1) continue;
            std::complex<double> direct{};
            for (std::size_t k = 0; k < sheet.size(); ++k) {
                const Vec2 a = sheet.vertices[k];
                const Vec2 b = sheet.vertices[k + 1];
                for (int q = 0; q < points; ++q) {
                    const double t = node[static_cast<std::size_t>(q)];
                    const Vec2 s = a + (b - a) * t;
                    const double g = sheet.gamma[k] + (sheet.gamma[k + 1] - sheet.gamma[k]) * t;
                    direct += weight[static_cast<std::size_t>(q)] * length(b - a) * g / std::complex<double>(p.x - s.x, p.y - s.y);
                }
            }
            direct *= std::complex<double>(0.0, 1.0 / (2.0 * pi));
            const double error = std::abs(sheet.complexVelocity(p) - direct);
            double& worst = length(p - sheet.centre) > 2.0 * sheet.radius ? farError : nearError;
            worst = std::max(worst, error);
            ++r.samples;
        }
    }
    r.error = std::max(nearError, farError);
    r.tolerance = k_exactTolerance;
    r.errorLabel = "max |W − W_quadrature| / V∞ over every node 0.05c or more from the sheet";
    r.comparisons = {{"Nearer than 2 radii (groups of panels: series, or panel by panel)", num(nearError), "0"},
                     {"Farther (the sheet's Laurent series)", num(farError), "0"}};
    r.note = std::format("{} nodes, a NACA 2412 camber line of 80 panels. Each panel's γ varies linearly, and its velocity is "
                         "the logarithm formula (i e^(−iθ)/2π)[γ₁Λ + (γ₂ − γ₁)(Λζ/L − 1)] with Λ = log((z − z₁)/(z − z₂)), "
                         "taken as log1p so that it keeps its digits far from the short panels at the leading edge; groups of "
                         "16 panels far enough from the node use their own Laurent series.",
                         count(r.samples));
    return finish(std::move(r));
}

VerificationResult thinBoundary() {
    VerificationResult r;
    const FlowModel model = modelOf(thinWithBodyScene());
    if (model.field.vortexSheets.size() != 1 || model.field.panelBodies.size() != 1) {
        return unable("Expected an airfoil and a panel body.");
    }
    const VortexSheet& sheet = model.field.vortexSheets.front();
    const SourcePanels& body = model.field.panelBodies.front();
    double scale = 0.0;
    double sheetResidual = 0.0;
    double bodyResidual = 0.0;
    for (std::size_t i = 0; i < sheet.size(); ++i) {
        const Vec2 v = model.field.velocity(sheet.controlPoints[i]);
        sheetResidual = std::max(sheetResidual, std::abs(dot(v, sheet.normals[i])));
        scale = std::max(scale, length(v));
        ++r.samples;
    }
    for (std::size_t i = 0; i < body.size(); ++i) {
        const Vec2 v = model.field.velocity(body.controlPoints[i]);
        bodyResidual = std::max(bodyResidual, std::abs(dot(v, body.normals[i])));
        scale = std::max(scale, length(v));
        ++r.samples;
    }
    // Just off the sheet on either side: the normal velocity is continuous across it, the tangential
    // one jumps by γ.
    double jump = 0.0;
    for (std::size_t i = 0; i < sheet.size(); ++i) {
        // 10⁻⁷ of the panel's length off it: the velocity there differs from the limit by about that
        // fraction of γ.
        const Vec2 off = sheet.normals[i] * (1e-7 * sheet.lengths[i]);
        const Vec2 above = model.field.velocity(sheet.controlPoints[i] + off);
        const Vec2 below = model.field.velocity(sheet.controlPoints[i] - off);
        jump = std::max(jump, std::abs(dot(above - below, sheet.tangents[i]) - sheet.strengthAt(i)) / std::abs(sheet.strengthAt(i)));
    }
    // The airfoil alone: the body and the rest change its circulation.
    Scene alone = thinWithBodyScene();
    alone.elements.resize(2);
    const FlowModel aloneModel = modelOf(alone);
    r.comparisons = {{"Airfoil: max |v·n| / max|V| at the control points", num(sheetResidual / scale), "0"},
                     {"Source-panel circle: max |v·n| / max|V|", num(bodyResidual / scale), "0"},
                     {"Across the sheet, 10⁻⁷ panel lengths each side: max |Δv_t − γ| / |γ|", num(jump), "0, to about 10⁻⁷"},
                     {"Γ with the circle, the vortex and the wall image, and alone",
                      std::format("{:.6f}, {:.6f}", sheet.circulation, aloneModel.field.vortexSheets.front().circulation),
                      "they differ: the airfoil feels the rest"}};
    r.error = std::max(sheetResidual, bodyResidual) / scale;
    r.tolerance = k_exactTolerance * 10.0;
    r.errorLabel = "max |v·n| / max|V| at every control point of the airfoil and the body";
    r.note = "The airfoil, a source-panel circle, a vortex and its image in a wall: one dense system for the vortex and the source "
             "panels together, against the rest of the flow. A direct solve, so the condition holds to rounding at every "
             "control point.";
    if (jump > 1e-5 || std::abs(sheet.circulation - aloneModel.field.vortexSheets.front().circulation) < 1e-6) {
        r.error = inf;
        r.note += " The jump across the sheet is off, or the airfoil does not feel the rest.";
    }
    return finish(std::move(r));
}


// --- Free vortices --------------------------------------------------------------------------

Scene freeScene(std::vector<SceneElement> elements) {
    return withPlot({.elements = std::move(elements), .motion = {.freeVortices = true}}, [](PlotSettings& plot) {
        plot.streamlineDensity = 16;
        plot.showStagnationPoints = false;
        plot.showParticles = false;
    });
}

// Moves the vortices of `scene` on by `time` in `frames` frames, as the program does while it plays.
void play(Scene& scene, VortexMotion& motion, double time, int frames) {
    for (int i = 0; i < frames; ++i) motion.advance(scene, time / frames);
}

// Every vortex of a scene, those of its patches one by one.
std::vector<Vortex> everyVortex(const Scene& scene) {
    std::vector<Vortex> all;
    for (const SceneElement& element : scene.elements) {
        if (const auto* vortex = std::get_if<Vortex>(&element)) all.push_back(*vortex);
        const auto* patch = std::get_if<VortexPatch>(&element);
        if (patch == nullptr) continue;
        for (const Vec2 p : patchVortices(*patch)) all.push_back({.circulation = patch->circulation / patch->count, .position = p});
    }
    return all;
}

// What free vortices without walls or other elements conserve.
struct Conserved {
    Vec2 centre;         // sum Gamma z / sum Gamma
    double spread = 0.0; // sum Gamma |z|^2
    double energy = 0.0; // sum over pairs of Gamma_i Gamma_j ln r_ij; for point vortices only
};

Conserved conservedBy(const std::vector<Vortex>& vortices) {
    Conserved c;
    double total = 0.0;
    for (std::size_t i = 0; i < vortices.size(); ++i) {
        const Vortex& v = vortices[i];
        total += v.circulation;
        c.centre += v.position * v.circulation;
        c.spread += v.circulation * lengthSquared(v.position);
        for (std::size_t j = 0; j < i; ++j) c.energy += v.circulation * vortices[j].circulation * std::log(length(v.position - vortices[j].position));
    }
    c.centre = c.centre / total;
    return c;
}

Scene freePairScene() {
    return freeScene({Vortex{.circulation = 5.0, .position = {-0.8, 0.0}}, Vortex{.circulation = 2.0, .position = {0.8, 0.3}}});
}

VerificationResult freePair() {
    const Scene original = freePairScene();
    const Vortex a = std::get<Vortex>(original.elements[0]);
    const Vortex b = std::get<Vortex>(original.elements[1]);
    const double total = a.circulation + b.circulation;
    const double d = length(b.position - a.position);
    const Vec2 centre = (a.position * a.circulation + b.position * b.circulation) / total;
    const double period = 4.0 * pi * pi * d * d / total;

    VerificationResult r;
    r.tolerance = 1e-7;
    r.errorLabel = "max distance from the exact path / d";
    Scene scene = original;
    VortexMotion motion;
    motion.begin(scene);
    constexpr int stops = 40;
    double widest = 0.0;
    for (int k = 1; k <= stops; ++k) {
        play(scene, motion, period / stops, 8);
        const double angle = -2.0 * pi * k / stops; // clockwise, both circulations being positive
        const Vec2 now[] = {*anchorPoint(scene.elements[0]), *anchorPoint(scene.elements[1])};
        r.error = std::max({r.error, length(now[0] - centre - turned(a.position - centre, angle)) / d,
                            length(now[1] - centre - turned(b.position - centre, angle)) / d});
        widest = std::max(widest, std::abs(length(now[1] - now[0]) / d - 1.0));
        r.samples += 2;
    }
    r.comparisons = {{std::format("Vortex 1 after one turn, t = {}", num(motion.time())), vec(*anchorPoint(scene.elements[0])), vec(a.position)},
                     {"Vortex 2 after one turn", vec(*anchorPoint(scene.elements[1])), vec(b.position)},
                     {"max change of the distance between them / d", num(widest), "0"}};

    // Opposite circulations travel straight on, at right angles to the line between them.
    Scene dipole = freeScene({Vortex{.circulation = 4.0, .position = {-2.0, 0.5}}, Vortex{.circulation = -4.0, .position = {-2.0, -0.5}}});
    motion.begin(dipole);
    play(dipole, motion, 4.0, 200);
    const double speed = 4.0 / (2.0 * pi);
    const Vec2 moved = (*anchorPoint(dipole.elements[0]) - Vec2{-2.0, 0.5}) / 4.0;
    r.error = std::max(r.error, std::abs(length(moved) / speed - 1.0));
    ++r.samples;
    r.comparisons.push_back({"Speed of a pair ±Γ = 4 a distance 1 apart", num(length(moved)), num(speed)});
    r.note = std::format("The circulations 5 and 2 turn about their centre of vorticity {} for one full turn.", point(centre));
    return finish(std::move(r));
}

Scene freeWallScene() {
    return freeScene({SymmetryWall{.point = {0.0, -1.5}}, Vortex{.circulation = -6.0, .position = {-2.0, -0.7}}});
}

VerificationResult freeWall() {
    const Scene original = freeWallScene();
    VerificationResult r;
    r.tolerance = 1e-8;
    r.errorLabel = "max |distance moved − U t| / U t";
    const auto compare = [&r](std::string label, Scene scene, std::size_t vortex, double speed) {
        const Vec2 start = *anchorPoint(scene.elements[vortex]);
        VortexMotion motion;
        motion.begin(scene);
        play(scene, motion, 3.0, 180);
        const Vec2 moved = *anchorPoint(scene.elements[vortex]) - start;
        r.error = std::max(r.error, length(moved - Vec2{3.0 * speed, 0.0}) / (3.0 * std::abs(speed)));
        ++r.samples;
        r.comparisons.push_back({std::move(label), vec(moved / 3.0), vec({speed, 0.0})});
    };
    // The image, −Γ at 2a, carries it along: with Γ > 0 (clockwise) above a wall, to the left.
    compare("Velocity 0.8 above a wall, Γ = −6", original, 1, 6.0 / (4.0 * pi * 0.8));
    // In a channel of height H, at y above the lower wall: U = −Γ cot(πy/H) / 4H.
    const double height = 3.0;
    for (const double y : {0.6, 1.5, 2.1}) {
        const Scene channel = freeScene({SymmetryWall{.point = {0.0, -1.5}}, SymmetryWall{.point = {0.0, 1.5}},
                                         Vortex{.circulation = 3.0, .position = {0.0, -1.5 + y}}});
        const double speed = -3.0 / (4.0 * height) * std::cos(pi * y / height) / std::sin(pi * y / height);
        if (y == 1.5) { // midway: it stays put
            Scene scene = channel;
            VortexMotion motion;
            motion.begin(scene);
            play(scene, motion, 3.0, 180);
            const Vec2 moved = *anchorPoint(scene.elements[2]);
            r.error = std::max(r.error, length(moved));
            ++r.samples;
            r.comparisons.push_back({"Midway between two walls: distance moved", num(length(moved) < 1e-12 ? 0.0 : length(moved)), "0"});
        } else {
            compare(std::format("Velocity {} above the lower wall of a channel, H = 3, Γ = 3", num(y)), channel, 2, speed);
        }
    }
    return finish(std::move(r));
}

// Three vortices that meet at the origin at t = 3√2, all their distances shrinking alike.
Scene collapseScene() {
    constexpr double s = std::numbers::sqrt2;
    return freeScene({Vortex{.circulation = 2.0 * pi, .position = {-2.0 / 3.0, -s / 3.0}},
                      Vortex{.circulation = 2.0 * pi, .position = {4.0 / 3.0, -s / 3.0}},
                      Vortex{.circulation = -pi, .position = {4.0 / 3.0, -4.0 * s / 3.0}}});
}

VerificationResult freeCollapse() {
    const Scene original = collapseScene();
    const double end = 3.0 * std::sqrt(2.0);
    VerificationResult r;
    r.tolerance = 1e-5;
    r.errorLabel = "max |side(t) / side(0) − √(1 − t/3√2)|";
    Scene scene = original;
    VortexMotion motion;
    motion.begin(scene);
    const auto side = [](const Scene& s, std::size_t i, std::size_t j) { return length(*anchorPoint(s.elements[i]) - *anchorPoint(s.elements[j])); };
    constexpr int stops = 24;
    for (int k = 1; k < stops; ++k) {
        play(scene, motion, end / stops, 10);
        const double exact = std::sqrt(1.0 - static_cast<double>(k) / stops);
        for (std::size_t a = 0; a < 3; ++a) {
            const std::size_t b = (a + 1) % 3;
            const double share = side(scene, a, b) / side(original, a, b);
            r.error = std::max(r.error, std::abs(share - exact));
            ++r.samples;
            if (k == stops / 2 && a == 0) r.comparisons.push_back({"Vortices 1 and 2, halfway: distance / starting distance", num(share), num(exact)});
        }
    }
    play(scene, motion, 2.0 * end / stops, 20);
    if (!motion.collision()) return unable("The three vortices did not collide.");
    const double time = motion.time();
    const Vec2 meeting = motion.collision()->position;
    r.error = std::max({r.error, std::abs(time - end) / end, length(meeting)});
    r.samples += 2;
    r.comparisons.push_back({"Time of the collision", num(time), "3√2 = " + num(end)});
    r.comparisons.push_back({"Where they meet: distance from the origin", num(length(meeting)), "0"});
    r.comparisons.push_back({"Vortices in it", std::to_string(motion.collision()->elements.size()), "3"});
    if (motion.collision()->elements.size() != 3) r.error = inf;
    r.note = "The program calls it a collision when two of them are within 1/1000 of their starting distance.";
    return finish(std::move(r));
}

Scene freeFourScene() {
    return freeScene({Vortex{.circulation = 3.0, .position = {-1.2, 0.4}}, Vortex{.circulation = 2.0, .position = {0.9, 0.8}},
                      Vortex{.circulation = -1.5, .position = {0.3, -1.1}}, Vortex{.circulation = 4.0, .position = {1.6, -0.6}}});
}

VerificationResult freeConserved() {
    const Scene original = freeFourScene();
    const Conserved before = conservedBy(everyVortex(original));
    VerificationResult r;
    r.tolerance = 1e-7;
    r.errorLabel = "max change of a conserved quantity / its size";
    Scene scene = original;
    VortexMotion motion;
    motion.begin(scene);
    double travelled = 0.0;
    Conserved now = before;
    for (int k = 0; k < 200; ++k) {
        const Vec2 last = *anchorPoint(scene.elements[0]);
        play(scene, motion, 0.1, 5);
        travelled += length(*anchorPoint(scene.elements[0]) - last);
        now = conservedBy(everyVortex(scene));
        r.error = std::max({r.error, length(now.centre - before.centre), std::abs(now.spread / before.spread - 1.0), std::abs(now.energy - before.energy) / 10.0});
        r.samples += 3;
    }
    if (std::abs(motion.time() - 20.0) > 1e-9) return unable("The motion did not reach t = 20.");
    r.comparisons = {{"Centre of vorticity ΣΓz / ΣΓ at t = 20", vec(now.centre), vec(before.centre)},
                     {"ΣΓ|z|²", num(now.spread), num(before.spread)},
                     {"ΣΣ Γi Γj ln r_ij (energy)", num(now.energy), num(before.energy)}};
    r.note = std::format("Vortex 1 travelled {} on the way.", num(travelled));
    return finish(std::move(r));
}

Scene patchScene() { return freeScene({VortexPatch{.circulation = 2.0 * pi, .position = {0.0, 0.0}, .radius = 1.2, .count = 1000}}); }

VerificationResult patchFlow() {
    const Scene original = patchScene();
    const VortexPatch patch = std::get<VortexPatch>(original.elements[0]);
    const FlowField field = modelOf(original).field;
    const double radius = patch.radius;
    const double core = patchCore(patch);
    const double edge = patch.circulation / (2.0 * pi * radius);
    VerificationResult r;
    r.tolerance = 1e-2;
    r.errorLabel = "max |V − V_exact| / V at the edge";
    double outside = 0.0;
    for (int j = 0; j < k_gridRows; ++j) {
        for (int i = 0; i < k_gridColumns; ++i) {
            const Vec2 p = k_view.min + Vec2{k_view.size().x * i / (k_gridColumns - 1), k_view.size().y * j / (k_gridRows - 1)};
            const double d = length(p - patch.position);
            if (std::abs(d - radius) < core) continue; // the edge is blurred over the cores
            const Vec2 e = p - patch.position;
            const Vec2 exact = d > radius ? exactVortex(patch.circulation, patch.position, p)
                                          : Vec2{e.y, -e.x} * (patch.circulation / (2.0 * pi * radius * radius));
            const double error = length(field.velocity(p) - exact) / edge;
            r.error = std::max(r.error, error);
            if (d > radius) outside = std::max(outside, error);
            ++r.samples;
        }
    }
    const Vec2 in{0.5 * radius, 0.0};
    const Vec2 out{2.0 * radius, 0.0};
    r.comparisons = {velocityAt(field, in, {0.0, -0.5 * edge}), velocityAt(field, out, {0.0, -0.5 * edge})};

    // Free, it turns on the spot like a solid body: a quarter turn, clockwise.
    Scene scene = original;
    std::get<VortexPatch>(scene.elements[0]).count = 300;
    const std::vector<Vec2> before = patchVortices(std::get<VortexPatch>(scene.elements[0]));
    VortexMotion motion;
    motion.begin(scene);
    play(scene, motion, pi * pi * radius * radius / patch.circulation, 20);
    const std::vector<Vec2> after = patchVortices(std::get<VortexPatch>(scene.elements[0]));
    double angle = 0.0;
    int counted = 0;
    for (std::size_t i = 0; i < before.size(); ++i) {
        if (length(before[i]) > 0.6 * radius) continue;
        angle += std::atan2(cross(before[i], after[i]), dot(before[i], after[i]));
        ++counted;
    }
    angle /= counted;
    r.error = std::max(r.error, std::abs(angle / (-0.5 * pi) - 1.0));
    ++r.samples;
    r.comparisons.push_back({"Turned after a quarter period π²R²/Γ", std::format("{:.2f}°", angle / deg), "−90°"});
    r.note = std::format("{} grid nodes compared, all but those in the blurred edge, |r − R| < {}. Outside it the error is {}.",
                         count(r.samples - 1), num(core), num(outside));
    return finish(std::move(r));
}

Scene patchPairScene(double distance) {
    return freeScene({VortexPatch{.circulation = 2.0 * pi, .position = {-0.5 * distance, 0.0}, .radius = 0.5, .count = 100},
                      VortexPatch{.circulation = 2.0 * pi, .position = {0.5 * distance, 0.0}, .radius = 0.5, .count = 100}});
}
Scene patchMergeScene() { return patchPairScene(1.4); }

VerificationResult patchMerge() {
    const Scene original = patchMergeScene();
    VerificationResult r;
    r.tolerance = 1e-6;
    r.errorLabel = "max change of a conserved quantity / its size";
    const auto run = [&r](const Scene& start) {
        const double distance = length(*anchorPoint(start.elements[1]) - *anchorPoint(start.elements[0]));
        const Conserved before = conservedBy(everyVortex(start));
        Scene scene = start;
        VortexMotion motion;
        motion.begin(scene);
        double closest = distance;
        // One and a half turns of two point vortices in their place.
        const double time = 1.5 * pi * distance * distance;
        for (int k = 0; k < 24; ++k) {
            play(scene, motion, time / 24, 8);
            closest = std::min(closest, length(*anchorPoint(scene.elements[1]) - *anchorPoint(scene.elements[0])));
        }
        if (std::abs(motion.time() / time - 1.0) > 1e-9) return inf; // did not get there
        const Conserved now = conservedBy(everyVortex(scene));
        r.error = std::max({r.error, length(now.centre - before.centre), std::abs(now.spread / before.spread - 1.0)});
        r.samples += 2;
        return closest / distance;
    };
    const double near = run(original);
    const double far = run(patchPairScene(2.1));
    // Merged: the centroids of what were two patches come together.
    if (!(near < 0.5) || !(far > 0.95) || !std::isfinite(far)) r.error = inf;
    r.comparisons = {{"Centres 2.8 R apart: closest / starting distance", num(near), "< 0.5 (merge)"},
                     {"Centres 4.2 R apart: closest / starting distance", num(far), "≈ 1 (do not)"},
                     {"Change of the centre of vorticity and ΣΓ|z|²", num(r.error), "0"}};
    r.note = "Patches of 100 vortices each, for one and a half turns. The distance at which patches begin to merge, about 3.3 R, is known from "
             "computations, not from a formula.";
    return finish(std::move(r));
}

// --- The list -----------------------------------------------------------------------------

constexpr const char* k_foundations = "Foundations";
constexpr const char* k_elementary = "Elementary flows";
constexpr const char* k_superposition = "Superposition and bodies";
constexpr const char* k_walls = "Symmetry walls";
constexpr const char* k_forces = "Pressure and forces";
constexpr const char* k_lines = "Streamlines and equipotentials";
constexpr const char* k_tracers = "Particles and dye";
constexpr const char* k_panels = "Panel methods";
constexpr const char* k_thin = "Thin airfoils";
constexpr const char* k_free = "Free vortices";

const VerificationCheck k_checks[] = {
    {k_foundations, "Laplace's equation",
     "Potential flow is incompressible and irrotational: div V = 0 and curl V = 0 everywhere except at the singular points.",
     "Differentiate the velocity of a flow with every kind of element numerically, at 2,000 points.", mixedScene, laplace},
    {k_foundations, "Complex velocity is dF/dz",
     "W = u − iv is the derivative of the complex potential F = φ + iψ, so u = ∂φ/∂x = ∂ψ/∂y and v = ∂φ/∂y = −∂ψ/∂x "
     "(Cauchy–Riemann).",
     "Differentiate each element's F numerically and compare with the W the program uses for the velocity.", mixedScene,
     cauchyRiemann},
    {k_foundations, "Mass and circulation balance",
     "The volume flow out of any closed curve is the total source strength inside it, and the circulation around it is "
     "the total vortex strength inside it.",
     "Integrate v·n and v·t around six circles: around each element, around all of them and around none.", mixedScene,
     fluxAndCirculation},
    {k_foundations, "Superposition of every element",
     "The velocity of a sum of potential flows is the sum of their velocities.",
     "Compare every node of a flow with a uniform stream, a source, a sink, a vortex and a doublet with the five exact "
     "velocities added by hand.",
     mixedScene, superposition},
    {k_foundations, "Singular points stay finite",
     "A source, a vortex or a doublet has infinite velocity at its centre, so it must never be evaluated there: the "
     "velocity at the centre is that of the other elements.",
     "Read the velocity exactly at the centre of each element, and at the edge of a plate.", mixedScene, singularPoints},
    {k_foundations, "Turning or mirroring a scene",
     "The equations do not depend on the axes: turn every element about the origin and the flow turns with it; mirror "
     "them and it mirrors, with vortices and sector flows running the other way.",
     "Compare every node for three scenes (a wall, a channel and a sector, with every element), turned 33° and mirrored "
     "in the x axis.",
     inclinedWallScene, symmetries},
    {k_foundations, "Velocity integrates to φ and ψ",
     "dF = W dz, so φ(b) − φ(a) = ∫ V·dl along any path between the two points, and ψ(b) − ψ(a) = ∫ V·n ds is the volume "
     "flow across it.",
     "Integrate the velocity along five paths, two of them in a channel, and compare with the program's complex potential.",
     mixedScene, lineIntegrals},
    {k_foundations, "Bernoulli satisfies Euler's equation",
     "Steady inviscid flow obeys (V·∇)V = −∇p/ρ. Bernoulli's p + ½ρ|V|² = const is its integral when the flow is "
     "irrotational, so the pressure the program shows must drive the flow it shows.",
     "Differentiate the velocity and the Cp numerically at 2,000 points and compare both sides.", mixedScene, bernoulliEuler},

    {k_elementary, "Uniform flow",
     "V = V∞ (cos α, sin α) everywhere.", "Compare every node of the view for V∞ = 1, at α = 45° and α = 0°.", uniformScene,
     uniform},
    {k_elementary, "Source and sink",
     "V_r = Λ / 2πr, V_θ = 0: outwards for Λ > 0, inwards for Λ < 0.",
     "Compare every node for a source Λ = 2π at the origin and a sink Λ = −2π at (1, 0.5).", sourceSinkScene, sourceSink},
    {k_elementary, "Point vortex",
     "V_r = 0, V_θ = −Γ / 2πr: clockwise for Γ > 0 (Anderson's convention).",
     "Compare every node for Γ = 2π at the origin and Γ = −3 at (1, −0.5).", vortexScene, vortex},
    {k_elementary, "Doublet",
     "V_r = −μ cos(θ − β) / r², V_θ = −μ sin(θ − β) / r², with μ = κ / 2π.",
     "Compare every node for μ = 1 along x, and μ = 0.8 with its axis at β = 40°.", doubletScene, doublet},
    {k_elementary, "Flow in a corner",
     "F = V zⁿ with n = π / (θ₂ − θ₁): V_r = nV rⁿ⁻¹ cos nθ, V_θ = −nV rⁿ⁻¹ sin nθ, defined only inside the wedge.",
     "Compare every node for a 90° corner (n = 2) and a 90° wedge at 30° to 120°; the nodes outside must be masked.",
     cornerScene, corner},
    {k_elementary, "Flow around a plate edge",
     "The sector flow with walls at 0° and 360° (n = ½) is the flow around the edge of a semi-infinite flat plate; "
     "the speed grows as r^(−½) towards the edge.",
     "Compare every node, on both sides of the plate.", plateScene, plateEdge},

    {k_superposition, "Cylinder",
     "Uniform flow plus a doublet μ = V∞a² is the flow past a cylinder of radius a: "
     "V_r = V∞ (1 − a²/r²) cos θ, V_θ = −V∞ (1 + a²/r²) sin θ.",
     "Compare every node for a = 1, and for a = 0.7 in a stream V∞ = 2 at 30°; check that no flow crosses r = a.",
     cylinderScene, cylinder},
    {k_superposition, "Lifting cylinder",
     "Adding a vortex at the centre adds V_θ = −Γ / 2πr: faster over the top (|V| = 3V∞ for Γ = 2π) and slower "
     "underneath.",
     "Compare every node for a = 1, V∞ = 1, Γ = 2π.", liftingCylinderScene, liftingCylinder},
    {k_superposition, "Stagnation points on the cylinder",
     "The flow stops on the cylinder where sin θ = −Γ / 4πaV∞: at 0° and 180° without circulation, at 210° and 330° "
     "for Γ = 2π.",
     "Find the stagnation points the plot marks, for Γ = 0 and Γ = 2π.", liftingCylinderScene, cylinderStagnation},
    {k_superposition, "Stagnation points off the cylinder",
     "For Γ > 4πaV∞ the stagnation point leaves the cylinder and stands in the flow below it, at r = a (s + √(s² − 1)) with "
     "s = Γ / 4πaV∞, with its mirror inside. At Γ = 4πaV∞ the two meet at the bottom as a double root.",
     "Find the stagnation points for Γ = 6π and Γ = 4π.", offBodyStagnationScene, stagnationOffBody},
    {k_superposition, "Dividing streamlines",
     "Through a stagnation point run the streamlines that divide the flow: four at right angles at a simple point, six "
     "at 60° at a double one. Around a cylinder they all lie on ψ = 0.",
     "Trace the lines drawn when a stagnation point is clicked, on a cylinder, on a lifting cylinder, at a double point and "
     "between two equal sources (where they are the x and y axes).",
     liftingCylinderScene, dividingLines},
    {k_superposition, "Rankine oval",
     "A source and an equal sink in a uniform flow make a closed oval: the streamline ψ = 0, with stagnation points at "
     "x = ±√(b² + Λb/πV∞).",
     "Trace the body the way the surface-pressure view does, and check ψ at every point of it.", rankineOvalScene,
     rankineOval},
    {k_superposition, "Rankine half-body",
     "A source in a uniform flow makes an open body: the streamline ψ = Λ/2, starting Λ/2πV∞ upstream of the source "
     "and widening to Λ/V∞ far downstream.",
     "Trace the body and check ψ at every point of it.", halfBodyScene, halfBody},
    {k_superposition, "Source near a wall",
     "A wall is replaced by a mirror image of the source: the pair is the textbook solution, with no flow through the wall.",
     "Compare every node of the program's flow (the source, the wall and the image the program adds) with the source pair "
     "written out by hand.",
     sourceNearWallScene, sourceNearWall},

    {k_walls, "Inclined wall, every element",
     "A symmetry wall is a streamline: the velocity has no component normal to it anywhere along it.",
     "A wall at 25° with a uniform flow, a source, a vortex and a doublet; sample v·n along the wall.", inclinedWallScene,
     inclinedWall},
    {k_walls, "Corner of two walls",
     "Two walls at 90° need three images (−Γ, −Γ, +Γ for a vortex), and then close exactly.",
     "Compare the field with the four-vortex solution and sample v·n along both walls.", cornerWallsScene, cornerWalls},
    {k_walls, "Source in a channel",
     "Two parallel walls a distance h apart need two infinite rows of images, which sum to Λ/4h [coth π(z − z₀)/2h + "
     "coth π(z − z̄₀)/2h]. Half of the source's flow leaves each way, at speed Λ/2h far down the channel.",
     "Compare every node with the same sum in real form (sinh, cosh and sin only), the speed far down the channel, and "
     "v·n along both walls.",
     channelSourceScene, channelSource},
    {k_walls, "Inclined channel, every element",
     "The closed form of a channel is the limit of the series of images, for every kind of element.",
     "A channel at 25° with a uniform flow, a source, a vortex and a doublet: compare the flow with the direct sum over "
     "thousands of copies, and sample v·n along both walls.",
     inclinedChannelScene, inclinedChannel},
    {k_walls, "Corner of 60°, by conformal map",
     "ζ = z³ opens a 60° corner onto a half plane, where one image closes the flow, so the solution is known without any "
     "sum of images: W = (Λ/2π) 3z² [1/(ζ − ζ₀) + 1/(ζ − ζ̄₀)].",
     "Compare every node of a source and of a vortex with the program's five images, and sample v·n along both walls.",
     wedgeSourceScene, wedgeCorner},
    {k_walls, "Vortex in a channel",
     "A vortex midway between walls h apart has images of alternating sign, which sum to W = iΓ / (2h sinh(πz/h)). The speed "
     "on the wall is Γ/2h sech(πx/h), dying away within a few channel widths.",
     "Compare every node with the same sum in real form, and the speed along the wall with the secant.", channelVortexScene,
     channelVortex},

    {k_forces, "Pressure on a cylinder",
     "Bernoulli: Cp = 1 − |V|²/V∞² = 1 − (2 sin θ + Γ / 2πaV∞)² on the cylinder: 1 at the stagnation points, −3 at the "
     "top without circulation.",
     "Trace the surface and compare Cp at every point, with and without circulation.", surfacePressureScene,
     surfacePressure},
    {k_forces, "Pressure on the Rankine bodies",
     "The speed peaks at the top of an oval, at V∞ + (Λ/π) b / (b² + h²). On a half-body Cp depends only on the angle θ seen "
     "from the source, and the fastest speed is 1.26 V∞.",
     "Trace both surfaces and compare Cp at every point, and the lowest Cp.", halfBodyPressureScene, rankinePressure},
    {k_forces, "d'Alembert's paradox",
     "A closed body in steady, inviscid potential flow feels no drag.",
     "Integrate the surface pressure around a cylinder, a lifting cylinder and a Rankine oval.", dragScene, dAlembert},
    {k_forces, "Kutta–Joukowski lift",
     "The lift per unit span is L′ = ρ∞ V∞ Γ, so L′/q∞ = 2Γ/V∞, whatever the body's shape.",
     "Integrate the surface pressure for three lifting cylinders: at incidence, with negative Γ, and with Γ > 4πaV∞.",
     liftScene, kuttaJoukowski},
    {k_forces, "Forces from the far field",
     "Blasius' theorem gives the force from the flow on any curve around the body: F_x − iF_y = (iρ/2) ∮ W² dz = −ρ W∞ "
     "(ΣΛ + iΣΓ). So a net source feels −ρV∞Λ along the stream (Lagally) and circulation feels the Kutta–Joukowski lift.",
     "Integrate W² on a circle around four sets of elements. No surface is traced, so this is independent of the "
     "surface-pressure checks.",
     liftScene, blasius},
    {k_forces, "Forces along a parameter sweep",
     "Lift is linear in the circulation, L′/q∞ = 2Γ/V∞, the drag stays 0, and the stagnation points slide around the "
     "cylinder as sin θ = −Γ / 4πaV∞.",
     "Sweep Γ from −3π to 3π with the code behind the sweep export, and compare what it would write.", surfacePressureScene,
     sweepForces},

    {k_lines, "Uniform flow streamlines",
     "The streamlines of a uniform flow are straight lines along α, running downstream.",
     "Trace the lines the plot draws at α = 0° and 45°, and check every step's direction and every arrow.", uniformScene,
     uniformLines},
    {k_lines, "Source and sink streamlines are rays",
     "The streamlines of a source or a sink are straight rays from its centre: outwards for Λ > 0, inwards for Λ < 0.",
     "Trace the lines the plot draws for both signs, and check that each stays on its ray and runs the right way.",
     radialScene, radialLines},
    {k_lines, "Vortex streamlines are circles",
     "Around a point vortex the streamlines are the circles r = const, clockwise for Γ > 0 and counter-clockwise for Γ < 0.",
     "Trace the streamlines the plot draws, measure how far each strays from its starting radius, and check which way the "
     "arrows turn for both signs.",
     vortexScene, vortexCircles},
    {k_lines, "ψ is constant along streamlines",
     "A streamline is a line of constant ψ. Around a lifting cylinder ψ = V∞ (r − a²/r) sin θ + (Γ/2π) ln(r/a); in a 90° "
     "corner ψ = 2Vxy, so the streamlines are hyperbolas.",
     "Evaluate ψ along every traced line, in both flows and for lines kept from frame to frame during a sweep.",
     liftingCylinderScene, streamFunction},
    {k_lines, "Streamlines are evenly spaced",
     "Seeded by the method of Jobard and Lefer, lines stay at least half a separation d apart and leave no gap wider than d. "
     "In a uniform flow they are exactly d apart.",
     "Measure the spacing in a uniform flow at 30°, and the closest lines and the widest gap around a lifting cylinder.",
     liftingCylinderScene, evenSpacing},
    {k_lines, "Arrows show the flow direction",
     "The arrows on the streamlines must point along the local velocity, never upstream, and be evenly spaced along a line.",
     "Compare every arrow around a lifting cylinder with the velocity at its foot, and measure the spacing on straight lines.",
     liftingCylinderScene, arrows},
    {k_lines, "Equipotentials cross streamlines at 90°",
     "V = grad φ, so lines of constant φ are everywhere perpendicular to the flow.",
     "Trace the equipotential lines the plot draws around a cylinder; check the angle of every step and φ along each line.",
     equipotentialScene, equipotentials},

    {k_tracers, "Tracer particles move with the flow",
     "A particle at radius r around a vortex Γ turns at the angular speed Γ / 2πr², so its position at any time is known "
     "exactly. In any steady flow a particle stays on its streamline.",
     "Run the particle system for 6 s around a vortex, and past a cylinder, and compare the positions with the exact orbit "
     "and with ψ.",
     vortexScene, particles},
    {k_tracers, "Dye streaks are streamlines",
     "In a steady flow a streakline is the streamline through its emitter. In a uniform flow the dye is a distance V∞Δt "
     "apart for a release interval Δt, so the spacing shows the speed.",
     "Run the dye system in a uniform flow and past a lifting cylinder, and check positions, spacing and ψ along the streaks.",
     dyeScene, dyeStreaks},

    {k_panels, "Source panels on a cylinder",
     "Source sheets of strength λ around a circle in a stream give Cp = 1 − 4 sin²θ on it. Cut into N straight panels of "
     "constant strength, the 8-panel solution has λ/2πV∞ = 0.3765 on the panel facing the stream (Anderson's example).",
     "Solve 8, 9 and 40 panels, the last at 30° incidence off the origin, and compare Cp at every control point.",
     panelCylinderScene, panelCylinder},
    {k_panels, "Source panels on an ellipse",
     "The flow past an ellipse is the cylinder flow under the map z = ζ + k²/ζ: on the surface V = V∞ (a + b) |sin(η − α)| / "
     "√(a² sin²η + b² cos²η).",
     "A 4:1 ellipse at 20° to the stream with 32 to 256 panels: Cp at every control point, and the order of convergence.",
     panelEllipseScene, panelEllipse},
    {k_panels, "Source strengths",
     "A continuous source sheet on an ellipse that makes the exact flow outside has λ = −v·n of the uniform flow it leaves "
     "inside, (2V∞R cos α / a, 2V∞R sin α / b) with R = (a + b)/2. On a circle that is λ = −2V∞ cos(θ − α).",
     "Compare the strength of every panel of a circle and of a 4:1 ellipse, with 50 to 400 panels, and the order of "
     "convergence.",
     panelEllipseScene, panelStrengths},
    {k_panels, "Panel sums, near and far",
     "Each panel contributes W = (λ/2π) e^(−iθ) log((z − z₁)/(z − z₂)), θ the panel's direction. The program sums groups "
     "of 16 panels by Laurent series of their own where a point is far enough from them, and beyond two body radii one "
     "series for the whole body.",
     "Sum every panel directly at every node outside two bodies (a square and an ellipse) and compare.", panelBluffScene,
     panelSums},
    {k_panels, "Flow field around a panel body",
     "Away from the surface too the panel solution must approach the exact flow, F = V∞ (a + b) cosh(w − ξ₀ − iα) with "
     "z = c cosh w.",
     "Compare every node outside 1.25 times the ellipse with the exact velocity, for 50, 100 and 200 panels.",
     panelEllipseScene, panelField},
    {k_panels, "Lifting cylinder from source panels",
     "Source panels carry no circulation, but a vortex inside the body gives it some: around a circle that is the lifting "
     "cylinder, Cp = 1 − (2 sin θ + Γ/2πaV∞)² and L′ = ρV∞Γ.",
     "A vortex Γ = 2π inside a panel circle, with 64 to 256 panels: Cp at the control points and the lift from it.",
     panelLiftingScene, panelLifting},
    {k_panels, "No flow through the panels",
     "The strengths are chosen so that no fluid crosses any panel at its control point. A closed body adds no fluid "
     "(Σλs = 0) and, alone in a stream, feels no force (d'Alembert).",
     "Check v·n at every control point of a square and an ellipse that feel each other, and the force and Σλs of each "
     "alone.",
     panelBluffScene, panelBoundary},
    {k_panels, "Drawn outlines",
     "A drawn or imported body is the smooth curve through its points (a cubic spline), with N panels laid along it. Through "
     "points on an ellipse, that curve must be the ellipse, and its flow the ellipse's.",
     "Join 24 to 96 points on a 2:1 ellipse and measure how far the panels stray from it; then compare Cp with the exact "
     "ellipse for 50 to 400 panels.",
     drawnEllipseScene, panelOutline},
    {k_panels, "NACA 4-digit airfoils",
     "The NACA 4-digit sections are y = ±y_t(x) about the camber line, y_t = 5t (0.2969√x − 0.1260x − 0.3516x² + 0.2843x³ − "
     "0.1036x⁴). A closed body adds no fluid: Σλs = 0.",
     "Check the vertices of a NACA 0012 against the formula, and Σλs on a NACA 2412 at 5° for 50 to 200 panels.", nacaScene,
     panelAirfoil},
    {k_panels, "Bodies that are not star-shaped",
     "Panels sum the same way for any closed shape, concave or not: W = Σ (λ/2π) e^(−iθ) log((z − z₁)/(z − z₂)).",
     "A crescent, which no point inside it sees whole: check v·n at its control points and the velocity at every node "
     "outside against the panels summed directly.",
     crescentScene, panelConcave},

    {k_thin, "Flat plate: lift",
     "A flat plate in potential flow with the Kutta condition has Γ = πcV∞ sin α, so c_l = 2π sin α, lift slope 2π cos α, "
     "α_L0 = 0 and c_m,c/4 = 0. Thin-airfoil theory gives 2πα, the same to first order in α.",
     "Solve a vortex-sheet plate at 5° with 20 to 320 panels; measure c_l, the order, the lift slope, α_L0 and c_m, and c_l at "
     "2° against both formulas.",
     thinPlateScene, thinPlateLift},
    {k_thin, "Flat plate: vortex strength and Kutta condition",
     "On a flat plate γ(x) = 2V∞ sin α √((c − x)/x): infinite at the leading edge and 0 at the trailing edge, where the Kutta "
     "condition makes the flow leave smoothly.",
     "Compare γ at every vertex from x/c = 0.05 on, for 40 to 320 panels, and look at γ at and next to the trailing edge.",
     thinPlateScene, thinPlateStrength},
    {k_thin, "NACA 2412 mean line",
     "Thin-airfoil theory: A₀ = α − (1/π)∫ dz/dx dθ₀, Aₙ = (2/π)∫ dz/dx cos nθ₀ dθ₀, α_L0 = −(1/π)∫ dz/dx (cos θ₀ − 1) dθ₀ "
     "and c_m,c/4 = (π/4)(A₂ − A₁). For the NACA 2412: α_L0 = −2.08°, c_m,c/4 = −0.053.",
     "Compute the theory again by quadrature, then solve the camber line at 4° with 40 to 320 panels: α_L0 and c_m against "
     "the theory, and the order of convergence.",
     thinNacaScene, thinNaca},
    {k_thin, "Circular arc: the exact solution",
     "The Joukowski map turns the flow past a circle into the exact flow past a circular arc of camber h/c = ½ tan β: with the "
     "Kutta condition c_l = 2π sin(α + β)/cos β and α_L0 = −β.",
     "Solve an arc of 5% camber at 3° with 40 to 320 panels: c_l, α_L0 and the velocity at every node at least 0.1c from it, "
     "against the conformal map.",
     thinArcScene, thinArc},
    {k_thin, "Kutta–Joukowski lift and circulation",
     "Around the airfoil ∮ V·dl = −Γ (counter-clockwise), and the force from the far field (Blasius) is L′ = ρV∞Γ with no "
     "drag. Thin-airfoil theory's c_l = ∫ΔCp d(x/c) with ΔCp = 2γ/V∞ is the same lift to first order.",
     "Integrate V·dl and W² dz on two circles around a NACA 2412 camber line (inside and beyond the far-field series), and "
     "integrate ΔCp along the chord of a plate and of the NACA 2412.",
     thinNacaScene, thinKuttaJoukowski},
    {k_thin, "Vortex panel sums, near and far",
     "The velocity of a vortex sheet is the Biot–Savart integral W = (i/2π) ∫ γ(s) ds / (z − z(s)) along it.",
     "Integrate it numerically (64-point Gauss–Legendre on every panel) at every node of the view away from a NACA 2412 "
     "camber line, and compare with the program's closed form and far-field series.",
     thinNacaScene, thinSums},
    {k_thin, "No flow through the camber line",
     "γ is chosen so that no fluid crosses the camber line at any control point, together with the source panels of any "
     "body, in the flow of every other element. Across the sheet the normal velocity is continuous and the tangential one "
     "jumps by γ.",
     "An airfoil beside a source-panel circle, with a vortex and a wall: check v·n at every control point of both, the jump "
     "across the sheet, and that the airfoil's circulation changes with the others there.",
     thinWithBodyScene, thinBoundary},

    {k_free, "Two free vortices",
     "Each vortex drifts with the velocity of the others. Two keep their distance d and turn about their centre of vorticity "
     "once in 4π²d²/(Γ₁ + Γ₂); with Γ₂ = −Γ₁ they travel straight on at Γ/2πd.",
     "Play Γ = 5 and 2 for one full turn and compare both with the exact circles at 40 moments; then a pair Γ = ±4.",
     freePairScene, freePair},
    {k_free, "A free vortex and walls",
     "A vortex at a distance a from a wall is carried along it by its image at Γ/4πa. In a channel of height H, at y above the "
     "lower wall, all the images together give Γ cot(πy/H)/4H.",
     "Play a vortex above a wall and at three heights in a channel, for 3 units of time, and compare how far it got.",
     freeWallScene, freeWall},
    {k_free, "Three vortices that collide",
     "Three vortices with Γ₁Γ₂ + Γ₂Γ₃ + Γ₃Γ₁ = 0 and ΣΣ ΓiΓj r_ij² = 0 can meet in one point after a finite time T, every distance shrinking "
     "as √(1 − t/T). For this triangle T = 3√2, at the origin.",
     "Play Γ = 2π, 2π and −π and compare the triangle's sides at 23 moments, and the time and place of the collision.",
     collapseScene, freeCollapse},
    {k_free, "What free vortices conserve",
     "Without walls or other elements, the centre of vorticity ΣΓz/ΣΓ, ΣΓ|z|² and the energy ΣΣ ΓiΓj ln r_ij never change, "
     "however irregular the paths.",
     "Play four different vortices, whose paths are irregular, up to t = 20 and follow the three.", freeFourScene, freeConserved},
    {k_free, "Vortex patch",
     "A round patch of even vorticity (Rankine's vortex) has the flow of a point vortex outside, V_θ = −Γ/2πr, and turns like a "
     "solid body inside, V_θ = −Γr/2πR², once in 4π²R²/Γ.",
     "Compare a patch of 1,000 small vortices with that at every node of the view, except within a core of its edge; then "
     "let one of 300 turn for a quarter period.",
     patchScene, patchFlow},
    {k_free, "Merging patches",
     "Two equal patches turning the same way merge if their centres are closer than about 3.3 R; farther apart they go on "
     "circling. Either way the centre of vorticity and ΣΓ|z|² stay as they are.",
     "Play one pair 2.8 R apart and one 4.2 R apart; follow the distance between their centres and what is conserved.",
     patchMergeScene, patchMerge},
};

} // namespace

std::span<const VerificationCheck> verificationChecks() { return k_checks; }

} // namespace pfl
