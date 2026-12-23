#include "core3d/verification.hpp"

#include "core3d/dye.hpp"
#include "core3d/streamlines.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

namespace pfl::flow3d {
namespace {

constexpr double pi = std::numbers::pi;
constexpr double deg = pi / 180.0;
constexpr double k_exactTolerance = 1e-12; // closed form against closed form: only rounding separates them
constexpr double k_wingTolerance = 5e-3;   // a wing in a finite number of panels
constexpr Direction k_up{0.0, 0.5 * pi};

// --- Results ---------------------------------------------------------------------------------

std::string num(double x) {
    if (!std::isfinite(x)) return "—";
    if (std::abs(x) < 1e-12) return "0";
    if (std::abs(x) < 1e-4) return std::format("{:.1e}", x);
    return std::format("{:.6g}", x);
}

std::string vec(Vec3 v) { return std::format("({}, {}, {})", num(v.x), num(v.y), num(v.z)); }

// The largest error so far, and how many values it is the largest of.
struct Tally {
    double worst = 0.0;
    int samples = 0;

    void add(double error) {
        // A NaN must not pass for a small error.
        worst = std::isfinite(error) ? std::max(worst, std::abs(error)) : std::numeric_limits<double>::infinity();
        ++samples;
    }
    void add(double program, double exact, double scale) { add((program - exact) / scale); }
    void add(Vec3 program, Vec3 exact, double scale) { add(length(program - exact) / scale); }
};

VerificationResult finish(const Tally& tally, double tolerance, std::string label, std::vector<Comparison> comparisons, std::string note = {}) {
    return {.passed = std::isfinite(tally.worst) && tally.worst <= tolerance && tally.samples > 0,
            .error = tally.worst,
            .tolerance = tolerance,
            .errorLabel = std::move(label),
            .samples = tally.samples,
            .comparisons = std::move(comparisons),
            .note = std::move(note)};
}

VerificationResult unable(std::string why) { return {.error = std::numeric_limits<double>::infinity(), .note = std::move(why)}; }

// --- Flows -----------------------------------------------------------------------------------

Scene sceneOf(std::vector<SceneElement> elements) {
    Scene scene;
    scene.elements = std::move(elements);
    return scene;
}

// The nodes of a grid across the region shown.
std::vector<Vec3> gridNodes() {
    const Box3 box = ViewSettings{}.box;
    constexpr int nx = 25;
    constexpr int n = 17;
    std::vector<Vec3> nodes;
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                nodes.push_back({std::lerp(box.min.x, box.max.x, i / (nx - 1.0)), std::lerp(box.min.y, box.max.y, j / (n - 1.0)),
                                 std::lerp(box.min.z, box.max.z, k / (n - 1.0))});
            }
        }
    }
    return nodes;
}

// The program's velocity against the exact one on the grid, and at the points `shown`.
template <typename Exact>
VerificationResult compareVelocity(const Scene& scene, const Exact& exact, std::initializer_list<Vec3> shown) {
    const FlowModel model = buildFlowModel(scene);
    Tally tally;
    int skipped = 0;
    for (const Vec3 p : gridNodes()) {
        if (!model.field.inDomain(p) || model.field.singularDistance(p) < 0.05) {
            ++skipped;
            continue;
        }
        const Vec3 v = exact(p);
        tally.add(model.field.velocity(p), v, std::max(length(v), 1e-3));
    }
    std::vector<Comparison> comparisons;
    for (const Vec3 p : shown) comparisons.push_back({std::format("V at {}", vec(p)), vec(model.field.velocity(p)), vec(exact(p))});
    return finish(tally, k_exactTolerance, "max |V − V_exact| / |V_exact| on a grid across the region", std::move(comparisons),
                  skipped > 0 ? std::format("{} nodes behind a wall or beside a singular point were left out.", skipped) : std::string());
}

// The radial and polar velocity round a sphere or a doublet turned back into a vector: `d` is the axis, theta is
// measured from it.
Vec3 fromPolar(Vec3 r, Vec3 d, double radial, double polar) {
    const double distance = length(r);
    const Vec3 n = r / distance;
    const Vec3 across = d - n * dot(d, n); // -sin(theta) times the unit vector of growing theta
    const double sine = length(across);
    return n * radial - (sine > 0.0 ? across / sine : Vec3{}) * polar;
}

// --- Elementary flows ------------------------------------------------------------------------

Scene uniformScene() { return sceneOf({UniformFlow{1.5, {30.0 * deg, 20.0 * deg}}}); }
VerificationResult checkUniform() {
    const Vec3 v{1.5 * std::cos(20.0 * deg) * std::cos(30.0 * deg), 1.5 * std::cos(20.0 * deg) * std::sin(30.0 * deg), 1.5 * std::sin(20.0 * deg)};
    return compareVelocity(uniformScene(), [v](Vec3) { return v; }, {{0.0, 0.0, 0.0}, {3.0, -2.0, 1.0}});
}

constexpr double k_sourceStrength = 5.0;
constexpr Vec3 k_sourcePoint{0.3, -0.2, 0.1};
Scene sourceScene() { return sceneOf({PointSource{k_sourceStrength, k_sourcePoint}}); }
VerificationResult checkSource() {
    const auto exact = [](Vec3 p) {
        const Vec3 r = p - k_sourcePoint;
        const double d = length(r);
        return r / d * (k_sourceStrength / (4.0 * pi * d * d));
    };
    return compareVelocity(sourceScene(), exact, {{1.3, -0.2, 0.1}, {0.3, -0.2, 2.1}});
}

// The volume flow through a sphere, by the midpoint rule in cos(theta) and the angle round.
double flowThroughSphere(const FlowField& field, Vec3 centre, double radius) {
    constexpr int bands = 400;
    constexpr int around = 64;
    double flow = 0.0;
    for (int i = 0; i < bands; ++i) {
        const double c = 2.0 * (i + 0.5) / bands - 1.0;
        const double s = std::sqrt(1.0 - c * c);
        for (int k = 0; k < around; ++k) {
            const double a = 2.0 * pi * k / around;
            const Vec3 n{s * std::cos(a), s * std::sin(a), c};
            flow += dot(field.velocity(centre + n * radius), n);
        }
    }
    return flow * 4.0 * pi * radius * radius / (bands * around);
}
Scene fluxScene() { return sceneOf({UniformFlow{}, PointSource{5.0, {-1.0, 0.0, 0.0}}, PointSource{-2.0, {1.5, 0.5, 0.0}}}); }
VerificationResult checkFlux() {
    const FlowModel model = buildFlowModel(fluxScene());
    struct Case {
        const char* name;
        Vec3 centre;
        double radius;
        double exact;
    };
    constexpr std::array cases = {Case{"Sphere round the source", {-1.2, 0.1, 0.0}, 0.8, 5.0}, Case{"Sphere round the sink", {1.5, 0.3, 0.1}, 0.7, -2.0},
                                  Case{"Sphere round both", {0.0, 0.0, 0.0}, 3.0, 3.0}, Case{"Sphere round neither", {0.0, 0.0, 1.8}, 0.9, 0.0}};
    Tally tally;
    std::vector<Comparison> comparisons;
    for (const Case& c : cases) {
        const double flow = flowThroughSphere(model.field, c.centre, c.radius);
        tally.add(flow, c.exact, 5.0);
        comparisons.push_back({c.name, std::format("{:.5f}", flow), num(c.exact)});
    }
    return finish(tally, 1e-4, "max |flow − Λ enclosed| / 5", std::move(comparisons), "The surface integral is a sum over 25,600 patches of each sphere.");
}

constexpr double k_doubletStrength = 4.0;
constexpr Direction k_doubletAxis{40.0 * deg, 25.0 * deg};
Scene doubletScene() { return sceneOf({PointDoublet{k_doubletStrength, {}, k_doubletAxis}}); }
VerificationResult checkDoublet() {
    const Vec3 axis = k_doubletAxis.unit();
    const auto exact = [axis](Vec3 p) {
        const double r = length(p);
        const double cosine = dot(p, axis) / r;
        const double scale = k_doubletStrength / (4.0 * pi * r * r * r);
        return fromPolar(p, axis, -2.0 * scale * cosine, -scale * std::sqrt(std::max(1.0 - cosine * cosine, 0.0)));
    };
    return compareVelocity(doubletScene(), exact, {{1.0, 0.0, 0.0}, {0.0, 0.0, 2.0}});
}

constexpr double k_lineCirculation = 6.0;
Scene lineScene() { return sceneOf({VortexLine{k_lineCirculation, {0.0, 0.0, 0.2}, {}}}); }
VerificationResult checkVortexLine() {
    const auto exact = [](Vec3 p) {
        const double z = p.z - 0.2;
        const double r2 = p.y * p.y + z * z;
        return Vec3{0.0, -z, p.y} * (k_lineCirculation / (2.0 * pi * r2)); // right-handed about +x: up on the starboard side
    };
    return compareVelocity(lineScene(), exact, {{0.0, 1.0, 0.2}, {2.0, 0.0, 1.2}});
}

const VortexRing k_ring{.circulation = 3.0, .position = {0.2, 0.0, -0.1}, .axis = {35.0 * deg, 20.0 * deg}, .radius = 1.2};
Scene ringScene() { return sceneOf({k_ring}); }
VerificationResult checkRingAxis() {
    const FlowModel model = buildFlowModel(ringScene());
    const Vec3 axis = k_ring.axis.unit();
    Tally tally;
    std::vector<Comparison> comparisons;
    for (int i = -40; i <= 40; ++i) {
        const double s = 0.1 * i;
        const double exact = k_ring.circulation * 1.44 / (2.0 * std::pow(1.44 + s * s, 1.5));
        const Vec3 v = model.field.velocity(k_ring.position + axis * s);
        tally.add(v, axis * exact, exact);
        if (i == 0 || i == 12) comparisons.push_back({std::format("V along the axis, s = {}", num(s)), num(dot(v, axis)), num(exact)});
    }
    return finish(tally, k_exactTolerance, "max |V − V_exact| / |V_exact| along the axis", std::move(comparisons));
}
VerificationResult checkRingBiotSavart() {
    const FlowModel model = buildFlowModel(ringScene());
    const Vec3 axis = k_ring.axis.unit();
    // Two directions across the axis, found here rather than with the program's own.
    const Vec3 u = cross(axis, Vec3{0.0, 0.0, 1.0}) / length(cross(axis, Vec3{0.0, 0.0, 1.0}));
    const Vec3 v = cross(axis, u);
    constexpr int pieces = 3000;
    const auto exact = [&](Vec3 p) {
        Vec3 sum;
        for (int i = 0; i < pieces; ++i) {
            const double t = 2.0 * pi * i / pieces;
            const Vec3 r = p - (k_ring.position + (u * std::cos(t) + v * std::sin(t)) * k_ring.radius);
            const Vec3 along = (v * std::cos(t) - u * std::sin(t)) * (2.0 * pi * k_ring.radius / pieces);
            const double d = length(r);
            sum += cross(along, r) / (d * d * d);
        }
        return sum * (k_ring.circulation / (4.0 * pi));
    };
    Tally tally;
    std::vector<Comparison> comparisons;
    for (const double rho : {0.02, 0.5, 1.1, 1.2, 1.35, 2.5, 8.0}) {
        for (const double s : {-1.7, -0.3, 0.1, 0.8, 5.0}) {
            const Vec3 p = k_ring.position + axis * s + (u * 0.6 + v * 0.8) * rho;
            const Vec3 program = model.field.velocity(p);
            const Vec3 integral = exact(p);
            tally.add(program, integral, length(integral));
            if (s == 0.1 && (rho == 0.5 || rho == 1.35)) comparisons.push_back({std::format("V {} from the axis, 0.1 along it", num(rho)), vec(program), vec(integral)});
        }
    }
    return finish(tally, 1e-10, "max |V − V_integral| / |V_integral|", std::move(comparisons), "The integral is a sum over 3000 pieces of the ring, which converges to rounding.");
}

// Every element that has a single-valued potential near the points used, with a wing.
Scene mixedScene() {
    Wing wing{.position = {0.5, 0.0, 0.0}, .span = 3.0, .rootChord = 1.0, .tipChord = 0.6, .sweep = 20.0 * deg, .incidence = 5.0 * deg, .chordPanels = 4, .spanPanels = 12};
    return sceneOf({UniformFlow{1.0, {10.0 * deg, 4.0 * deg}}, PointSource{1.5, {-2.0, 0.6, 0.8}}, PointDoublet{1.0, {-1.5, -1.0, -0.8}, {0.3, 0.2}},
                    VortexLine{1.2, {0.0, 2.0, 1.5}, {0.2, 0.1}}, VortexRing{.circulation = 1.4, .position = {2.5, 1.0, -1.0}, .axis = {0.4, 0.6}, .radius = 0.5}, wing,
                    Body{.position = {-0.4, -2.3, 0.9}, .length = 1.4, .width = 0.6, .height = 0.5, .incidence = 8.0 * deg, .bank = 15.0 * deg, .heading = -12.0 * deg, .lengthPanels = 10, .roundPanels = 12}});
}
constexpr std::array k_probePoints = {Vec3{-3.0, 1.5, -1.0}, Vec3{-0.8, 0.4, 1.0}, Vec3{0.6, -0.9, -0.9}, Vec3{2.0, 0.3, 1.2}, Vec3{3.4, -1.8, 0.7}, Vec3{-2.6, -2.0, 2.0}};
VerificationResult checkPotential() {
    const FlowModel model = buildFlowModel(mixedScene());
    const FlowField& f = model.field;
    constexpr double h = 1e-4;
    constexpr std::array axes = {Vec3{h, 0.0, 0.0}, Vec3{0.0, h, 0.0}, Vec3{0.0, 0.0, h}};
    Tally tally;
    std::vector<Comparison> comparisons;
    for (const Vec3 p : k_probePoints) {
        const auto slope = [&](Vec3 e) { return (f.potential(p + e) - f.potential(p - e)) / (2.0 * h); };
        const Vec3 gradient{slope(axes[0]), slope(axes[1]), slope(axes[2])};
        const Vec3 v = f.velocity(p);
        tally.add(v, gradient, length(gradient));
        if (comparisons.size() < 2) comparisons.push_back({std::format("V and ∇φ at {}", vec(p)), vec(v), vec(gradient)});
    }
    return finish(tally, 1e-6, "max |V − ∇φ| / |∇φ|", std::move(comparisons), "The gradient is a central difference with a step of 1e-4.");
}
VerificationResult checkLaplace() {
    const FlowModel model = buildFlowModel(mixedScene());
    constexpr double h = 1e-4;
    Tally tally;
    double divergence = 0.0;
    double rotation = 0.0;
    for (const Vec3 p : k_probePoints) {
        const auto slope = [&](Vec3 e) { return (model.field.velocity(p + e) - model.field.velocity(p - e)) / (2.0 * h); };
        const Vec3 dx = slope({h, 0.0, 0.0});
        const Vec3 dy = slope({0.0, h, 0.0});
        const Vec3 dz = slope({0.0, 0.0, h});
        const double scale = std::max({length(dx), length(dy), length(dz)});
        const double div = (dx.x + dy.y + dz.z) / scale;
        const double curl = length({dy.z - dz.y, dz.x - dx.z, dx.y - dy.x}) / scale;
        tally.add(div);
        tally.add(curl);
        divergence = std::max(divergence, std::abs(div));
        rotation = std::max(rotation, curl);
    }
    return finish(tally, 1e-6, "max |∇·V| and |∇×V| over the largest velocity gradient", {{"Largest ∇·V", num(divergence), "0"}, {"Largest |∇×V|", num(rotation), "0"}},
                  "By central differences with a step of 1e-4, away from the elements.");
}

// --- Sphere and Rankine bodies ----------------------------------------------------------------

constexpr double k_sphereRadius = 1.0;
constexpr Direction k_sphereStream{25.0 * deg, 15.0 * deg};
Scene sphereAt(Direction stream) {
    return sceneOf({UniformFlow{1.0, stream}, PointDoublet{2.0 * pi * k_sphereRadius * k_sphereRadius * k_sphereRadius, {}, stream}});
}
Scene sphereScene() { return sphereAt(k_sphereStream); }
Scene straightSphereScene() { return sphereAt({}); }

Vec3 exactSphere(Vec3 p, Vec3 stream) {
    const double r = length(p);
    const double c = dot(p, stream) / r;
    const double s = std::sqrt(std::max(1.0 - c * c, 0.0));
    const double ratio = 1.0 / (r * r * r); // (R / r)^3
    return fromPolar(p, stream, (1.0 - ratio) * c, -(1.0 + 0.5 * ratio) * s);
}
VerificationResult checkSphere() {
    return compareVelocity(sphereScene(), [](Vec3 p) { return exactSphere(p, k_sphereStream.unit()); }, {{0.0, 0.0, 1.5}, {-2.0, 0.5, 0.0}});
}

std::vector<BodySurface> bodiesOf(const FlowModel& model) {
    const Box3 box = ViewSettings{}.box;
    return findBodies(model.field, findStagnationPoints(model.field, box, typicalSpeed(model.field, box)), box);
}

VerificationResult checkSphereSurface() {
    const std::vector<BodySurface> bodies = bodiesOf(buildFlowModel(sphereScene()));
    if (bodies.size() != 1 || !bodies[0].closed) return unable("The program did not find one closed body.");
    const Vec3 stream = k_sphereStream.unit();
    const BodySurface& body = bodies[0];
    Tally tally;
    double radius = 0.0;
    double lowest = 1.0;
    for (std::size_t i = 0; i < body.points.size(); ++i) {
        const double r = length(body.points[i]);
        const double c = dot(body.points[i], stream) / r;
        const double cp = pressureCoefficient(body.speeds[i], 1.0);
        tally.add(r, 1.0, 1.0);
        tally.add(cp, 1.0 - 2.25 * (1.0 - c * c), 2.25);
        radius = std::max(radius, std::abs(r - 1.0));
        lowest = std::min(lowest, cp);
    }
    return finish(tally, 2e-3, "max |r − R| / R and |Cp − Cp_exact| / 2.25 over the traced surface",
                  {{"Largest |r − R|", num(radius), "0"}, {"Lowest Cp", num(lowest), "-1.25"}, {"Front stagnation point", vec(body.front), vec(-stream)}, {"Rear stagnation point", vec(body.rear), vec(stream)}},
                  "The surface is made of streamlines traced from the front stagnation point.");
}
VerificationResult checkStagnation() {
    const std::vector<StagnationPoint> points = findStagnationPoints(buildFlowModel(sphereScene()).field, ViewSettings{}.box, 1.0);
    if (points.size() != 2) return unable(std::format("{} stagnation points were found, expected 2.", points.size()));
    const Vec3 stream = k_sphereStream.unit();
    Tally tally;
    std::vector<Comparison> comparisons;
    for (const StagnationPoint& p : points) {
        const Vec3 exact = dot(p.position, stream) > 0.0 ? stream : -stream;
        tally.add(p.position, exact, 1.0);
        comparisons.push_back({dot(p.position, stream) > 0.0 ? "Rear" : "Front", vec(p.position), vec(exact)});
    }
    return finish(tally, 1e-9, "max distance from the exact point / R", std::move(comparisons), "The program searches the whole region for points where V = 0.");
}
VerificationResult checkDAlembert() {
    const FlowField field = buildFlowModel(sphereScene()).field;
    constexpr int bands = 90;
    constexpr int around = 90;
    Vec3 force; // over q pi R^2
    Tally tally;
    double most = 0.0; // the push of the pressure alone, to compare it with
    for (int i = 0; i < bands; ++i) {
        const double c = 2.0 * (i + 0.5) / bands - 1.0;
        const double s = std::sqrt(1.0 - c * c);
        for (int k = 0; k < around; ++k) {
            const double a = 2.0 * pi * k / around;
            const Vec3 n{s * std::cos(a), s * std::sin(a), c};
            const double cp = pressureCoefficient(length(field.velocity(n)), 1.0);
            force += n * (-cp * 4.0 / (bands * around));
            most += std::abs(cp) * 4.0 / (bands * around);
        }
    }
    tally.add(length(force) / most);
    tally.samples = bands * around;
    return finish(tally, 1e-10, "|force| / the integral of |Cp|", {{"Force / (q∞ πR²)", vec(force), "(0, 0, 0)"}}, "The pressure at 8100 points of the sphere, added up.");
}
VerificationResult checkStokes() {
    const FlowModel model = buildFlowModel(straightSphereScene());
    const std::vector<Streamline> lines = computeStreamlines(model.field, {.box = ViewSettings{}.box}, 1.0);
    const auto psi = [](Vec3 p) {
        const double d = length(p);
        return 0.5 * (p.y * p.y + p.z * p.z) * (1.0 - 1.0 / (d * d * d));
    };
    Tally tally;
    double nearest = std::numeric_limits<double>::infinity();
    for (const Streamline& line : lines) {
        for (const Vec3 p : line.points) {
            tally.add(psi(p), psi(line.points.front()), 1.0);
            nearest = std::min(nearest, length(p));
        }
    }
    return finish(tally, 1e-4, "max change of Ψ along a streamline / (V∞ R²)", {{"Streamlines", std::to_string(lines.size()), "81"}, {"Largest change of Ψ", num(tally.worst), "0"}, {"Nearest to the centre", num(nearest), "1 or more"}},
                  "The lines are traced step by step with a Runge–Kutta method.");
}

Scene halfBodyScene() { return sceneOf({UniformFlow{}, PointSource{4.0 * pi, {-2.0, 0.0, 0.0}}}); }
VerificationResult checkHalfBody() {
    const std::vector<BodySurface> bodies = bodiesOf(buildFlowModel(halfBodyScene()));
    if (bodies.size() != 1 || bodies[0].closed) return unable("The program did not find one open body.");
    Tally tally;
    for (const Vec3 p : bodies[0].points) {
        const double r = std::hypot(p.y, p.z);
        const double cosine = (p.x + 2.0) / std::hypot(p.x + 2.0, r);
        tally.add(r, std::sqrt(2.0 * (1.0 + cosine)), 2.0);
    }
    const Vec3 last = bodies[0].points.back();
    const double r = std::hypot(last.y, last.z);
    const double cosine = (last.x + 2.0) / std::hypot(last.x + 2.0, r);
    return finish(tally, 5e-3, "max |r − r_exact| / 2 over the traced surface",
                  {{"Nose", vec(bodies[0].front), "(-3, 0, 0)"}, {std::format("Radius at x = {:.3g}", last.x), num(r), num(std::sqrt(2.0 * (1.0 + cosine)))}});
}
Scene ovoidScene() { return sceneOf({UniformFlow{}, PointSource{4.0, {-1.0, 0.0, 0.0}}, PointSource{-4.0, {1.0, 0.0, 0.0}}}); }
VerificationResult checkOvoid() {
    const std::vector<BodySurface> bodies = bodiesOf(buildFlowModel(ovoidScene()));
    if (bodies.size() != 1 || !bodies[0].closed) return unable("The program did not find one closed body.");
    // The half-length a solves (a² − 1)² = (Λ / πV) a, the half-height h solves h² = (Λ / πV) / √(h² + 1): by bisection.
    constexpr double k = 4.0 / pi;
    const auto solve = [](double low, double high, auto f) {
        for (int i = 0; i < 100; ++i) {
            const double middle = 0.5 * (low + high);
            (f(middle) > 0.0 ? high : low) = middle;
        }
        return 0.5 * (low + high);
    };
    const double a = solve(1.0, 5.0, [](double x) { return (x * x - 1.0) * (x * x - 1.0) - k * x; });
    const double h = solve(0.0, 5.0, [](double y) { return y * y * std::sqrt(y * y + 1.0) - k; });
    double height = 0.0;
    for (const Vec3 p : bodies[0].points) height = std::max(height, std::hypot(p.y, p.z));
    Tally tally;
    tally.add(-bodies[0].front.x, a, a);
    tally.add(bodies[0].rear.x, a, a);
    tally.add(height, h, h);
    return finish(tally, 2e-3, "max relative error of the half-length and the half-height", {{"Half-length", num(bodies[0].rear.x), num(a)}, {"Half-height", num(height), num(h)}});
}

// --- Vortices in a stream ----------------------------------------------------------------------

Scene corkscrewScene() { return sceneOf({UniformFlow{}, VortexLine{.circulation = 6.0}}); }
VerificationResult checkCorkscrew() {
    const std::vector<Streamline> lines = computeStreamlines(buildFlowModel(corkscrewScene()).field, {.box = ViewSettings{}.box}, 1.0);
    Tally tally;
    std::vector<Comparison> comparisons;
    for (const Streamline& line : lines) {
        const Vec3 first = line.points.front();
        const double r = std::hypot(first.y, first.z);
        if (r < 0.1 || line.points.size() < 2) continue;
        double angle = 0.0;
        for (std::size_t i = 1; i < line.points.size(); ++i) {
            const Vec3 a = line.points[i - 1];
            const Vec3 b = line.points[i];
            tally.add(std::hypot(b.y, b.z), r, r);
            angle += std::atan2(a.y * b.z - a.z * b.y, a.y * b.y + a.z * b.z);
        }
        const double pitch = 2.0 * pi * (line.points.back().x - first.x) / angle;
        const double exact = 4.0 * pi * pi * r * r / 6.0;
        tally.add(pitch, exact, exact);
        if (comparisons.size() < 2 && r < 1.5) comparisons.push_back({std::format("Pitch at r = {:.4g}", r), num(pitch), num(exact)});
    }
    return finish(tally, 1e-3, "max change of r / r, and max relative error of the pitch", std::move(comparisons));
}
Scene ringStreamScene() { return sceneOf({UniformFlow{}, VortexRing{.circulation = 5.0, .position = {}, .axis = {pi, 0.0}, .radius = 1.0}}); }
VerificationResult checkRingInStream() {
    const std::vector<StagnationPoint> points = findStagnationPoints(buildFlowModel(ringStreamScene()).field, ViewSettings{}.box, 1.0);
    if (points.size() != 2) return unable(std::format("{} stagnation points were found, expected 2.", points.size()));
    const double x = std::sqrt(std::pow(2.5, 2.0 / 3.0) - 1.0);
    Tally tally;
    std::vector<Comparison> comparisons;
    for (const StagnationPoint& p : points) {
        const Vec3 exact{std::copysign(x, p.position.x), 0.0, 0.0};
        tally.add(p.position, exact, 1.0);
        comparisons.push_back({p.position.x > 0.0 ? "Rear" : "Front", vec(p.position), vec(exact)});
    }
    return finish(tally, 1e-9, "max distance from the exact point / R", std::move(comparisons));
}
Scene dyeScene() {
    Scene scene = straightSphereScene();
    scene.rakes = {{.start = {-3.0, 0.0, -1.2}, .end = {-3.0, 0.0, 1.2}, .emitters = 7}};
    return scene;
}
VerificationResult checkDye() {
    const Scene scene = dyeScene();
    const FlowModel model = buildFlowModel(scene);
    std::vector<DyeEmitter> emitters;
    for (const Vec3 p : emitterPositions(scene.rakes[0])) emitters.push_back({p, 0});
    DyeSystem dye;
    dye.settings() = {.bounds = scene.view.box, .maxAge = 8.0, .releaseInterval = 0.05, .maxStepLength = 0.02};
    for (int i = 0; i < 300; ++i) {
        dye.step(1.0 / 60.0, emitters, [&](Vec3 p) { return model.field.velocity(p); }, [&](Vec3 p) { return model.field.inDomain(p); });
    }
    const auto psi = [](Vec3 p) {
        const double d = length(p);
        return 0.5 * (p.y * p.y + p.z * p.z) * (1.0 - 1.0 / (d * d * d));
    };
    Tally tally;
    double farthest = -3.0;
    for (std::size_t i = 0; i < dye.streaks().size(); ++i) {
        for (const auto& point : dye.streaks()[i].points) {
            tally.add(psi(point.pos), psi(emitters[i].position), 1.0);
            farthest = std::max(farthest, point.pos.x);
        }
    }
    return finish(tally, 1e-4, "max |Ψ − Ψ at the emitter| / (V∞ R²)", {{"Streaks", std::to_string(dye.streaks().size()), "7"}, {"Largest change of Ψ", num(tally.worst), "0"}, {"Front of the dye after 5 s", std::format("x = {:.3g}", farthest), "past the sphere"}});
}

// --- Walls -------------------------------------------------------------------------------------

Scene wallScene() { return sceneOf({PointSource{4.0, {0.0, 0.0, 0.0}}, SymmetryPlane{{0.0, 0.0, -1.0}, k_up}}); }
VerificationResult checkSourceAtWall() {
    const FlowField field = buildFlowModel(wallScene()).field;
    Tally tally;
    std::vector<Comparison> comparisons;
    for (int i = 0; i <= 40; ++i) {
        const double r = 0.1 * i;
        for (int k = 0; k < 6; ++k) {
            const double a = pi / 3.0 * k + 0.1;
            const Vec3 out{std::cos(a), std::sin(a), 0.0};
            const double exact = 4.0 * r / (2.0 * pi * std::pow(r * r + 1.0, 1.5));
            const Vec3 v = field.velocity(out * r + Vec3{0.0, 0.0, -1.0});
            tally.add(v, out * exact, 0.1);
            if (k == 0 && (i == 7 || i == 20)) comparisons.push_back({std::format("|V| on the wall, {} from the foot", num(r)), num(length(v)), num(exact)});
        }
    }
    return finish(tally, k_exactTolerance, "max |V − V_exact| / 0.1 on the wall", std::move(comparisons));
}
Scene vortexWallScene() { return sceneOf({VortexLine{3.0, {0.0, 0.2, 0.5}, {}}, SymmetryPlane{{0.0, 0.0, -1.0}, k_up}}); }
VerificationResult checkVortexAtWall() {
    const auto exact = [](Vec3 p) {
        const auto round = [&p](double circulation, double z0) {
            const double y = p.y - 0.2;
            const double z = p.z - z0;
            return Vec3{0.0, -z, y} * (circulation / (2.0 * pi * (y * y + z * z)));
        };
        return round(3.0, 0.5) + round(-3.0, -2.5);
    };
    return compareVelocity(vortexWallScene(), exact, {{0.0, 0.2, -1.0}, {1.0, -1.5, 0.0}});
}
Scene leakScene() {
    Scene scene = mixedScene();
    scene.elements.erase(scene.elements.begin() + 3); // a slanted vortex line cannot end on a wall
    scene.elements.push_back(SymmetryPlane{{0.0, 0.0, -2.0}, {20.0 * deg, 80.0 * deg}});
    return scene;
}
VerificationResult checkWallLeakage() {
    const Scene scene = leakScene();
    const FlowField field = buildFlowModel(scene).field;
    const SymmetryPlane& wall = std::get<SymmetryPlane>(scene.elements.back());
    const Vec3 n = wall.normal.unit();
    const Vec3 u = cross(n, Vec3{0.0, 1.0, 0.0}) / length(cross(n, Vec3{0.0, 1.0, 0.0}));
    const Vec3 v = cross(n, u);
    Tally tally;
    double across = 0.0;
    double fastest = 0.0;
    std::vector<double> through;
    for (int i = -15; i <= 15; ++i) {
        for (int k = -10; k <= 10; ++k) {
            const Vec3 velocity = field.velocity(wall.point + u * (0.25 * i) + v * (0.25 * k));
            fastest = std::max(fastest, length(velocity));
            through.push_back(dot(velocity, n));
        }
    }
    for (const double x : through) {
        tally.add(x / fastest);
        across = std::max(across, std::abs(x));
    }
    return finish(tally, k_exactTolerance, "max |V·n| / max |V| on the wall", {{"Largest |V·n|", num(across), "0"}, {"Largest |V| there", num(fastest), "any"}});
}
Scene cornerScene() {
    return sceneOf({PointSource{4.0, {0.5, 0.8, -0.6}}, SymmetryPlane{{0.0, 0.0, -1.5}, k_up}, SymmetryPlane{{0.0, 2.0, 0.0}, {-0.5 * pi, 0.0}}});
}
VerificationResult checkCorner() {
    // Mirrored in the floor, in the side wall and in both.
    const auto exact = [](Vec3 p) {
        Vec3 sum;
        for (const Vec3 at : {Vec3{0.5, 0.8, -0.6}, Vec3{0.5, 0.8, -2.4}, Vec3{0.5, 3.2, -0.6}, Vec3{0.5, 3.2, -2.4}}) {
            const Vec3 r = p - at;
            sum += r * (4.0 / (4.0 * pi * std::pow(length(r), 3.0)));
        }
        return sum;
    };
    return compareVelocity(cornerScene(), exact, {{0.0, 0.0, 0.0}, {0.5, 2.0, -1.5}});
}

// --- Wings -------------------------------------------------------------------------------------

Wing rectangle(double span, double alpha, int chordPanels, int spanPanels) {
    return {.span = span, .rootChord = 1.0, .tipChord = 1.0, .incidence = alpha, .chordPanels = chordPanels, .spanPanels = spanPanels};
}

Scene wingLeakScene() {
    Wing wing{.position = {-0.5, 0.0, 0.2}, .span = 4.0, .rootChord = 1.3, .tipChord = 0.6, .sweep = 25.0 * deg, .dihedral = 8.0 * deg, .incidence = 6.0 * deg, .twist = -3.0 * deg, .nacaCamber = 3};
    Wing tail{.position = {2.4, 0.0, 0.6}, .span = 1.6, .rootChord = 0.6, .tipChord = 0.4, .incidence = 1.0 * deg, .chordPanels = 4, .spanPanels = 12};
    return sceneOf({UniformFlow{1.0, {5.0 * deg, 0.0}}, wing, tail, SymmetryPlane{{0.0, 0.0, -1.2}, k_up}});
}
VerificationResult checkWingLeakage() {
    const FlowModel model = buildFlowModel(wingLeakScene());
    Tally tally;
    double worst = 0.0;
    for (std::size_t w = 0; w < model.wings.size(); ++w) {
        const VortexLattice& lattice = model.field.wings[w];
        for (std::size_t i = 0; i < lattice.controlPoints.size(); ++i) {
            const double through = dot(model.field.velocity(lattice.controlPoints[i]), lattice.normals[i]);
            tally.add(through);
            worst = std::max(worst, std::abs(through));
        }
    }
    return finish(tally, 1e-10, "max |V·n| / V∞ at the control points", {{"Largest |V·n|", num(worst), "0"}, {"Panels", std::to_string(tally.samples), "192"}},
                  "Two wings above the ground: the panels of both and of their images are solved together.");
}

Scene longWingScene() { return sceneOf({UniformFlow{}, rectangle(1000.0, 4.0 * deg, 6, 24)}); }
VerificationResult checkLongWing() {
    const WingLoads flat = buildFlowModel(longWingScene()).wingLoads.at(0);
    Wing cambered = rectangle(1000.0, 0.0, 16, 24);
    cambered.nacaCamber = 2;
    const WingLoads curved = buildFlowModel(sceneOf({UniformFlow{}, cambered})).wingLoads.at(0);
    // Thin-airfoil theory for the mean line z = m (2 p x − x²) / p² ahead of p and m (1 − 2p + 2 p x − x²) / (1 − p)²
    // behind it: c_l = 2 pi A0 + pi A1 with the coefficients of its slope, integrated here in theta.
    constexpr int n = 20'000;
    double a0 = 0.0;
    double a1 = 0.0;
    double a2 = 0.0;
    for (int i = 0; i < n; ++i) {
        const double theta = pi * (i + 0.5) / n;
        const double x = 0.5 * (1.0 - std::cos(theta));
        const double slope = 2.0 * 0.02 * (0.4 - x) / (x < 0.4 ? 0.16 : 0.36);
        a0 -= slope / n;
        a1 += 2.0 * slope * std::cos(theta) / n;
        a2 += 2.0 * slope * std::cos(2.0 * theta) / n;
    }
    const double flatExact = 2.0 * pi * std::sin(4.0 * deg);
    const double curvedExact = 2.0 * pi * a0 + pi * a1;
    const double momentExact = 0.25 * pi * (a2 - a1);
    const double flatLift = flat.stations[flat.stations.size() / 2].lift;
    const double curvedLift = curved.stations[curved.stations.size() / 2].lift;
    Tally tally;
    tally.add(flatLift, flatExact, flatExact);
    tally.add(curvedLift, curvedExact, curvedExact);
    tally.add(flat.moment, 0.0, flatExact);
    tally.add(curved.moment, momentExact, curvedExact);
    return finish(tally, k_wingTolerance, "max |error| of c_l in the middle of the span and of C_m, over c_l",
                  {{"Flat, α = 4°", num(flatLift), num(flatExact)}, {"NACA 24xx mean line, α = 0", num(curvedLift), num(curvedExact)}, {"C_m, flat", num(flat.moment), "0"}, {"C_m, NACA 24xx", num(curved.moment), num(momentExact)}});
}

Scene squareWingScene() { return sceneOf({UniformFlow{}, rectangle(2.0, 0.01, 8, 40)}); }
VerificationResult checkLiftSlope() {
    Tally tally;
    std::vector<Comparison> comparisons;
    for (const auto& [ratio, exact] : {std::pair{1.0, 1.4602}, std::pair{2.0, 2.4744}}) {
        const double slope = buildFlowModel(sceneOf({UniformFlow{}, rectangle(ratio, 0.01, 8, 40)})).wingLoads.at(0).lift / 0.01;
        tally.add(slope, exact, exact);
        comparisons.push_back({std::format("dC_L/dα, aspect ratio {}", num(ratio)), num(slope), num(exact)});
    }
    return finish(tally, k_wingTolerance, "max relative error of dC_L/dα", std::move(comparisons));
}

Scene ellipticalScene() {
    Wing wing = rectangle(8.0, 5.0 * deg, 6, 40);
    wing.planform = Planform::Elliptical;
    Scene scene = sceneOf({UniformFlow{}, wing});
    scene.view.box = {{-3.0, -5.0, -2.5}, {7.0, 5.0, 2.5}};
    return scene;
}
VerificationResult checkElliptical() {
    const WingLoads w = buildFlowModel(ellipticalScene()).wingLoads.at(0);
    const double ratio = 64.0 / (0.25 * pi * 8.0); // b² / S
    const double exact = w.lift * w.lift / (pi * ratio);
    Tally tally;
    tally.add(w.inducedDrag, exact, exact);
    return finish(tally, k_wingTolerance, "relative error of C_Di", {{"C_L", num(w.lift), "from the program"}, {"C_Di", num(w.inducedDrag), num(exact)}},
                  "Its drag comes from the forces on the panels.");
}

Scene circulationScene() { return sceneOf({UniformFlow{}, rectangle(4.0, 6.0 * deg, 6, 24)}); }
VerificationResult checkCirculation() {
    const FlowModel model = buildFlowModel(circulationScene());
    const WingLoads& w = model.wingLoads.at(0);
    Tally tally;
    std::vector<Comparison> comparisons;
    for (const std::size_t i : {std::size_t{3}, std::size_t{8}, std::size_t{12}, std::size_t{17}}) {
        const double y = w.stations[i].eta * 2.0;
        // Once round the section in the plane y = const, over the top along the stream.
        constexpr int n = 4000;
        constexpr double radius = 1.5;
        double round = 0.0;
        for (int k = 0; k < n; ++k) {
            const double t = 2.0 * pi * (k + 0.5) / n;
            const Vec3 p{0.25 + radius * std::sin(t), y, radius * std::cos(t)};
            round += dot(model.field.velocity(p), Vec3{std::cos(t), 0.0, -std::sin(t)}) * 2.0 * pi * radius / n;
        }
        tally.add(w.stations[i].circulation, round, w.stations[12].circulation);
        comparisons.push_back({std::format("Γ at y = {:.3g}", y), num(w.stations[i].circulation), num(round)});
    }
    return finish(tally, 1e-4, "max |Γ − ∮V·dl| / Γ in the middle", std::move(comparisons), "The loop is a circle of 1.5 chords round each section, in 4000 steps.");
}

Scene tandemScene() {
    Wing front = rectangle(5.0, 5.0 * deg, 6, 24);
    Wing rear{.position = {3.0, 0.4, 0.6}, .span = 2.0, .rootChord = 0.6, .tipChord = 0.6, .incidence = 1.0 * deg, .chordPanels = 4, .spanPanels = 14};
    front.position = {-1.0, 0.0, 0.0};
    return sceneOf({UniformFlow{}, front, rear});
}
VerificationResult checkWakeDrag() {
    const FlowModel model = buildFlowModel(tandemScene());
    double sum = 0.0;
    std::vector<Comparison> comparisons;
    for (const WingLoads& w : model.wingLoads) {
        const double area = w.shape.span * 0.5 * (w.shape.rootChord + w.shape.tipChord);
        sum += w.inducedDrag * area;
        comparisons.push_back({std::format("D/q∞ of wing #{}", w.element + 1), num(w.inducedDrag * area), ""});
    }
    comparisons.push_back({"Together", num(sum), num(model.wakeDragArea) + " (wake)"});
    Tally tally;
    tally.add(sum, model.wakeDragArea, model.wakeDragArea);
    tally.samples = static_cast<int>(model.wingLoads.size());
    return finish(tally, k_wingTolerance, "relative difference of the two drags", std::move(comparisons), "The program finds the two sides in different ways: pressures on the wings, and the flow far behind them.");
}

// --- Solid bodies ----------------------------------------------------------------------------

constexpr double k_spheroidAxis = 1.5;   // half the length ...
constexpr double k_spheroidRadius = 0.5; // ... and width
constexpr double k_spheroidAlpha = 15.0 * deg;

Scene solidSphereScene() {
    return sceneOf({UniformFlow{1.0, {20.0 * deg, 10.0 * deg}}, Body{.length = 2.0, .width = 2.0, .height = 2.0, .lengthPanels = 24, .roundPanels = 32}});
}
Scene spheroidScene() {
    return sceneOf({UniformFlow{}, Body{.length = 2.0 * k_spheroidAxis, .width = 2.0 * k_spheroidRadius, .height = 2.0 * k_spheroidRadius, .incidence = k_spheroidAlpha, .lengthPanels = 24, .roundPanels = 32}});
}

// How much fluid a prolate spheroid drags with it when it moves along its axis (first) and across it, over the fluid it
// displaces (Lamb, Art. 114).
std::pair<double, double> addedMass() {
    const double e = std::sqrt(1.0 - k_spheroidRadius * k_spheroidRadius / (k_spheroidAxis * k_spheroidAxis));
    const double logarithm = std::log((1.0 + e) / (1.0 - e));
    const double along = 2.0 * (1.0 - e * e) / (e * e * e) * (0.5 * logarithm - e);
    const double across = 1.0 / (e * e) - (1.0 - e * e) / (2.0 * e * e * e) * logarithm;
    return {along / (2.0 - along), across / (2.0 - across)};
}

// Cp at the control points against 1 - |w - (w . n) n|^2, with the exact normal n(p).
template <typename Exact, typename Normal>
VerificationResult compareSurface(const FlowModel& model, const Exact& w, const Normal& normal, double lowest) {
    const std::vector<SourcePanel>& panels = model.field.bodies.at(0).panels;
    const BodyLoads& loads = model.bodyLoads.at(0);
    double sum = 0.0;
    double worst = 0.0;
    std::vector<Comparison> comparisons;
    for (std::size_t i = 0; i < panels.size(); ++i) {
        const Vec3 n = normal(panels[i].centre);
        const double exact = 1.0 - lengthSquared(w - n * dot(w, n));
        const double program = 1.0 - lengthSquared(loads.velocities[i]);
        sum += (program - exact) * (program - exact);
        worst = std::max(worst, std::abs(program - exact));
        if (i % 193 == 100) comparisons.push_back({std::format("Cp at {}", vec(panels[i].centre)), num(program), num(exact)});
    }
    comparisons.push_back({"Lowest Cp", num(1.0 - loads.maxSpeed * loads.maxSpeed), num(lowest)});
    Tally tally{.worst = std::sqrt(sum / static_cast<double>(panels.size())), .samples = static_cast<int>(panels.size())};
    return finish(tally, 0.02, "root mean square error of Cp", std::move(comparisons),
                  std::format("The {} flat panels lie a little inside the true surface. The largest error, {:.3f}, is where they are the most uneven.", panels.size(), worst));
}
VerificationResult checkSolidSphere() {
    const FlowModel model = buildFlowModel(solidSphereScene());
    return compareSurface(model, model.field.freeStream * 1.5, [](Vec3 p) { return normalized(p); }, -1.25);
}
VerificationResult checkSpheroid() {
    const FlowModel model = buildFlowModel(spheroidScene());
    const Body& body = model.bodies.at(0);
    const auto [along, across] = addedMass();
    const Vec3 x = body.lengthAxis();
    const Vec3 z = body.heightAxis();
    const Vec3 w = x * ((1.0 + along) * std::cos(k_spheroidAlpha)) + z * ((1.0 + across) * std::sin(k_spheroidAlpha));
    const auto normal = [&](Vec3 p) {
        const double s = dot(p, x);
        return normalized(x * (s / (k_spheroidAxis * k_spheroidAxis)) + (p - x * s) / (k_spheroidRadius * k_spheroidRadius));
    };
    // The surface has points where its normal is at right angles to w: there the speed is all of |w|.
    return compareSurface(model, w, normal, 1.0 - lengthSquared(w));
}
VerificationResult checkMunk() {
    const BodyLoads loads = buildFlowModel(spheroidScene()).bodyLoads.at(0);
    const auto [along, across] = addedMass();
    const double exact = 2.0 / 3.0 * std::sin(2.0 * k_spheroidAlpha) * (across - along);
    Tally tally;
    tally.add(loads.moment, exact, exact);
    tally.add(loads.lift);
    tally.add(loads.drag);
    tally.add(loads.sideForce);
    return finish(tally, 0.01, "relative error of C_m, and |C_L|, |C_D|, |C_Y|",
                  {{"C_m", num(loads.moment), num(exact)}, {"C_L", num(loads.lift), "0"}, {"C_D", num(loads.drag), "0"}, {"C_Y", num(loads.sideForce), "0"}},
                  "C_m > 0 lifts the nose further: a long body in a stream is unstable without a tail.");
}
constexpr double k_longAlpha = 20.0 * deg;
Scene longFuselageScene() {
    Scene scene = sceneOf({UniformFlow{}, Body{.length = 30.0, .width = 1.0, .height = 1.0, .incidence = k_longAlpha, .lengthPanels = 24, .roundPanels = 32, .shape = BodyShape::Fuselage, .noseShare = 0.1, .tailShare = 0.15}});
    scene.view.box = {{-16.0, -4.0, -7.0}, {16.0, 4.0, 7.0}};
    scene.view.camera.frame(scene.view.box, 1.4);
    scene.view.seeds = SeedPattern::VerticalSheet;
    return scene;
}
VerificationResult checkLongFuselage() {
    const FlowModel model = buildFlowModel(longFuselageScene());
    const Body& body = model.bodies.at(0);
    const std::vector<SourcePanel>& panels = model.field.bodies.at(0).panels;
    const BodyLoads& loads = model.bodyLoads.at(0);
    Tally tally;
    std::vector<Comparison> comparisons;
    for (std::size_t i = 0; i < panels.size(); ++i) {
        const Vec3 p = panels[i].centre;
        if (std::abs(dot(p, body.lengthAxis())) > 3.0) continue; // the middle, more than 5 widths from the nose and the tail
        const double y = dot(p, body.widthAxis());
        const double z = dot(p, body.heightAxis());
        const double sine2 = y * y / (y * y + z * z); // of the angle from the lower side
        const double across = std::sin(k_longAlpha) * std::sin(k_longAlpha);
        const double exact = 1.0 - (1.0 - across) - 4.0 * across * sine2;
        const double program = 1.0 - lengthSquared(loads.velocities[i]);
        tally.add(program - exact);
        if (comparisons.size() < 5 && tally.samples % 4 == 1) comparisons.push_back({std::format("Cp at {:.0f}° round it", std::abs(std::atan2(y, -z)) / deg), num(program), num(exact)});
    }
    comparisons.push_back({"C_L", num(loads.lift), "0"});
    comparisons.push_back({"C_D", num(loads.drag), "0"});
    tally.add(loads.lift);
    tally.add(loads.drag);
    return finish(tally, 0.005, "max |Cp − exact|, and |C_L|, |C_D|", std::move(comparisons), "The nose and the tail are still felt a little in the middle.");
}
Scene bodyLeakScene() {
    return sceneOf({UniformFlow{}, Wing{.position = {0.0, 0.0, 0.9}, .span = 4.0, .incidence = 5.0 * deg, .chordPanels = 5, .spanPanels = 16},
                    Body{.position = {0.3, 0.2, 0.0}, .incidence = 6.0 * deg, .heading = 5.0 * deg}, PointSource{1.0, {-2.0, 0.5, -0.4}}, SymmetryPlane{{0.0, 0.0, -1.0}, k_up}});
}
VerificationResult checkBodyLeakage() {
    const FlowModel model = buildFlowModel(bodyLeakScene());
    Tally tally;
    double body = 0.0;
    double wing = 0.0;
    for (const SourcePanel& panel : model.field.bodies.at(0).panels) body = std::max(body, std::abs(dot(model.field.velocity(panel.centre), panel.normal)));
    const VortexLattice& lattice = model.field.wings.at(0);
    for (std::size_t i = 0; i < lattice.controlPoints.size(); ++i) wing = std::max(wing, std::abs(dot(model.field.velocity(lattice.controlPoints[i]), lattice.normals[i])));
    tally.add(body);
    tally.add(wing);
    tally.samples = static_cast<int>(model.field.bodies[0].panels.size() + lattice.controlPoints.size());
    return finish(tally, 1e-11, "max |V·n| / V∞ at the control points", {{"Largest |V·n| on the body", num(body), "0"}, {"Largest |V·n| on the wing", num(wing), "0"}},
                  "Every strength is found together: each surface feels the others and all the images in the wall.");
}

VerificationResult checkTurned() {
    const Scene scene = mixedScene();
    constexpr double turn = 50.0 * deg;
    const auto turned = [](Vec3 p) { return Vec3{p.x * std::cos(turn) - p.y * std::sin(turn), p.x * std::sin(turn) + p.y * std::cos(turn), p.z}; };
    Scene other = scene;
    std::get<UniformFlow>(other.elements[0]).direction.azimuth += turn;
    const auto turnElement = [&turned](Vec3& position, double& azimuth) {
        position = turned(position);
        azimuth += turn;
    };
    for (SceneElement& element : other.elements) {
        if (auto* source = std::get_if<PointSource>(&element)) source->position = turned(source->position);
        if (auto* doublet = std::get_if<PointDoublet>(&element)) turnElement(doublet->position, doublet->axis.azimuth);
        if (auto* line = std::get_if<VortexLine>(&element)) turnElement(line->position, line->axis.azimuth);
        if (auto* ring = std::get_if<VortexRing>(&element)) turnElement(ring->position, ring->axis.azimuth);
        if (auto* wing = std::get_if<Wing>(&element)) turnElement(wing->position, wing->heading);
        if (auto* body = std::get_if<Body>(&element)) turnElement(body->position, body->heading);
    }
    const FlowModel a = buildFlowModel(scene);
    const FlowModel b = buildFlowModel(other);
    Tally tally;
    for (const Vec3 p : k_probePoints) {
        const Vec3 v = turned(a.field.velocity(p));
        tally.add(b.field.velocity(turned(p)), v, length(v));
    }
    tally.add(b.wingLoads.at(0).lift, a.wingLoads.at(0).lift, a.wingLoads.at(0).lift);
    return finish(tally, 1e-10, "max relative difference of the velocities and of C_L",
                  {{"V, turned scene", vec(b.field.velocity(turned(k_probePoints[1]))), vec(turned(a.field.velocity(k_probePoints[1])))}, {"C_L of the wing", num(b.wingLoads.at(0).lift), num(a.wingLoads.at(0).lift)}},
                  "Theory here is the flow before it was turned.");
}

constexpr std::array k_checks = {
    VerificationCheck{"Elementary flows", "Uniform flow", "V = V∞ (cos ε cos α, cos ε sin α, sin ε) everywhere, with azimuth α and elevation ε.", "The velocity on a grid across the region.", uniformScene, checkUniform},
    VerificationCheck{"Elementary flows", "Point source", "V_r = Λ / (4πr²): the flow spreads evenly over spheres.", "The velocity on a grid across the region.", sourceScene, checkSource},
    VerificationCheck{"Elementary flows", "Flow through closed surfaces", "Gauss's theorem: the flow out of any closed surface is the sum of the strengths Λ inside it.", "Add up V·n over spheres round a source, a sink, both and neither, in a stream.", fluxScene, checkFlux},
    VerificationCheck{"Elementary flows", "Point doublet", "V_r = −μ cos θ / (2πr³), V_θ = −μ sin θ / (4πr³), with θ from its axis.", "The velocity on a grid across the region, for a tilted axis.", doubletScene, checkDoublet},
    VerificationCheck{"Elementary flows", "Straight vortex", "V_θ = Γ / (2πr) round the line, right-handed about its axis.", "The velocity on a grid across the region.", lineScene, checkVortexLine},
    VerificationCheck{"Elementary flows", "Vortex ring: on its axis", "V = ΓR² / (2 (R² + s²)^(3/2)) along the axis, at the distance s from the centre.", "The velocity at 81 points of the axis of a tilted ring.", ringScene, checkRingAxis},
    VerificationCheck{"Elementary flows", "Vortex ring: Biot–Savart law", "V = (Γ/4π) ∮ dl × r / r³ round the ring.", "The program uses elliptic integrals; compare them with the integral itself, near the ring and far from it.", ringScene, checkRingBiotSavart},
    VerificationCheck{"Elementary flows", "The velocity is the gradient of φ", "V = ∇φ in any potential flow.", "Differentiate the program's potential for a scene with every kind of element.", mixedScene, checkPotential},
    VerificationCheck{"Elementary flows", "No sources and no rotation in the fluid", "∇·V = 0 and ∇×V = 0 outside the elements (Laplace's equation).", "Differentiate the program's velocity for a scene with every kind of element.", mixedScene, checkLaplace},
    VerificationCheck{"Sphere and other bodies", "Sphere in a stream", "Uniform flow + doublet of strength 2πR³V∞: V_r = V∞ (1 − R³/r³) cos θ, V_θ = −V∞ (1 + R³/2r³) sin θ.", "The velocity on a grid across the region, for a slanted stream.", sphereScene, checkSphere},
    VerificationCheck{"Sphere and other bodies", "Stagnation points of the sphere", "The flow stops at the two ends of the diameter along the stream.", "Let the program search for them.", sphereScene, checkStagnation},
    VerificationCheck{"Sphere and other bodies", "Surface and pressure of the sphere", "The body is a sphere of radius R with Cp = 1 − (9/4) sin² θ: from 1 down to −1.25.", "Let the program find the body, and compare every point of its surface.", sphereScene, checkSphereSurface},
    VerificationCheck{"Sphere and other bodies", "No force on the sphere", "d'Alembert's paradox: a body in a steady potential flow without circulation has no drag and no lift.", "Add up the program's pressure over the sphere.", sphereScene, checkDAlembert},
    VerificationCheck{"Sphere and other bodies", "Streamlines past the sphere", "Stokes's stream function Ψ = ½V∞r² sin² θ (1 − R³/r³) is constant along a streamline.", "Follow Ψ along each line drawn.", straightSphereScene, checkStokes},
    VerificationCheck{"Sphere and other bodies", "Rankine half-body", "Uniform flow + source: the nose is √(Λ/4πV∞) ahead of the source, and the radius grows to twice that: r² = (Λ/2πV∞)(1 + cos θ).", "Compare every point of the surface the program finds.", halfBodyScene, checkHalfBody},
    VerificationCheck{"Sphere and other bodies", "Rankine ovoid", "Uniform flow + source and sink at ∓b: (a² − b²)² = (Λb/πV∞) a for the half-length a, h² √(h² + b²) = Λb/πV∞ for the half-height h.", "Compare the length and height of the body the program finds.", ovoidScene, checkOvoid},
    VerificationCheck{"Vortices and dye in a stream", "Corkscrew round a vortex", "Along a vortex the streamlines are helices of constant radius and pitch 4π²r²V∞/Γ.", "Measure the lines the program draws.", corkscrewScene, checkCorkscrew},
    VerificationCheck{"Vortices and dye in a stream", "Vortex ring against the stream", "The flow stops on the axis where ΓR² / (2 (R² + x²)^(3/2)) = V∞.", "Let the program search for the stagnation points.", ringStreamScene, checkRingInStream},
    VerificationCheck{"Vortices and dye in a stream", "Dye follows the streamlines", "In a steady flow a streak of dye lies on the streamline through its emitter, so Ψ is constant along it.", "Release dye ahead of the sphere for 5 seconds.", dyeScene, checkDye},
    VerificationCheck{"Walls", "Source above the ground", "On the ground V = Λr / (2π (r² + h²)^(3/2)), away from the point below the source.", "The velocity at 246 points of the ground.", wallScene, checkSourceAtWall},
    VerificationCheck{"Walls", "Vortex above the ground", "The flow is that of the vortex and of one turning the other way as far below the ground.", "The velocity on a grid across the region.", vortexWallScene, checkVortexAtWall},
    VerificationCheck{"Walls", "Two walls at right angles", "The flow is that of the source and its three images.", "The velocity on a grid across the region.", cornerScene, checkCorner},
    VerificationCheck{"Walls", "Nothing crosses a wall", "V·n = 0 all over a wall.", "Add a slanted wall to a stream, source, doublet, vortex ring, wing and body.", leakScene, checkWallLeakage},
    VerificationCheck{"Wings", "Nothing crosses a wing", "V·n = 0 on the wing, at the control point of every panel.", "A swept, tapered, twisted and cambered wing with a tail, above the ground.", wingLeakScene, checkWingLeakage},
    VerificationCheck{"Wings", "Circulation round a section", "∮V·dl round a section of the wing is its circulation Γ.", "Integrate the program's velocity round four sections.", circulationScene, checkCirculation},
    VerificationCheck{"Wings", "Very long wing: thin-airfoil theory", "Far from the tips c_l = 2π sin α for a flat section, and 2πA₀ + πA₁ for a cambered one, with C_m = (π/4)(A₂ − A₁) about the quarter chord.", "A wing of aspect ratio 1000.", longWingScene, checkLongWing},
    VerificationCheck{"Wings", "Lift slope of short wings", "Accurate solutions of lifting-surface theory for flat rectangular wings: 1.4602 for aspect ratio 1 and 2.4744 for 2.", "The lift at an incidence of 0.01 rad.", squareWingScene, checkLiftSlope},
    VerificationCheck{"Wings", "Elliptical wing: the least drag", "C_Di = C_L² / (π AR), the least a flat wing can have for its lift and span.", "An elliptical wing of span 8 at 5°.", ellipticalScene, checkElliptical},
    VerificationCheck{"Wings", "Drag in the wake", "The induced drag of all the wings is the energy left in their wakes, whatever they do to each other.", "Compare the drag from the panels with that from the wake, for one wing behind another.", tandemScene, checkWakeDrag},
    VerificationCheck{"Solid bodies", "Sphere made of panels", "On a sphere V = 1.5 (V∞ − (V∞·n) n), so Cp = 1 − (9/4) sin² θ, down to −1.25.", "Cp at the control point of each of 768 source panels.", solidSphereScene, checkSolidSphere},
    VerificationCheck{"Solid bodies", "Ellipsoid at an angle", "On an ellipsoid V = w − (w·n) n, with a constant w = Σ (1 + k_i) V∞,i along its axes; k_i is its added mass (Lamb).", "Cp at the control points of an ellipsoid three times as long as wide, at 15°.", spheroidScene, checkSpheroid},
    VerificationCheck{"Solid bodies", "A stream turns a long body", "There is no force on a body alone in a stream (d'Alembert), but Munk's moment: C_m = ⅔ sin 2α (k₂ − k₁).", "The loads on the same ellipsoid.", spheroidScene, checkMunk},
    VerificationCheck{"Solid bodies", "The middle of a long fuselage", "Far from its ends the stream along it stays V∞ cos α, and the one across makes the flow round a cylinder: Cp = sin² α (1 − 4 sin² θ). No force on the whole.", "Cp on the middle of a fuselage 30 times as long as wide, at 20°.", longFuselageScene, checkLongFuselage},
    VerificationCheck{"Solid bodies", "Nothing crosses a body", "V·n = 0 at the control point of every panel, of the body and of the wing beside it.", "A body below a wing, above the ground and behind a source.", bodyLeakScene, checkBodyLeakage},
    VerificationCheck{"Symmetry", "Turning the scene turns the flow", "Nothing depends on which way the axes point.", "Turn a scene with every kind of element by 50° about z.", mixedScene, checkTurned},
};

} // namespace

std::span<const VerificationCheck> verificationChecks() { return k_checks; }

} // namespace pfl::flow3d
