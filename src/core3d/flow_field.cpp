#include "core3d/flow_field.hpp"

#include "core/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <optional>

namespace pfl::flow3d {
namespace {

constexpr int k_newtonGrid = 12;        // starting points along the longest side of the box
constexpr int k_newtonGridWings = 8;    // ... with wings or bodies, which make every step dearer
constexpr int k_newtonSteps = 40;
constexpr double k_zeroSpeed = 1e-10;   // relative to the reference speed
constexpr double k_closeSpeed = 1e-3;   // likewise: from here on Newton's method needs the exact velocity
constexpr double k_samePoint = 1e-6;    // relative to the box's diagonal
constexpr double k_panelStep = 0.15;    // surfaceStep() beside a wing, relative to its panels ...
constexpr double k_wingStep = 0.1;      // ... and what the distance to it adds
constexpr double k_bodyPanelStep = 0.3; // the same beside a body, which has no edges to turn round
constexpr double k_bodyStep = 0.2;
constexpr double k_skin = 0.05;         // guidedVelocity(): thickness, relative to the body's panels
constexpr double k_deepest = 0.25;      // follows(): how far into a body, likewise
constexpr std::size_t k_maxPoints = 32; // more than this is a curve or surface of them, not points

template <typename Element>
bool singularAt(const Element& e, Vec3 p) {
    return flow3d::singularDistance(e, p) < k_singularRadius;
}

// Calls `visit` with every element that is singular somewhere.
template <typename Visit>
void forEachSingular(const FlowField& field, Visit&& visit) {
    for (const PointSource& e : field.sources) visit(e);
    for (const PointDoublet& e : field.doublets) visit(e);
    for (const VortexLine& e : field.lines) visit(e);
    for (const VortexRing& e : field.rings) visit(e);
}

Vec3 velocityWithoutBodies(const FlowField& field, Vec3 p) {
    Vec3 v = field.freeStream;
    forEachSingular(field, [&](const auto& e) {
        if (!singularAt(e, p)) v += flow3d::velocity(e, p);
    });
    for (const VortexLattice& e : field.wings) v += e.velocity(p);
    return v;
}

double potentialWithoutBodies(const FlowField& field, Vec3 p) {
    double phi = dot(field.freeStream, p);
    forEachSingular(field, [&](const auto& e) {
        if (!singularAt(e, p)) phi += flow3d::potential(e, p);
    });
    for (const VortexLattice& e : field.wings) phi += e.potential(p);
    return phi;
}

Gradient gradientWithoutBodies(const FlowField& field, Vec3 p) {
    Gradient g;
    forEachSingular(field, [&](const auto& e) {
        if (!singularAt(e, p)) g += flow3d::velocityGradient(e, p);
    });
    for (const VortexLattice& e : field.wings) g += e.velocityGradient(p);
    return g;
}

// True in a body, or on it or a wing or closer to them than their panels are long.
bool onSurface(const FlowField& field, Vec3 p) {
    if (std::ranges::any_of(field.bodies, [p](const SourcePanels& b) { return b.clearance(p) < b.panelSize; })) return true;
    return std::ranges::any_of(field.wings, [p](const VortexLattice& l) {
        return l.distance(p) < l.panelSize &&
               std::ranges::any_of(l.controlPoints, [&](Vec3 q) { return length(p - q) < l.panelSize; });
    });
}

std::optional<Vec3> newton(const FlowField& field, Vec3 p, const Box3& box, double referenceSpeed) {
    const double maxStep = 0.1 * box.diagonal();
    const double bounds = 1.5 * box.diagonal();
    Vec3 v = field.quickVelocity(p);
    bool exact = false;
    for (int i = 0; i < k_newtonSteps; ++i) {
        if (!exact && length(v) <= k_closeSpeed * referenceSpeed) {
            exact = true;
            v = field.velocity(p);
        }
        const std::optional<Vec3> step = solve(exact ? field.velocityGradient(p) : field.quickVelocityGradient(p), v);
        if (!step) return std::nullopt;
        const double size = length(*step);
        p -= size > maxStep ? *step * (maxStep / size) : *step;
        if (!isFinite(p) || length(p - box.center()) > bounds) return std::nullopt;
        v = exact ? field.velocity(p) : field.quickVelocity(p);
        if (exact && length(v) <= k_zeroSpeed * referenceSpeed) return p;
    }
    return std::nullopt;
}

} // namespace

Vec3 FlowField::velocity(Vec3 p) const {
    Vec3 v = velocityWithoutBodies(*this, p);
    for (const SourcePanels& e : bodies) v += e.velocity(p);
    return v;
}

Vec3 FlowField::velocityWithout(std::size_t body, Vec3 p) const {
    Vec3 v = velocityWithoutBodies(*this, p);
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        if (i != body) v += bodies[i].velocity(p);
    }
    return v;
}

Vec3 FlowField::quickVelocity(Vec3 p) const {
    Vec3 v = velocityWithoutBodies(*this, p);
    for (const SourcePanels& e : bodies) v += e.quickVelocity(p);
    return v;
}

double FlowField::potential(Vec3 p) const {
    double phi = potentialWithoutBodies(*this, p);
    for (const SourcePanels& e : bodies) phi += e.potential(p);
    return phi;
}

double FlowField::quickPotential(Vec3 p) const {
    double phi = potentialWithoutBodies(*this, p);
    for (const SourcePanels& e : bodies) phi += e.quickPotential(p);
    return phi;
}

Gradient FlowField::velocityGradient(Vec3 p) const {
    Gradient g = gradientWithoutBodies(*this, p);
    for (const SourcePanels& e : bodies) g += e.velocityGradient(p);
    return g;
}

Gradient FlowField::quickVelocityGradient(Vec3 p) const {
    Gradient g = gradientWithoutBodies(*this, p);
    for (const SourcePanels& e : bodies) g += e.quickVelocityGradient(p);
    return g;
}

bool FlowField::inDomain(Vec3 p, double tolerance) const {
    return std::ranges::all_of(walls, [&](const SymmetryPlane& wall) { return wall.distance(p) >= -tolerance; }) &&
           std::ranges::all_of(bodies, [&](const SourcePanels& body) { return body.clearance(p) >= -tolerance; });
}

Vec3 FlowField::guidedVelocity(Vec3 p) const {
    Vec3 v = quickVelocity(p);
    for (const SourcePanels& body : bodies) {
        const double skin = k_skin * body.panelSize;
        if (body.clearance(p) >= skin) continue;
        const SourcePanels::Nearest near = body.nearest(p);
        const double through = dot(v, near.normal);
        if (near.height >= 0.0) {
            v -= near.normal * (std::min(through, 0.0) * (1.0 - near.height / skin));
        } else {
            // Inside, the flow along the surface is still that outside it; the flow through it is not.
            v -= near.normal * through;
            v += near.normal * (length(v) * std::min(-near.height / skin, 1.0));
        }
    }
    return v;
}

bool FlowField::follows(Vec3 p, double wallTolerance) const {
    return std::ranges::all_of(walls, [&](const SymmetryPlane& wall) { return wall.distance(p) >= -wallTolerance; }) &&
           std::ranges::all_of(bodies, [&](const SourcePanels& body) { return body.clearance(p) >= -k_deepest * body.panelSize; });
}

double FlowField::singularDistance(Vec3 p) const {
    double nearest = std::numeric_limits<double>::infinity();
    forEachSingular(*this, [&](const auto& e) { nearest = std::min(nearest, flow3d::singularDistance(e, p)); });
    return nearest;
}

double FlowField::surfaceStep(Vec3 p) const {
    double step = std::numeric_limits<double>::infinity();
    for (const VortexLattice& e : wings) step = std::min(step, k_panelStep * e.panelSize + k_wingStep * e.distance(p));
    for (const SourcePanels& e : bodies) step = std::min(step, k_bodyPanelStep * e.panelSize + k_bodyStep * std::max(e.clearance(p), 0.0));
    return step;
}

double typicalSpeed(const FlowField& field, const Box3& box, int gridSize) {
    if (field.empty()) return 0.0;
    const Vec3 size = box.size();
    const auto n = static_cast<std::size_t>(gridSize);
    std::vector<double> speeds(n * n * n, -1.0);
    parallelFor(speeds.size(), 32, [&](std::size_t begin, std::size_t end) {
        for (std::size_t q = begin; q < end; ++q) {
            const auto at = [&](std::size_t index) { return (static_cast<double>(index) + 0.5) / gridSize; };
            const Vec3 p = box.min + Vec3{size.x * at(q % n), size.y * at(q / n % n), size.z * at(q / (n * n))};
            if (field.inDomain(p)) speeds[q] = length(field.quickVelocity(p));
        }
    });
    std::erase_if(speeds, [](double speed) { return !(std::isfinite(speed) && speed >= 0.0); });
    if (speeds.empty()) return 0.0;
    const auto middle = speeds.begin() + static_cast<std::ptrdiff_t>(speeds.size() / 2);
    std::ranges::nth_element(speeds, middle);
    return *middle;
}

std::vector<StagnationPoint> findStagnationPoints(const FlowField& field, const Box3& box, double referenceSpeed) {
    if (!(referenceSpeed > 0.0) || !field.singular()) return {};

    std::vector<Vec3> starts;
    // Where one element alone would stop the free stream. These find bodies much smaller than the grid.
    if (const double stream = length(field.freeStream); stream > 0.0) {
        const Vec3 along = field.freeStream / stream;
        const auto add = [&](Vec3 centre, double distance) {
            starts.push_back(centre + along * distance);
            starts.push_back(centre - along * distance);
        };
        for (const PointSource& e : field.sources) {
            add(e.position, std::sqrt(std::abs(e.strength) / (4.0 * std::numbers::pi * stream)));
        }
        for (const PointDoublet& e : field.doublets) add(e.position, sphereRadius(std::abs(e.strength), stream));
        for (const VortexRing& e : field.rings) {
            // On its axis the flow is Gamma R^2 / (2 (R^2 + z^2)^(3/2)).
            const double z2 = std::pow(0.5 * std::abs(e.circulation) * e.radius * e.radius / stream, 2.0 / 3.0) - e.radius * e.radius;
            if (z2 > 0.0) add(e.position, std::sqrt(z2));
        }
    }
    const Vec3 size = box.size();
    const double spacing = std::max({size.x, size.y, size.z}) / (field.wings.empty() && field.bodies.empty() ? k_newtonGrid : k_newtonGridWings);
    const auto count = [spacing](double side) { return std::max(1, static_cast<int>(std::lround(side / spacing))); };
    const int nx = count(size.x);
    const int ny = count(size.y);
    const int nz = count(size.z);
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                starts.push_back(box.min + Vec3{size.x * (i + 0.5) / nx, size.y * (j + 0.5) / ny, size.z * (k + 0.5) / nz});
            }
        }
    }

    std::vector<std::optional<Vec3>> found(starts.size());
    parallelFor(starts.size(), 32, [&](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) found[i] = newton(field, starts[i], box, referenceSpeed);
    });

    const double tolerance = k_samePoint * box.diagonal();
    std::vector<StagnationPoint> points;
    for (const std::optional<Vec3>& p : found) {
        if (!p || !box.contains(*p) || !field.inDomain(*p, tolerance) || onSurface(field, *p)) continue;
        if (std::ranges::any_of(points, [&](const StagnationPoint& q) { return length(q.position - *p) < tolerance; })) continue;
        if (points.size() == k_maxPoints) return {};
        points.push_back({*p, eigen(field.velocityGradient(*p)), std::nullopt});
    }
    return points;
}

} // namespace pfl::flow3d
