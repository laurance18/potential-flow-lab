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
constexpr int k_newtonGridWings = 8;    // ... with wings, which make every step dearer
constexpr int k_newtonSteps = 40;
constexpr double k_zeroSpeed = 1e-10;   // relative to the reference speed
constexpr double k_samePoint = 1e-6;    // relative to the box's diagonal
constexpr double k_panelStep = 0.15;    // wingStep() beside a wing, relative to its panels ...
constexpr double k_wingStep = 0.1;      // ... and what the distance to it adds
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

// True on a wing or closer to it than its panels are long.
bool onWing(const FlowField& field, Vec3 p) {
    return std::ranges::any_of(field.wings, [p](const VortexLattice& l) {
        return l.distance(p) < l.panelSize &&
               std::ranges::any_of(l.controlPoints, [&](Vec3 q) { return length(p - q) < l.panelSize; });
    });
}

std::optional<Vec3> newton(const FlowField& field, Vec3 p, const Box3& box, double referenceSpeed) {
    const double maxStep = 0.1 * box.diagonal();
    const double bounds = 1.5 * box.diagonal();
    Vec3 v = field.velocity(p);
    for (int i = 0; i < k_newtonSteps; ++i) {
        const std::optional<Vec3> step = solve(field.velocityGradient(p), v);
        if (!step) return std::nullopt;
        const double size = length(*step);
        p -= size > maxStep ? *step * (maxStep / size) : *step;
        if (!isFinite(p) || length(p - box.center()) > bounds) return std::nullopt;
        v = field.velocity(p);
        if (length(v) <= k_zeroSpeed * referenceSpeed) return p;
    }
    return std::nullopt;
}

} // namespace

Vec3 FlowField::velocity(Vec3 p) const {
    Vec3 v = freeStream;
    forEachSingular(*this, [&](const auto& e) {
        if (!singularAt(e, p)) v += flow3d::velocity(e, p);
    });
    for (const VortexLattice& e : wings) v += e.velocity(p);
    return v;
}

double FlowField::potential(Vec3 p) const {
    double phi = dot(freeStream, p);
    forEachSingular(*this, [&](const auto& e) {
        if (!singularAt(e, p)) phi += flow3d::potential(e, p);
    });
    for (const VortexLattice& e : wings) phi += e.potential(p);
    return phi;
}

Gradient FlowField::velocityGradient(Vec3 p) const {
    Gradient g;
    forEachSingular(*this, [&](const auto& e) {
        if (!singularAt(e, p)) g += flow3d::velocityGradient(e, p);
    });
    for (const VortexLattice& e : wings) g += e.velocityGradient(p);
    return g;
}

bool FlowField::inDomain(Vec3 p, double tolerance) const {
    return std::ranges::all_of(walls, [&](const SymmetryPlane& wall) { return wall.distance(p) >= -tolerance; });
}

double FlowField::singularDistance(Vec3 p) const {
    double nearest = std::numeric_limits<double>::infinity();
    forEachSingular(*this, [&](const auto& e) { nearest = std::min(nearest, flow3d::singularDistance(e, p)); });
    return nearest;
}

double FlowField::wingStep(Vec3 p) const {
    double step = std::numeric_limits<double>::infinity();
    for (const VortexLattice& e : wings) step = std::min(step, k_panelStep * e.panelSize + k_wingStep * e.distance(p));
    return step;
}

double typicalSpeed(const FlowField& field, const Box3& box, int gridSize) {
    if (field.empty()) return 0.0;
    std::vector<double> speeds;
    const Vec3 size = box.size();
    for (int k = 0; k < gridSize; ++k) {
        for (int j = 0; j < gridSize; ++j) {
            for (int i = 0; i < gridSize; ++i) {
                const Vec3 p = box.min + Vec3{size.x * (i + 0.5) / gridSize, size.y * (j + 0.5) / gridSize, size.z * (k + 0.5) / gridSize};
                if (!field.inDomain(p)) continue;
                const double speed = length(field.velocity(p));
                if (std::isfinite(speed)) speeds.push_back(speed);
            }
        }
    }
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
    const double spacing = std::max({size.x, size.y, size.z}) / (field.wings.empty() ? k_newtonGrid : k_newtonGridWings);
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
        if (!p || !box.contains(*p) || !field.inDomain(*p, tolerance) || onWing(field, *p)) continue;
        if (std::ranges::any_of(points, [&](const StagnationPoint& q) { return length(q.position - *p) < tolerance; })) continue;
        if (points.size() == k_maxPoints) return {};
        points.push_back({*p, eigen(field.velocityGradient(*p))});
    }
    return points;
}

} // namespace pfl::flow3d
