#include "core/vortex_motion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace pfl {
namespace {

// Largest error of one step, as a fraction of the smallest distance between the vortices.
constexpr double k_tolerance = 1e-10;
constexpr int k_maxSteps = 4000; // per call of advance()
// Two singular points this much closer than at the start have met.
constexpr double k_collisionFraction = 1e-3;
// Everything within this many times their distance is part of the same collision.
constexpr double k_collisionReach = 20.0;
constexpr std::size_t k_maxPathPoints = 6000;
constexpr std::size_t k_droppedPathPoints = 1000; // at a time, once a path is full

// The Dormand-Prince 5(4) pair. The last row of k_a is the 5th-order solution; k_error is its
// difference from the embedded 4th-order one.
constexpr int k_stages = 7;
constexpr double k_a[k_stages][k_stages - 1] = {
    {},
    {1.0 / 5.0},
    {3.0 / 40.0, 9.0 / 40.0},
    {44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0},
    {19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0},
    {9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0},
    {35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0},
};
constexpr double k_error[k_stages] = {71.0 / 57600.0,      0.0,          -71.0 / 16695.0, 71.0 / 1920.0,
                                      -17253.0 / 339200.0, 22.0 / 525.0, -1.0 / 40.0};

Vec2& positionOf(Scene& scene, std::size_t index) { return std::get<Vortex>(scene.elements[index]).position; }

std::vector<std::size_t> freeVortices(const Scene& scene) {
    std::vector<std::size_t> indices;
    for (std::size_t i = 0; i < scene.elements.size(); ++i) {
        if (isFreeVortex(scene.elements[i])) indices.push_back(i);
    }
    return indices;
}

// The centre of a vortex, a source or a sink.
std::optional<Vec2> pointOf(const SceneElement& element) {
    if (const auto* vortex = std::get_if<Vortex>(&element)) return vortex->position;
    if (const auto* source = std::get_if<SourceSink>(&element)) return source->position;
    return std::nullopt;
}

// The smallest distance from a free vortex to another singular point or a wall, which sets the scale of
// the motion; 1 if there is nothing to measure.
double smallestDistance(const Scene& scene, std::span<const std::size_t> moving) {
    double smallest = std::numeric_limits<double>::infinity();
    for (const std::size_t i : moving) {
        const Vec2 p = *pointOf(scene.elements[i]);
        for (std::size_t j = 0; j < scene.elements.size(); ++j) {
            if (j == i) continue;
            double distance = 0.0;
            if (const std::optional<Vec2> q = pointOf(scene.elements[j])) distance = length(p - *q);
            else if (const auto* wall = std::get_if<SymmetryWall>(&scene.elements[j])) distance = std::abs(dot(p - wall->point, wall->normal()));
            if (distance > 0.0) smallest = std::min(smallest, distance);
        }
    }
    return std::isfinite(smallest) ? smallest : 1.0;
}

// The velocity of each moving vortex. The field leaves out a term at its own singular point, so
// evaluating it at a vortex's centre gives the velocity of everything else.
std::vector<Vec2> velocities(const Scene& scene, std::span<const std::size_t> moving) {
    const FlowField field = buildFlowModel(scene, false).field;
    std::vector<Vec2> v;
    v.reserve(moving.size());
    for (const std::size_t i : moving) v.push_back(field.velocity(*pointOf(scene.elements[i])));
    return v;
}

} // namespace

void VortexMotion::begin(const Scene& scene) {
    m_start.assign(scene.elements.size(), Vec2{});
    for (std::size_t i = 0; i < scene.elements.size(); ++i) {
        if (const auto* vortex = std::get_if<Vortex>(&scene.elements[i])) m_start[i] = vortex->position;
    }
    m_now = m_start;
    m_time = 0.0;
    m_step = 0.0;
    m_collision.reset();
    m_paths.clear();
}

void VortexMotion::advance(Scene& scene, double dt) {
    if (m_collision || !(dt > 0.0) || !vorticesMove(scene)) return;
    if (m_now.size() != scene.elements.size()) begin(scene);
    const std::vector<std::size_t> moving = freeVortices(scene);
    if (m_paths.empty()) recordPaths(scene); // the starting points

    Scene trial{.elements = scene.elements}; // the stages are evaluated on it
    std::array<std::vector<Vec2>, k_stages> k;
    k[0] = velocities(scene, moving);
    double left = dt;
    for (int steps = 0; steps < k_maxSteps && left > 0.0 && !m_collision; ++steps) {
        const double scale = smallestDistance(scene, moving);
        if (!(m_step > 0.0)) {
            double fastest = 0.0;
            for (const Vec2 v : k[0]) fastest = std::max(fastest, length(v));
            m_step = fastest > 0.0 ? 0.01 * scale / fastest : dt;
        }
        const bool last = m_step >= left;
        const double h = last ? left : m_step;

        double error = 0.0;
        for (int s = 1; s < k_stages; ++s) {
            for (std::size_t m = 0; m < moving.size(); ++m) {
                Vec2 p = *pointOf(scene.elements[moving[m]]);
                for (int r = 0; r < s; ++r) p += k[static_cast<std::size_t>(r)][m] * (h * k_a[s][r]);
                positionOf(trial, moving[m]) = p;
            }
            k[static_cast<std::size_t>(s)] = velocities(trial, moving);
        }
        for (std::size_t m = 0; m < moving.size(); ++m) {
            Vec2 e;
            for (int s = 0; s < k_stages; ++s) e += k[static_cast<std::size_t>(s)][m] * (h * k_error[s]);
            const double size = length(e);
            error = std::isfinite(size) ? std::max(error, size) : std::numeric_limits<double>::infinity();
        }

        const double ratio = error / (k_tolerance * scale);
        const double factor = ratio > 0.0 ? std::clamp(0.9 * std::pow(ratio, -0.2), 0.2, 5.0) : 5.0;
        if (ratio > 1.0) {
            m_step = h * factor;
            continue;
        }
        // A step cut short by the end of the frame says little about the size the next may have.
        m_step = last ? std::max(m_step, h * factor) : h * factor;
        for (const std::size_t i : moving) positionOf(scene, i) = m_now[i] = positionOf(trial, i);
        std::swap(k[0], k[k_stages - 1]); // the last stage was evaluated at the new positions
        m_time += h;
        left = last ? 0.0 : left - h;
        recordPaths(scene);
        findCollision(scene);
    }
}

void VortexMotion::reset(Scene& scene) {
    scene = startOf(std::move(scene));
    begin(scene);
}

void VortexMotion::edited(const Scene& scene) {
    bool moved = !started() || m_now.size() != scene.elements.size();
    for (std::size_t i = 0; i < scene.elements.size() && !moved; ++i) {
        const auto* vortex = std::get_if<Vortex>(&scene.elements[i]);
        moved = vortex != nullptr && vortex->position != m_now[i];
    }
    if (moved) begin(scene);
}

void VortexMotion::erased(std::size_t index) {
    if (index >= m_now.size()) return;
    m_start.erase(m_start.begin() + static_cast<std::ptrdiff_t>(index));
    m_now.erase(m_now.begin() + static_cast<std::ptrdiff_t>(index));
    m_collision.reset(); // the ones left can go on
    std::erase_if(m_paths, [index](const VortexPath& path) { return path.element == index; });
    for (VortexPath& path : m_paths) {
        if (path.element > index) --path.element;
    }
}

Scene VortexMotion::startOf(Scene scene) const {
    for (std::size_t i = 0; i < std::min(scene.elements.size(), m_start.size()); ++i) {
        if (auto* vortex = std::get_if<Vortex>(&scene.elements[i])) vortex->position = m_start[i];
    }
    return scene;
}

void VortexMotion::findCollision(const Scene& scene) {
    const Scene start = startOf(Scene{.elements = scene.elements});
    for (std::size_t i = 0; i < scene.elements.size(); ++i) {
        if (!isFreeVortex(scene.elements[i])) continue;
        const Vec2 p = *pointOf(scene.elements[i]);
        for (std::size_t j = 0; j < scene.elements.size(); ++j) {
            const std::optional<Vec2> q = pointOf(scene.elements[j]);
            if (j == i || !q) continue;
            const double distance = length(p - *q);
            const double before = length(*pointOf(start.elements[i]) - *pointOf(start.elements[j]));
            if (distance >= k_collisionFraction * before) continue;
            // They meet at an element that stays in place, or else at their centre of vorticity.
            VortexCollision collision;
            std::optional<Vec2> fixed;
            double total = 0.0;
            for (std::size_t n = 0; n < scene.elements.size(); ++n) {
                const std::optional<Vec2> r = pointOf(scene.elements[n]);
                if (!r || (n != i && n != j && length(*r - p) > k_collisionReach * distance)) continue;
                collision.elements.push_back(n);
                if (!isFreeVortex(scene.elements[n])) {
                    fixed = r;
                    continue;
                }
                const double circulation = std::get<Vortex>(scene.elements[n]).circulation;
                collision.position += *r * circulation;
                total += circulation;
            }
            collision.position = fixed ? *fixed : total != 0.0 ? collision.position / total : p;
            m_collision = std::move(collision);
            return;
        }
    }
}

void VortexMotion::recordPaths(const Scene& scene) {
    for (const std::size_t i : freeVortices(scene)) {
        auto path = std::ranges::find(m_paths, i, &VortexPath::element);
        if (path == m_paths.end()) path = m_paths.insert(m_paths.end(), VortexPath{.element = i, .points = {}});
        const Vec2 p = *pointOf(scene.elements[i]);
        if (!path->points.empty() && path->points.back() == p) continue;
        if (path->points.size() >= k_maxPathPoints) {
            path->points.erase(path->points.begin(), path->points.begin() + static_cast<std::ptrdiff_t>(k_droppedPathPoints));
        }
        path->points.push_back(p);
    }
}

} // namespace pfl
