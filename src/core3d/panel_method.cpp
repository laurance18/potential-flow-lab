#include "core3d/panel_method.hpp"

#include "core/parallel.hpp"
#include "core3d/flow_field.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <span>
#include <utility>

namespace pfl::flow3d {
namespace {

constexpr double k_pi = std::numbers::pi;
constexpr double k_fourPi = 4.0 * k_pi;
constexpr double k_onPanel = 1e-9;      // height above a panel, relative to its size, that counts as on it
constexpr double k_nearestEdge = 1e-15; // keeps L_e finite on an edge, relative to its length
constexpr double k_tiny = 1e-60;        // numbers beyond this and its inverse are scaled back
constexpr double k_patchMargin = 0.05;  // see stagnationAmong()

// A panel as seen from p, for unit strength / (4 pi).
struct PanelView {
    std::array<double, 4> logs{}; // L_e
    std::array<double, 4> reach{}; // q_e
    double height = 0.0;
    double angle = 0.0; // Omega >= 0
    double side = 1.0;  // 1 in front, -1 behind
};

PanelView look(const SourcePanel& panel, Vec3 p) {
    PanelView v;
    v.height = dot(p - panel.centre, panel.normal);
    const double h = std::abs(v.height);
    std::array<Vec3, 4> r;
    std::array<double, 4> distance{};
    for (std::size_t i = 0; i < 4; ++i) {
        r[i] = panel.corners[i] - p;
        distance[i] = length(r[i]);
    }
    // Omega is the sum over the edges of
    //     atan(q l_2 / (q^2 + h^2 + h r_2)) - atan(q l_1 / (q^2 + h^2 + h r_1)),
    // l being measured along the edge: added up as the angle of a product of complex numbers.
    double re = 1.0;
    double im = 0.0;
    double nearest = 0.0; // the smallest q
    double longest = 0.0;
    bool above = true;    // the foot of p is inside the panel
    for (std::size_t e = 0; e < 4; ++e) {
        const double d = panel.edges[e];
        if (!(d > 0.0)) continue;
        const std::size_t f = (e + 1) % 4;
        const double sum = distance[e] + distance[f];
        v.logs[e] = std::log((sum + d) / std::max(sum - d, k_nearestEdge * d));
        const double q = dot(r[e], panel.across[e]);
        v.reach[e] = q;
        nearest = longest == 0.0 ? q : std::min(nearest, q);
        longest = std::max(longest, d);
        above = above && q > 0.0;
        const double l1 = dot(r[e], panel.along[e]);
        const double base = q * q + h * h;
        const double x1 = base + h * distance[e];
        const double x2 = base + h * distance[f];
        const double y1 = -q * l1;
        const double y2 = q * (l1 + d);
        const double x = x1 * x2 - y1 * y2;
        const double y = x1 * y2 + x2 * y1;
        if (x == 0.0 && y == 0.0) continue; // on the line of the edge
        const double next = re * x - im * y;
        im = re * y + im * x;
        re = next;
        // Only the angle counts. Rarely needed, and the divisions are slow.
        if (const double scale = std::abs(re) + std::abs(im); scale < k_tiny || scale > 1.0 / k_tiny) {
            re /= scale;
            im /= scale;
        }
    }
    v.angle = std::atan2(im, re);
    // Up to 2 pi, but only above the panel, and exactly 2 pi on it.
    if (above && (v.angle < 0.0 || h < k_onPanel * nearest)) v.angle += 2.0 * k_pi;
    v.side = v.height >= -k_onPanel * longest ? 1.0 : -1.0;
    return v;
}

SourcePanel makePanel(const std::array<Vec3, 4>& nodes) {
    SourcePanel panel;
    panel.normal = normalized(cross(nodes[2] - nodes[0], nodes[3] - nodes[1]));
    const Vec3 middle = (nodes[0] + nodes[1] + nodes[2] + nodes[3]) / 4.0;
    for (std::size_t i = 0; i < 4; ++i) panel.corners[i] = nodes[i] - panel.normal * dot(nodes[i] - middle, panel.normal);
    const std::array<Vec3, 4>& c = panel.corners;
    for (std::size_t e = 0; e < 4; ++e) {
        const Vec3 edge = c[(e + 1) % 4] - c[e];
        panel.edges[e] = length(edge);
        if (panel.edges[e] <= 1e-12 * length(c[2] - c[0])) { // the point of a triangle
            panel.edges[e] = 0.0;
        } else {
            panel.along[e] = edge / panel.edges[e];
            panel.across[e] = cross(panel.along[e], panel.normal);
        }
    }
    const double first = 0.5 * dot(cross(c[1] - c[0], c[2] - c[0]), panel.normal);
    const double second = 0.5 * dot(cross(c[2] - c[0], c[3] - c[0]), panel.normal);
    panel.area = first + second;
    panel.centre = panel.area > 0.0 ? ((c[0] + c[1] + c[2]) * first + (c[0] + c[2] + c[3]) * second) / (3.0 * panel.area) : middle;
    return panel;
}

// Where the velocity on the surface is zero, if that is among the control points `around`, which go once round the
// middle of the patch: the velocity between them is taken to change evenly.
std::optional<Vec3> stagnationAmong(const SourcePanels& s, std::span<const Vec3> velocities, std::span<const std::size_t> around) {
    Vec3 middle;
    Vec3 normal;
    for (const std::size_t i : around) {
        middle += s.panels[i].centre / static_cast<double>(around.size());
        normal += s.panels[i].normal;
    }
    normal = normalized(normal);
    const auto [u, v] = frameAround(normal);
    // The least-squares fit V = a + G r. With the r measured from the middle, the average is a.
    double auu = 0.0, auv = 0.0, avv = 0.0;
    double a[2] = {0.0, 0.0};
    double b[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
    for (const std::size_t i : around) {
        const Vec3 r = s.panels[i].centre - middle;
        const double x = dot(r, u);
        const double y = dot(r, v);
        const double w[2] = {dot(velocities[i], u), dot(velocities[i], v)};
        auu += x * x;
        auv += x * y;
        avv += y * y;
        for (int k = 0; k < 2; ++k) {
            a[k] += w[k] / static_cast<double>(around.size());
            b[k][0] += w[k] * x;
            b[k][1] += w[k] * y;
        }
    }
    const double spread = auu * avv - auv * auv;
    if (!(spread > 1e-12 * (auu + avv) * (auu + avv))) return std::nullopt;
    double g[2][2];
    for (int k = 0; k < 2; ++k) {
        g[k][0] = (b[k][0] * avv - b[k][1] * auv) / spread;
        g[k][1] = (b[k][1] * auu - b[k][0] * auv) / spread;
    }
    const double determinant = g[0][0] * g[1][1] - g[0][1] * g[1][0];
    const double size = std::abs(g[0][0]) + std::abs(g[0][1]) + std::abs(g[1][0]) + std::abs(g[1][1]);
    if (!(std::abs(determinant) > 1e-9 * size * size)) return std::nullopt;
    const double x = -(a[0] * g[1][1] - a[1] * g[0][1]) / determinant;
    const double y = -(a[1] * g[0][0] - a[0] * g[1][0]) / determinant;
    // On the same side of every edge as the middle, or a little beyond it.
    for (std::size_t k = 0; k < around.size(); ++k) {
        const Vec3 from = s.panels[around[k]].centre - middle;
        const Vec3 to = s.panels[around[(k + 1) % around.size()]].centre - middle;
        const double fx = dot(from, u), fy = dot(from, v), tx = dot(to, u), ty = dot(to, v);
        const double whole = fx * ty - fy * tx;
        const double part = (tx - fx) * (y - fy) - (ty - fy) * (x - fx);
        if (part * whole < -k_patchMargin * whole * whole) return std::nullopt;
    }
    // Out to the surface.
    const Vec3 p = middle + u * x + v * y;
    const auto through = s.crossing(p, normal);
    return through ? p + normal * through->second : p;
}

// The patches are the panels' control points round every node. They cover the surface once.
std::vector<Vec3> stagnationPointsOn(const SourcePanels& s, std::span<const Vec3> velocities, double maxSpeed) {
    if (!(maxSpeed > 0.0)) return {};
    std::vector<Vec3> points;
    const SurfaceGrid& g = s.grid;
    const auto look = [&](std::span<const std::size_t> around) {
        const std::optional<Vec3> p = stagnationAmong(s, velocities, around);
        if (p && std::ranges::none_of(points, [&](Vec3 q) { return length(q - *p) < s.panelSize; })) points.push_back(*p);
    };
    for (const std::size_t row : {std::size_t{0}, g.rows - 1}) {
        std::vector<std::size_t> ring;
        for (std::size_t j = 0; j < g.columns; ++j) ring.push_back(g.panel(row, j));
        look(ring);
    }
    for (std::size_t i = 0; i + 1 < g.rows; ++i) {
        for (std::size_t j = 0; j < g.columns; ++j) {
            const std::size_t next = (j + 1) % g.columns;
            look(std::array{g.panel(i, j), g.panel(i + 1, j), g.panel(i + 1, next), g.panel(i, next)});
        }
    }
    return points;
}

} // namespace

SurfaceGrid ellipsoidGrid(Vec3 centre, Vec3 semiAxes, std::size_t rows, std::size_t columns) {
    SurfaceGrid grid{.rows = rows, .columns = columns, .nodes = {}};
    for (std::size_t i = 0; i <= rows; ++i) {
        const double polar = k_pi * static_cast<double>(i) / static_cast<double>(rows);
        const double radius = i == 0 || i == rows ? 0.0 : std::sin(polar); // the poles exactly
        for (std::size_t j = 0; j <= columns; ++j) {
            // From the top round towards +y, which makes the panels face outwards.
            const double angle = 2.0 * k_pi * static_cast<double>(j % columns) / static_cast<double>(columns);
            grid.nodes.push_back(centre + Vec3{-semiAxes.x * std::cos(polar), semiAxes.y * radius * std::sin(angle), semiAxes.z * radius * std::cos(angle)});
        }
    }
    return grid;
}

namespace {

// Where the rings of a fuselage are, as shares of its length: 0 for the nose to 1 for the end of the tail.
std::vector<double> fuselageRings(const Body& body, std::size_t rows) {
    constexpr std::size_t steps = 256; // of the nose, and of the tail
    const double nose = body.noseShare;
    const double tail = body.tailShare;
    const double radius = 0.25 * (body.width + body.height) / body.length;
    // Fine steps along the outline (x, r) from the front to the end, with its length and the angle it turned through.
    std::vector<double> x = {0.0};
    std::vector<double> along = {0.0};
    std::vector<double> turned = {0.0};
    double lastRadius = 0.0;
    const auto add = [&](double share, double r, double slope) { // slope: of the outline, falling from pi / 2
        along.push_back(along.back() + std::hypot(share - x.back(), r - lastRadius));
        turned.push_back(0.5 * k_pi - slope);
        x.push_back(share);
        lastRadius = r;
    };
    for (std::size_t i = 1; i <= steps; ++i) {
        const double t = 0.5 * k_pi * static_cast<double>(i) / steps;
        add(nose * (1.0 - std::cos(t)), radius * std::sin(t), std::atan2(radius * std::cos(t), nose * std::sin(t)));
    }
    for (std::size_t i = 0; i <= steps; ++i) {
        const double t = static_cast<double>(i) / steps;
        add(1.0 - tail * (1.0 - t), radius * (1.0 - t * t), -std::atan2(2.0 * radius * t, tail));
    }
    std::vector<double> rings = {0.0};
    std::size_t k = 1;
    const auto progress = [&](std::size_t i) { return 0.5 * along[i] / along.back() + 0.5 * turned[i] / turned.back(); };
    for (std::size_t row = 1; row < rows; ++row) {
        const double wanted = static_cast<double>(row) / static_cast<double>(rows);
        while (k + 1 < x.size() && progress(k) < wanted) ++k;
        const double span = progress(k) - progress(k - 1);
        rings.push_back(x[k - 1] + (x[k] - x[k - 1]) * (span > 0.0 ? (wanted - progress(k - 1)) / span : 1.0));
    }
    rings.push_back(1.0);
    return rings;
}

} // namespace

SurfaceGrid bodyGrid(const Body& body) {
    SurfaceGrid grid = ellipsoidGrid({}, Vec3{body.length, body.width, body.height} * 0.5, static_cast<std::size_t>(body.lengthPanels),
                                     static_cast<std::size_t>(body.roundPanels));
    if (body.shape == BodyShape::Fuselage) {
        const std::vector<double> rings = fuselageRings(body, grid.rows);
        for (std::size_t i = 0; i <= grid.rows; ++i) {
            const double size = 0.5 * body.widthAt(rings[i]);
            for (std::size_t j = 0; j <= grid.columns; ++j) {
                const double angle = 2.0 * k_pi * static_cast<double>(j % grid.columns) / static_cast<double>(grid.columns);
                grid.nodes[grid.node(i, j)] = {(rings[i] - 0.5) * body.length, body.width * size * std::sin(angle), body.height * size * std::cos(angle)};
            }
        }
    }
    for (Vec3& p : grid.nodes) p = body.position + body.turned(p);
    return grid;
}

Vec3 SourcePanel::velocity(Vec3 p) const {
    const PanelView v = look(*this, p);
    Vec3 sum = normal * (v.side * v.angle);
    for (std::size_t e = 0; e < 4; ++e) sum += across[e] * v.logs[e];
    return sum / k_fourPi;
}

double SourcePanel::potential(Vec3 p) const {
    const PanelView v = look(*this, p);
    double sum = -std::abs(v.height) * v.angle;
    for (std::size_t e = 0; e < 4; ++e) sum += v.reach[e] * v.logs[e];
    return -sum / k_fourPi;
}

double SourcePanel::solidAngle(Vec3 p) const {
    const PanelView v = look(*this, p);
    return v.side * v.angle;
}

// With a and b from the ends of an edge to p: grad L_e = -2 d / (s^2 - d^2) (a / |a| + b / |b|), s = |a| + |b|, and
// the gradient of the solid angle is the velocity of a vortex along the edges.
Gradient SourcePanel::velocityGradient(Vec3 p) const {
    Gradient g;
    const auto addOuter = [&g](Vec3 u, Vec3 w) {
        g += {u.x * w.x, u.y * w.y, u.z * w.z, 0.5 * (u.x * w.y + u.y * w.x), 0.5 * (u.x * w.z + u.z * w.x), 0.5 * (u.y * w.z + u.z * w.y)};
    };
    Vec3 turning;
    for (std::size_t e = 0; e < 4; ++e) {
        const double d = edges[e];
        if (!(d > 0.0)) continue;
        const Vec3 a = p - corners[e];
        const Vec3 b = p - corners[(e + 1) % 4];
        const double la = length(a);
        const double lb = length(b);
        const double product = la * lb;
        const double gap = std::max(product + dot(a, b), k_nearestEdge * d * d); // (s^2 - d^2) / 2
        if (!(product > 0.0)) continue; // on a corner
        addOuter(across[e], (a / la + b / lb) * (-d / (gap * k_fourPi)));
        turning -= cross(a, b) * ((la + lb) / (product * gap));
    }
    addOuter(normal, turning / k_fourPi);
    return g;
}

SourcePanels makeSourcePanels(SurfaceGrid grid, std::size_t element, std::size_t body) {
    SourcePanels s;
    s.element = element;
    s.body = body;
    s.panels.reserve(grid.rows * grid.columns);
    for (std::size_t i = 0; i < grid.rows; ++i) {
        for (std::size_t j = 0; j < grid.columns; ++j) {
            s.panels.push_back(makePanel({grid.nodes[grid.node(i, j)], grid.nodes[grid.node(i + 1, j)], grid.nodes[grid.node(i + 1, j + 1)],
                                          grid.nodes[grid.node(i, j + 1)]}));
        }
    }
    s.strengths.assign(s.panels.size(), 0.0);
    s.loadStrengths = s.strengths;
    s.panelSize = s.panels.empty() ? 0.0 : std::sqrt(s.area() / static_cast<double>(s.panels.size()));
    if (!grid.nodes.empty()) s.box = {grid.nodes.front(), grid.nodes.front()};
    for (const Vec3 p : grid.nodes) {
        s.box.min = {std::min(s.box.min.x, p.x), std::min(s.box.min.y, p.y), std::min(s.box.min.z, p.z)};
        s.box.max = {std::max(s.box.max.x, p.x), std::max(s.box.max.y, p.y), std::max(s.box.max.z, p.z)};
    }
    s.grid = std::move(grid);
    return s;
}

SourcePanels mirrored(const SourcePanels& panels, const SymmetryPlane& wall) {
    // A mirror turns the surface inside out, so its columns run the other way round.
    const SurfaceGrid& from = panels.grid;
    SurfaceGrid grid{.rows = from.rows, .columns = from.columns, .nodes = {}};
    const Vec3 n = wall.normal.unit();
    std::vector<double> strengths;
    for (std::size_t i = 0; i <= from.rows; ++i) {
        for (std::size_t j = 0; j <= from.columns; ++j) {
            const Vec3 p = from.nodes[from.node(i, from.columns - j)];
            grid.nodes.push_back(p - n * (2.0 * wall.distance(p)));
            if (i < from.rows && j < from.columns) strengths.push_back(panels.strengths[from.panel(i, from.columns - 1 - j)]);
        }
    }
    SourcePanels image = makeSourcePanels(std::move(grid), panels.element, panels.body);
    image.strengths = std::move(strengths);
    image.reversed = !panels.reversed;
    return image;
}

bool coincide(const SourcePanels& a, const SourcePanels& b, double tolerance) {
    if (a.panels.size() != b.panels.size()) return false;
    return std::ranges::all_of(a.panels, [&](const SourcePanel& p) {
        return std::ranges::any_of(b.panels, [&](const SourcePanel& q) { return length(p.centre - q.centre) <= tolerance; });
    });
}

Vec3 SourcePanels::velocity(Vec3 p) const {
    Vec3 sum;
    for (std::size_t i = 0; i < panels.size(); ++i) sum += panels[i].velocity(p) * strengths[i];
    return sum;
}

double SourcePanels::potential(Vec3 p) const {
    double sum = 0.0;
    for (std::size_t i = 0; i < panels.size(); ++i) sum += panels[i].potential(p) * strengths[i];
    return sum;
}

Gradient SourcePanels::velocityGradient(Vec3 p) const {
    Gradient sum;
    for (std::size_t i = 0; i < panels.size(); ++i) {
        const Gradient g = panels[i].velocityGradient(p);
        const double s = strengths[i];
        sum += {g.xx * s, g.yy * s, g.zz * s, g.xy * s, g.xz * s, g.yz * s};
    }
    return sum;
}

namespace {

// Calls `group` for every group of panels far enough away from p and `panel` for every panel that is not in one.
template <typename Group, typename Panel>
void forEachGroup(const std::vector<PanelGroup>& groups, Vec3 p, const Group& group, const Panel& panel) {
    for (std::size_t i = 0; i < groups.size();) {
        const PanelGroup& g = groups[i];
        const Vec3 r = p - g.centre;
        if (lengthSquared(r) >= g.near2) {
            group(g, r);
            i = g.next;
        } else {
            if (g.single()) panel(g.panel);
            ++i;
        }
    }
}

} // namespace

Vec3 SourcePanels::quickVelocity(Vec3 p) const {
    if (groups.empty()) return velocity(p);
    Vec3 sum;
    forEachGroup(groups, p, [&](const PanelGroup& g, Vec3 r) { sum += flow3d::velocity(g, r); },
                 [&](std::size_t i) { sum += panels[i].velocity(p) * strengths[i]; });
    return sum;
}

double SourcePanels::quickPotential(Vec3 p) const {
    if (groups.empty()) return potential(p);
    double sum = 0.0;
    forEachGroup(groups, p, [&](const PanelGroup& g, Vec3 r) { sum += flow3d::potential(g, r); },
                 [&](std::size_t i) { sum += panels[i].potential(p) * strengths[i]; });
    return sum;
}

Gradient SourcePanels::quickVelocityGradient(Vec3 p) const {
    if (groups.empty()) return velocityGradient(p);
    Gradient sum;
    forEachGroup(groups, p, [&](const PanelGroup& g, Vec3 r) { sum += flow3d::velocityGradient(g, r); },
                 [&](std::size_t i) {
                     const Gradient g = panels[i].velocityGradient(p);
                     const double s = strengths[i];
                     sum += {g.xx * s, g.yy * s, g.zz * s, g.xy * s, g.xz * s, g.yz * s};
                 });
    return sum;
}

SourcePanels::Nearest SourcePanels::nearest(Vec3 p) const {
    Nearest n{.height = -std::numeric_limits<double>::infinity(), .normal = {}};
    for (const SourcePanel& panel : panels) {
        const double height = dot(p - panel.centre, panel.normal);
        if (height > n.height) n = {height, panel.normal};
    }
    return n;
}

double SourcePanels::clearance(Vec3 p) const {
    // Far away the distance to the box round it is good enough.
    const Vec3 out{std::max({box.min.x - p.x, p.x - box.max.x, 0.0}), std::max({box.min.y - p.y, p.y - box.max.y, 0.0}),
                   std::max({box.min.z - p.z, p.z - box.max.z, 0.0})};
    const double away = length(out);
    return away > panelSize ? away : nearest(p).height;
}

std::optional<std::pair<double, double>> SourcePanels::crossing(Vec3 origin, Vec3 direction) const {
    double from = -std::numeric_limits<double>::infinity();
    double to = -from;
    for (const SourcePanel& panel : panels) { // the line is behind every panel's plane inside
        const double height = dot(origin - panel.centre, panel.normal);
        const double rate = dot(direction, panel.normal);
        if (rate == 0.0) {
            if (height > 0.0) return std::nullopt;
        } else if (rate < 0.0) {
            from = std::max(from, -height / rate);
        } else {
            to = std::min(to, -height / rate);
        }
    }
    if (!(from < to)) return std::nullopt;
    return std::pair{from, to};
}

double SourcePanels::area() const {
    double sum = 0.0;
    for (const SourcePanel& panel : panels) sum += panel.area;
    return sum;
}

double SourcePanels::netSource() const {
    double sum = 0.0;
    for (std::size_t i = 0; i < panels.size(); ++i) sum += strengths[i] * panels[i].area;
    return sum;
}

std::vector<BodyLoads> bodyLoads(const std::vector<Body>& shapes, const FlowField& field) {
    const double speed = length(field.freeStream);
    std::vector<BodyLoads> all;
    for (std::size_t b = 0; b < shapes.size(); ++b) {
        const SourcePanels& s = field.bodies[b];
        const Body& shape = shapes[b];
        BodyLoads loads;
        loads.element = s.element;
        loads.shape = shape;
        loads.velocities.resize(s.panels.size());
        std::vector<Vec3> forces(s.panels.size());
        parallelFor(s.panels.size(), 8, [&](std::size_t begin, std::size_t end) {
            for (std::size_t i = begin; i < end; ++i) {
                const Vec3 p = s.panels[i].centre;
                const Vec3 foreign = field.velocityWithout(b, p);
                loads.velocities[i] = foreign + s.velocity(p);
                forces[i] = foreign * (-s.loadStrengths[i] * s.panels[i].area);
            }
        });
        for (std::size_t i = 0; i < s.panels.size(); ++i) {
            loads.maxSpeed = std::max(loads.maxSpeed, length(loads.velocities[i]));
            loads.leakage = std::max(loads.leakage, std::abs(dot(loads.velocities[i], s.panels[i].normal)));
            loads.force += forces[i];
            loads.turning += cross(s.panels[i].centre - shape.position, forces[i]);
        }
        loads.leakage = loads.maxSpeed > 0.0 ? loads.leakage / (speed > 0.0 ? speed : loads.maxSpeed) : 0.0;
        if (speed > 0.0) {
            const Vec3 downstream = field.freeStream / speed;
            const Vec3 up = normalized(cross(downstream, shape.widthAxis()), shape.heightAxis());
            const double scale = 1.0 / (0.5 * speed * speed * shape.frontalArea());
            loads.alpha = angleOfAttack(shape, field.freeStream);
            loads.lift = scale * dot(loads.force, up);
            loads.drag = scale * dot(loads.force, downstream);
            loads.sideForce = scale * dot(loads.force, cross(up, downstream));
            loads.moment = scale / shape.length * dot(loads.turning, shape.widthAxis());
        }
        loads.stagnationPoints = stagnationPointsOn(s, loads.velocities, loads.maxSpeed);
        all.push_back(std::move(loads));
    }
    return all;
}

} // namespace pfl::flow3d
