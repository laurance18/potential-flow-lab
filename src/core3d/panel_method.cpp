#include "core3d/panel_method.hpp"

#include "core/linear_solve.hpp"
#include "core/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace pfl::flow3d {
namespace {

constexpr double k_pi = std::numbers::pi;
constexpr double k_fourPi = 4.0 * k_pi;
constexpr double k_onPanel = 1e-9;      // height above a panel, relative to its size, that counts as on it
constexpr double k_nearestEdge = 1e-15; // keeps L_e finite on an edge, relative to its length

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
        const Vec3 along = (panel.corners[f] - panel.corners[e]) / d;
        const double l1 = dot(r[e], along);
        const double base = q * q + h * h;
        const double x1 = base + h * distance[e];
        const double x2 = base + h * distance[f];
        const double y1 = -q * l1;
        const double y2 = q * (l1 + d);
        const double x = x1 * x2 - y1 * y2;
        const double y = x1 * y2 + x2 * y1;
        const double scale = std::abs(x) + std::abs(y);
        if (!(scale > 0.0)) continue; // on the line of the edge
        const double next = (re * x - im * y) / scale;
        im = (re * y + im * x) / scale;
        re = next;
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
        const Vec3 along = c[(e + 1) % 4] - c[e];
        panel.edges[e] = length(along);
        if (panel.edges[e] <= 1e-12 * length(c[2] - c[0])) panel.edges[e] = 0.0; // the point of a triangle
        else panel.across[e] = cross(along / panel.edges[e], panel.normal);
    }
    const double first = 0.5 * dot(cross(c[1] - c[0], c[2] - c[0]), panel.normal);
    const double second = 0.5 * dot(cross(c[2] - c[0], c[3] - c[0]), panel.normal);
    panel.area = first + second;
    panel.centre = panel.area > 0.0 ? ((c[0] + c[1] + c[2]) * first + (c[0] + c[2] + c[3]) * second) / (3.0 * panel.area) : middle;
    return panel;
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

SourcePanels makeSourcePanels(SurfaceGrid grid, std::size_t body) {
    SourcePanels s;
    s.body = body;
    s.panels.reserve(grid.rows * grid.columns);
    for (std::size_t i = 0; i < grid.rows; ++i) {
        for (std::size_t j = 0; j < grid.columns; ++j) {
            s.panels.push_back(makePanel({grid.nodes[grid.node(i, j)], grid.nodes[grid.node(i + 1, j)], grid.nodes[grid.node(i + 1, j + 1)],
                                          grid.nodes[grid.node(i, j + 1)]}));
        }
    }
    s.strengths.assign(s.panels.size(), 0.0);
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
    SourcePanels image = makeSourcePanels(std::move(grid), panels.body);
    image.strengths = std::move(strengths);
    image.reversed = !panels.reversed;
    return image;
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

bool SourcePanels::contains(Vec3 p) const {
    if (panels.empty() || !box.contains(p)) return false;
    // The surface is seen from behind all round, or else as much from the front as from behind.
    double sum = 0.0;
    for (const SourcePanel& panel : panels) sum += panel.solidAngle(p);
    return sum < -0.5 * k_fourPi;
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

void solveSourcePanels(std::vector<SourcePanels>& surfaces, std::size_t bodies, const std::function<Vec3(Vec3)>& others) {
    std::vector<std::size_t> first(bodies + 1, 0); // where the unknowns of each body start
    for (std::size_t b = 0; b < bodies; ++b) first[b + 1] = first[b] + surfaces[b].panels.size();
    const std::size_t n = first[bodies];
    if (n == 0) return;
    std::vector<double> matrix(n * n, 0.0);
    std::vector<double> rhs(n, 0.0);
    for (std::size_t b = 0; b < bodies; ++b) {
        parallelFor(surfaces[b].panels.size(), 4, [&](std::size_t begin, std::size_t end) {
            for (std::size_t k = begin; k < end; ++k) {
                const SourcePanel& panel = surfaces[b].panels[k];
                double* row = matrix.data() + (first[b] + k) * n;
                for (const SourcePanels& source : surfaces) {
                    for (std::size_t j = 0; j < source.panels.size(); ++j) {
                        row[first[source.body] + source.unknown(j)] += dot(source.panels[j].velocity(panel.centre), panel.normal);
                    }
                }
                rhs[first[b] + k] = -dot(others(panel.centre), panel.normal);
            }
        });
    }
    // The large terms are all on the diagonal, so a few iterations are enough. Not where bodies overlap.
    std::vector<double> x = solveIteratively(matrix, rhs);
    if (x.empty()) x = solveDense(std::move(matrix), std::move(rhs), 1);
    for (SourcePanels& s : surfaces) {
        for (std::size_t j = 0; j < s.panels.size(); ++j) s.strengths[j] = x[first[s.body] + s.unknown(j)];
    }
}

} // namespace pfl::flow3d
