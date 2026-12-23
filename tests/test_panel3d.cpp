// 3D mode, source panels: one panel against the sum of many point sources, and closed bodies against the exact flow
// round a sphere and an ellipsoid.
#include "core/linear_solve.hpp"
#include "core3d/flow_field.hpp"
#include "core3d/panel_method.hpp"
#include "core3d/surface_solver.hpp"

#include <doctest/doctest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <numbers>
#include <utility>
#include <vector>

using namespace pfl::flow3d;
using doctest::Approx;

namespace {

constexpr double k_pi = std::numbers::pi;

// One flat panel with uneven sides, off centre and tilted, and a triangle.
SourcePanel onePanel(bool triangle) {
    SurfaceGrid grid{.rows = 1, .columns = 1, .nodes = {{0.1, 0.0, 0.0}, {0.0, 1.1, 0.2}, {1.3, 0.2, 0.3}, {0.9, 0.8, 0.42}}};
    if (triangle) grid.nodes[1] = grid.nodes[0];
    return makeSourcePanels(grid, 0, 0).panels.front();
}

// The panel cut into small parallelograms and trapezia with a point source in each: n * n of them.
template <typename Add>
void eachPiece(const SourcePanel& panel, int n, const Add& add) {
    const auto& c = panel.corners;
    const auto at = [&c](double u, double v) { return (c[0] * (1.0 - u) + c[1] * u) * (1.0 - v) + (c[3] * (1.0 - u) + c[2] * u) * v; };
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            const double u = (i + 0.5) / n;
            const double v = (j + 0.5) / n;
            const Vec3 du = (c[1] - c[0]) * (1.0 - v) + (c[2] - c[3]) * v;
            const Vec3 dv = (c[3] - c[0]) * (1.0 - u) + (c[2] - c[1]) * u;
            add(at(u, v), length(cross(du, dv)) / (n * n));
        }
    }
}

// Solved alone in the flow `others`.
SourcePanels solved(const SurfaceGrid& grid, const std::function<Vec3(Vec3)>& others) {
    std::vector<SourcePanels> surfaces = {makeSourcePanels(grid, 0, 0)};
    std::vector<VortexLattice> wings;
    solveSurfaces(wings, 0, surfaces, 1, others);
    return surfaces.front();
}

// The velocity on an ellipsoid: with alpha_i = a b c int_0^inf dl / ((a_i^2 + l) sqrt((a^2 + l) (b^2 + l) (c^2 + l))),
// it is the part along the surface of the vector 2 V_i / (2 - alpha_i) (Lamb, Art. 114).
class ExactEllipsoid {
public:
    ExactEllipsoid(Vec3 axes, Vec3 stream) : m_axes(axes) {
        const std::array<double, 3> a = {axes.x, axes.y, axes.z};
        const std::array<double, 3> v = {stream.x, stream.y, stream.z};
        std::array<double, 3> w{};
        for (std::size_t i = 0; i < 3; ++i) {
            constexpr int n = 20'000;
            double alpha = 0.0;
            for (int k = 0; k < n; ++k) { // l = (u / (1 - u))^2
                const double u = (k + 0.5) / n;
                const double l = u * u / ((1.0 - u) * (1.0 - u));
                double root = 1.0;
                for (const double s : a) root *= std::sqrt(s * s + l);
                alpha += 2.0 * u / ((1.0 - u) * (1.0 - u) * (1.0 - u)) / ((a[i] * a[i] + l) * root) / n;
            }
            w[i] = 2.0 * v[i] / (2.0 - alpha * a[0] * a[1] * a[2]);
        }
        m_inner = {w[0], w[1], w[2]};
    }
    Vec3 at(Vec3 p) const {
        const Vec3 n = normalized({p.x / (m_axes.x * m_axes.x), p.y / (m_axes.y * m_axes.y), p.z / (m_axes.z * m_axes.z)});
        return m_inner - n * dot(m_inner, n);
    }

private:
    Vec3 m_axes;
    Vec3 m_inner;
};

struct CpError {
    double rms = 0.0; // over the area
    double largest = 0.0;
};
CpError cpError(const SourcePanels& body, Vec3 stream, const ExactEllipsoid& exact) {
    CpError e;
    for (const SourcePanel& panel : body.panels) {
        const double cp = pressureCoefficient(length(stream + body.velocity(panel.centre)), length(stream));
        const double difference = cp - pressureCoefficient(length(exact.at(panel.centre)), length(stream));
        e.rms += difference * difference * panel.area / body.area();
        e.largest = std::max(e.largest, std::abs(difference));
    }
    e.rms = std::sqrt(e.rms);
    return e;
}

} // namespace

TEST_CASE("3D panel: the flow of many point sources spread over it") {
    for (const bool triangle : {false, true}) {
        CAPTURE(triangle);
        const SourcePanel panel = onePanel(triangle);
        double area = 0.0;
        eachPiece(panel, 1, [&](Vec3, double a) { area += a; });
        CHECK(panel.area == Approx(area));
        // In front, behind, beside it in its own plane, over an edge, and far away.
        const std::vector<Vec3> points = {panel.centre + panel.normal * 0.5, panel.centre - panel.normal * 0.4, panel.centre + (panel.corners[2] - panel.centre) * 2.5,
                                          (panel.corners[1] + panel.corners[2]) * 0.5 + panel.normal * 0.6, {-4.0, 3.0, 5.0}};
        for (const Vec3 p : points) {
            CAPTURE(p.x);
            Vec3 v;
            double phi = 0.0;
            double angle = 0.0;
            Gradient g;
            eachPiece(panel, 600, [&](Vec3 at, double a) {
                const PointSource piece{a, at};
                v += velocity(piece, p);
                phi += potential(piece, p);
                g += velocityGradient(piece, p);
                const Vec3 r = p - at;
                angle += a * dot(r, panel.normal) / std::pow(length(r), 3.0);
            });
            CHECK(length(panel.velocity(p) - v) < 1e-5 * length(v));
            CHECK(panel.potential(p) == Approx(phi).epsilon(1e-5));
            CHECK(panel.solidAngle(p) == Approx(angle).epsilon(1e-5));
            const Gradient ours = panel.velocityGradient(p);
            const double size = std::abs(g.xx) + std::abs(g.yy) + std::abs(g.zz);
            for (const auto& [a, b] : {std::pair{ours.xx, g.xx}, {ours.yy, g.yy}, {ours.zz, g.zz}, {ours.xy, g.xy}, {ours.xz, g.xz}, {ours.yz, g.yz}}) {
                CHECK(std::abs(a - b) < 2e-5 * size);
            }
            CHECK(std::abs(ours.trace()) < 1e-12 * size);
        }
    }
}

TEST_CASE("3D panel: half of its flow leaves on each side, and the control point is in front") {
    for (const bool triangle : {false, true}) {
        const SourcePanel panel = onePanel(triangle);
        CHECK(dot(panel.velocity(panel.centre), panel.normal) == Approx(0.5));
        CHECK(dot(panel.velocity(panel.centre + panel.normal * 1e-6), panel.normal) == Approx(0.5).epsilon(1e-4));
        CHECK(dot(panel.velocity(panel.centre - panel.normal * 1e-6), panel.normal) == Approx(-0.5).epsilon(1e-4));
        // Finite on its edges and corners.
        for (std::size_t i = 0; i < 4; ++i) {
            CHECK(isFinite(panel.velocity(panel.corners[i])));
            CHECK(isFinite(panel.velocity((panel.corners[i] + panel.corners[(i + 1) % 4]) * 0.5)));
        }
    }
}

TEST_CASE("3D panels: a closed surface faces outwards and knows its inside") {
    const Vec3 centre{0.4, -0.3, 0.2};
    const SourcePanels body = makeSourcePanels(ellipsoidGrid(centre, {2.0, 0.6, 0.9}, 18, 24), 0, 0);
    for (const SourcePanel& panel : body.panels) CHECK(dot(panel.normal, panel.centre - centre) > 0.0);
    CHECK(body.contains(centre));
    CHECK(body.contains(centre + Vec3{1.9, 0.0, 0.0}));
    CHECK(body.contains(centre + Vec3{0.0, 0.0, 0.85}));
    CHECK_FALSE(body.contains(centre + Vec3{0.0, 0.0, 0.92}));
    CHECK_FALSE(body.contains(centre + Vec3{1.6, 0.5, 0.6})); // in the box round it
    CHECK_FALSE(body.contains(centre + Vec3{5.0, 0.0, 0.0}));
    // The surface is seen from behind all round from inside, and as much from the front as from behind outside.
    for (const Vec3 d : {Vec3{0.3, 0.2, -0.4}, Vec3{1.6, 0.5, 0.6}, Vec3{-1.97, 0.0, 0.1}, Vec3{0.0, 0.595, 0.0}, Vec3{0.5, 0.0, 0.95}}) {
        double angle = 0.0;
        for (const SourcePanel& panel : body.panels) angle += panel.solidAngle(centre + d);
        CHECK(angle == Approx(body.contains(centre + d) ? -4.0 * k_pi : 0.0));
        CHECK(body.clearance(centre + d) < 2.5); // never more than the true distance to the centre
    }
    const auto through = body.crossing(centre - Vec3{5.0, 0.0, 0.0}, {1.0, 0.0, 0.0});
    REQUIRE(through.has_value());
    CHECK(through->first == Approx(3.0).epsilon(1e-3));
    CHECK(through->second == Approx(7.0).epsilon(1e-3));
    CHECK_FALSE(body.crossing(centre + Vec3{0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}).has_value());
}

TEST_CASE("3D panels: a sphere has no flow through it, Cp down to -1.25 and no force") {
    const Vec3 stream = Vec3{std::cos(0.3), 0.1, std::sin(0.3)} * 1.4;
    const ExactEllipsoid exact({1.0, 1.0, 1.0}, stream);
    CHECK(length(exact.at({0.0, 1.0, 0.0}) - (stream - Vec3{0.0, stream.y, 0.0}) * 1.5) < 1e-6);
    double last = 1.0;
    for (const auto& [rows, columns] : {std::pair<std::size_t, std::size_t>{8, 12}, {16, 24}, {24, 36}}) {
        CAPTURE(rows);
        const SourcePanels body = solved(ellipsoidGrid({}, {1.0, 1.0, 1.0}, rows, columns), [stream](Vec3) { return stream; });
        Vec3 force;
        for (const SourcePanel& panel : body.panels) {
            const Vec3 v = stream + body.velocity(panel.centre);
            CHECK(std::abs(dot(v, panel.normal)) < 1e-11);
            force -= panel.normal * (panel.area * pressureCoefficient(length(v), length(stream)));
        }
        CHECK(length(force) < 1e-10);
        CHECK(std::abs(body.netSource()) < 1e-10);
        const CpError error = cpError(body, stream, exact);
        CHECK(error.rms < 0.7 * last);
        last = error.rms;
    }
    CHECK(last < 0.005);
}

TEST_CASE("3D panels: the flow beside a sphere") {
    const Vec3 stream{1.0, 0.0, 0.0};
    const PointDoublet doublet{sphereDoubletStrength(1.0, 1.0), {}, {}};
    const std::vector<Vec3> points = {{0.0, 0.0, 1.2}, {-1.4, 0.3, 0.2}, {0.8, -0.9, 0.7}, {3.0, 1.0, -2.0}};
    // The error falls in step with the size of the panels.
    double last = 0.04;
    for (const std::size_t rows : {std::size_t{24}, std::size_t{36}, std::size_t{48}}) {
        CAPTURE(rows);
        const SourcePanels body = solved(ellipsoidGrid({}, {1.0, 1.0, 1.0}, rows, rows * 4 / 3), [stream](Vec3) { return stream; });
        double worst = 0.0;
        for (const Vec3 p : points) {
            const Vec3 v = velocity(doublet, p);
            worst = std::max(worst, length(body.velocity(p) - v) / length(v));
            CHECK(std::abs(body.potential(p) - potential(doublet, p)) < 0.04 * length(v) * length(p));
        }
        CHECK(worst < 0.85 * last);
        last = worst;
    }
    CHECK(last < 0.02);
}

TEST_CASE("3D panels: the velocity is the gradient of the potential, and has a gradient of its own") {
    const SourcePanels body = solved(ellipsoidGrid({}, {1.0, 0.6, 0.8}, 10, 14), [](Vec3) { return Vec3{1.0, 0.2, 0.1}; });
    constexpr double h = 1e-4;
    for (const Vec3 p : {Vec3{0.0, 0.0, 1.2}, Vec3{-1.4, 0.3, 0.2}, Vec3{0.8, -0.9, 0.7}, Vec3{3.0, 1.0, -2.0}}) {
        CAPTURE(p.x);
        const Gradient g = body.velocityGradient(p);
        for (const Vec3 e : {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}) {
            CHECK(std::abs((body.potential(p + e * h) - body.potential(p - e * h)) / (2.0 * h) - dot(body.velocity(p), e)) < 1e-7);
            CHECK(length((body.velocity(p + e * h) - body.velocity(p - e * h)) / (2.0 * h) - g * e) < 1e-6);
        }
    }
}

TEST_CASE("3D panels: ellipsoids in a slanted stream") {
    const Vec3 stream = normalized({std::cos(0.3), 0.1, std::sin(0.3)});
    // The last is nearly broadside on: Cp goes down to -4.2, against -0.4 and -0.9, so the same relative error is larger.
    for (const auto& [axes, tolerance] : {std::pair{Vec3{2.0, 0.5, 0.5}, 0.01}, {Vec3{3.0, 1.0, 0.4}, 0.01}, {Vec3{0.5, 1.5, 1.0}, 0.03}}) {
        CAPTURE(axes.x);
        const ExactEllipsoid exact(axes, stream);
        const auto uniform = [stream](Vec3) { return stream; };
        const CpError coarse = cpError(solved(ellipsoidGrid({}, axes, 12, 16), uniform), stream, exact);
        const CpError fine = cpError(solved(ellipsoidGrid({}, axes, 24, 32), uniform), stream, exact);
        CHECK(fine.rms < 0.7 * coarse.rms);
        CHECK(fine.rms < tolerance);
        CHECK(fine.largest < 0.15); // beside the poles
    }
}

TEST_CASE("3D panels: a body, its mirror image and a source beside them") {
    const SymmetryPlane wall{{0.0, 0.0, -1.0}, {0.3, 1.2}};
    const PointSource source{2.0, {-2.0, 0.5, 0.6}};
    const PointSource image{2.0, source.position - wall.normal.unit() * (2.0 * wall.distance(source.position))};
    const Vec3 n = wall.normal.unit();
    const Vec3 stream = Vec3{1.0, 0.0, 0.0} - n * n.x;
    const auto others = [&](Vec3 p) { return stream + velocity(source, p) + velocity(image, p); };
    std::vector<SourcePanels> surfaces = {makeSourcePanels(ellipsoidGrid({0.2, 0.1, 0.3}, {1.0, 0.5, 0.4}, 10, 14), 0, 0),
                                          makeSourcePanels(ellipsoidGrid({0.5, 1.6, 0.4}, {0.6, 0.6, 0.6}, 8, 12), 1, 1)};
    surfaces.push_back(mirrored(surfaces[0], wall));
    surfaces.push_back(mirrored(surfaces[1], wall));
    std::vector<VortexLattice> wings;
    solveSurfaces(wings, 0, surfaces, 2, others);
    const auto flow = [&](Vec3 p) {
        Vec3 v = others(p);
        for (const SourcePanels& s : surfaces) v += s.velocity(p);
        return v;
    };
    for (const SourcePanels& s : surfaces) {
        for (const SourcePanel& panel : s.panels) CHECK(std::abs(dot(flow(panel.centre), panel.normal)) < 1e-11);
    }
    const auto [u, v] = frameAround(n);
    for (int i = -3; i <= 3; ++i) CHECK(std::abs(dot(flow(wall.point + u * (0.7 * i) + v * (0.4 * i)), n)) < 1e-12);
    // Twice in the same mirror is where it began.
    const SourcePanels back = mirrored(surfaces[2], wall);
    CHECK(length(back.velocity({2.0, 1.0, 1.0}) - surfaces[0].velocity({2.0, 1.0, 1.0})) < 1e-13);
    CHECK(back.panels[5].centre.x == Approx(surfaces[0].panels[5].centre.x));
    CHECK_FALSE(back.reversed);
}

TEST_CASE("Iterative solution of a linear system") {
    constexpr std::size_t n = 60;
    std::vector<double> a(n * n);
    std::vector<double> b(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) a[i * n + j] = (i == j ? 0.5 : 0.0) + 0.01 * std::sin(3.0 * static_cast<double>(i) + 7.0 * static_cast<double>(j * j));
        b[i] = std::cos(static_cast<double>(i));
    }
    const auto iterated = [](const std::vector<double>& matrix, const std::vector<double>& right) {
        return pfl::solveIteratively([&matrix](const std::vector<double>& x) { return pfl::multiply(matrix, x); }, right);
    };
    const std::vector<double> direct = pfl::solveDense(a, b, 1);
    const std::vector<double> x = iterated(a, b);
    REQUIRE(x.size() == n);
    for (std::size_t i = 0; i < n; ++i) CHECK(x[i] == Approx(direct[i]).epsilon(1e-10));
    CHECK(iterated(a, std::vector<double>(n, 0.0)) == std::vector<double>(n, 0.0));
    CHECK(iterated(std::vector<double>(n * n, 0.0), b).empty()); // no solution
    CHECK(iterated({2.0}, {3.0}) == std::vector<double>{1.5});
}
