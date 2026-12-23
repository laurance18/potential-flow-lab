// 3D mode, wings: the vortex lattice against the Biot-Savart integral, thin-airfoil theory, lifting-line
// theory, published values for rectangular wings, and its own conservation laws.
#include "core3d/mesh.hpp"
#include "core3d/scene.hpp"
#include "core3d/streamlines.hpp"
#include "core3d/vortex_lattice.hpp"

#include <doctest/doctest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <string>
#include <vector>

using namespace pfl::flow3d;
using doctest::Approx;

namespace {

constexpr double k_pi = std::numbers::pi;
constexpr double k_degree = k_pi / 180.0;

FlowModel model(std::vector<SceneElement> elements) {
    Scene scene;
    scene.elements = std::move(elements);
    return buildFlowModel(scene);
}

std::vector<std::string> warningsOf(std::vector<SceneElement> elements) {
    Scene scene;
    scene.elements = std::move(elements);
    return sceneWarnings(scene, buildFlowModel(scene));
}

bool mentions(const std::vector<std::string>& warnings, const std::string& text) {
    return std::ranges::any_of(warnings, [&text](const std::string& w) { return w.find(text) != std::string::npos; });
}

Wing rectangle(double span, double chord, double alpha, int chordPanels = 6, int spanPanels = 24) {
    Wing wing;
    wing.span = span;
    wing.rootChord = chord;
    wing.tipChord = chord;
    wing.incidence = alpha;
    wing.chordPanels = chordPanels;
    wing.spanPanels = spanPanels;
    return wing;
}

// Swept, tapered, twisted, cambered and at an odd attitude.
Wing generalWing() {
    Wing wing = rectangle(4.0, 1.3, 6.0 * k_degree, 4, 12);
    wing.position = {0.2, -0.1, 0.3};
    wing.tipChord = 0.6;
    wing.sweep = 0.4;
    wing.dihedral = 0.15;
    wing.twist = -0.05;
    wing.bank = 0.3;
    wing.heading = -0.1;
    wing.nacaCamber = 3;
    return wing;
}

// Points off the wing and its wake, near and far.
const std::vector<Vec3> k_points = {{0.3, 0.2, 1.1}, {-1.5, 0.4, 0.2}, {2.5, 1.0, -0.8}, {0.5, -2.9, 0.4}, {6.0, 3.0, 2.0}, {-8.0, 5.0, -6.0}};

// The induced velocity by adding up the Biot-Savart law over short pieces of every ring.
Vec3 biotSavart(const VortexLattice& l, Vec3 p) {
    Vec3 sum;
    const auto line = [&](Vec3 a, Vec3 b, double gamma, int pieces) {
        const Vec3 piece = (b - a) / pieces;
        for (int i = 0; i < pieces; ++i) {
            const Vec3 r = p - (a + piece * (i + 0.5));
            const double d = length(r);
            sum += cross(piece, r) * (gamma / (4.0 * k_pi * d * d * d));
        }
    };
    constexpr double k_wakeLength = 400.0;
    for (std::size_t i = 0; i < l.rows; ++i) {
        for (std::size_t j = 0; j < l.columns; ++j) {
            const double gamma = l.circulation[l.panel(i, j)];
            const Vec3 a = l.nodes[l.node(i, j)];
            const Vec3 b = l.nodes[l.node(i, j + 1)];
            const Vec3 c = l.nodes[l.node(i + 1, j + 1)];
            const Vec3 d = l.nodes[l.node(i + 1, j)];
            line(a, b, gamma, 60);
            line(b, c, gamma, 60);
            line(d, a, gamma, 60);
            if (i + 1 < l.rows) {
                line(c, d, gamma, 60);
            } else {
                line(c, c + l.wake * k_wakeLength, gamma, 20000);
                line(d + l.wake * k_wakeLength, d, gamma, 20000);
            }
        }
    }
    return sum;
}

double liftSlope(const Wing& wing) { return model({UniformFlow{}, wing}).wingLoads.at(0).lift / wing.incidence; }

} // namespace

TEST_CASE("wing: the lattice's velocity is the Biot-Savart integral over its vortices") {
    Wing wing = generalWing();
    wing.chordPanels = 2;
    wing.spanPanels = 4;
    const FlowModel m = model({UniformFlow{}, wing});
    for (const Vec3 p : {k_points[0], k_points[1], k_points[3]}) {
        const Vec3 expected = biotSavart(m.field.wings[0], p);
        CHECK(length(m.field.wings[0].velocity(p) - expected) < 1e-3 * length(expected));
    }
}

TEST_CASE("wing: velocity is the gradient of the potential, and the gradient tensor that of the velocity") {
    const FlowModel m = model({UniformFlow{1.0, {0.1, 0.05}}, generalWing(), SymmetryPlane{{0.0, 0.0, -9.0}, {0.0, 0.5 * k_pi}}});
    const FlowField& f = m.field;
    constexpr double h = 1e-4;
    const std::array<Vec3, 3> axes = {Vec3{h, 0.0, 0.0}, Vec3{0.0, h, 0.0}, Vec3{0.0, 0.0, h}};
    for (const Vec3 p : k_points) {
        const Vec3 v = f.velocity(p);
        const Gradient g = f.velocityGradient(p);
        const Vec3 slope{f.potential(p + axes[0]) - f.potential(p - axes[0]), f.potential(p + axes[1]) - f.potential(p - axes[1]),
                         f.potential(p + axes[2]) - f.potential(p - axes[2])};
        CHECK(length(slope / (2.0 * h) - v) < 1e-6);
        for (const Vec3 axis : axes) {
            const Vec3 change = (f.velocity(p + axis) - f.velocity(p - axis)) / (2.0 * h);
            CHECK(length(change - g * (axis / h)) < 1e-6);
        }
        CHECK(std::abs(g.trace()) < 1e-12);
    }
}

TEST_CASE("wing: no flow through the surface, whatever else is in the scene") {
    const SymmetryPlane floor{{0.0, 0.0, -1.5}, {0.0, 0.5 * k_pi}};
    Wing tail = rectangle(1.5, 0.5, 0.0, 3, 10);
    tail.position = {2.5, 0.0, 0.5};
    const FlowModel m = model({UniformFlow{}, generalWing(), tail, PointSource{2.0, {-2.0, 0.5, 0.4}},
                               PointDoublet{1.0, {1.0, 0.5, 1.8}, {}}, floor});
    CHECK(m.panelLeakage < 1e-11);
    const VortexLattice& l = m.field.wings[0];
    for (std::size_t k = 0; k < l.controlPoints.size(); ++k) {
        CHECK(std::abs(dot(m.field.velocity(l.controlPoints[k]), l.normals[k])) < 1e-11);
    }
    // The images keep the wall a stream surface.
    CHECK(m.field.wings.size() == 4);
    CHECK(wallLeakage(m.field, ViewSettings{}.box).value() < 1e-12);
}

TEST_CASE("wing: a very long one has the lift and moment of thin-airfoil theory in its middle") {
    const double alpha = 4.0 * k_degree;
    const FlowModel flat = model({UniformFlow{}, rectangle(1000.0, 1.0, alpha)});
    const std::vector<SpanStation>& stations = flat.wingLoads.at(0).stations;
    CHECK(stations[stations.size() / 2].lift == Approx(2.0 * k_pi * std::sin(alpha)).epsilon(0.003));

    // NACA 24xx at zero incidence: alpha_L0 = -2.077 degrees and c_m,c/4 = -0.0531.
    Wing cambered = rectangle(1000.0, 1.0, 0.0, 16, 24);
    cambered.nacaCamber = 2;
    const WingLoads loads = model({UniformFlow{}, cambered}).wingLoads.at(0);
    CHECK(loads.stations[loads.stations.size() / 2].lift == Approx(2.0 * k_pi * 2.077 * k_degree).epsilon(0.005));
    CHECK(loads.moment == Approx(-0.0531).epsilon(0.02));
}

TEST_CASE("wing: lift slope of rectangular wings against published lifting-surface values") {
    CHECK(liftSlope(rectangle(1.0, 1.0, 0.01, 8, 40)) == Approx(1.4602).epsilon(0.002));
    CHECK(liftSlope(rectangle(2.0, 1.0, 0.01, 8, 40)) == Approx(2.4744).epsilon(0.002));
}

TEST_CASE("wing: an elliptical one has the least induced drag, C_L^2 / (pi AR)") {
    Wing elliptical = rectangle(8.0, 1.0, 5.0 * k_degree, 6, 40);
    elliptical.planform = Planform::Elliptical;
    CHECK(elliptical.area() == Approx(0.25 * k_pi * 8.0));
    const FlowModel m = model({UniformFlow{}, elliptical});
    const WingLoads& loads = m.wingLoads.at(0);
    CHECK(loads.spanEfficiency() == Approx(1.0).epsilon(0.005));
    CHECK(loads.inducedDrag == Approx(loads.lift * loads.lift / (k_pi * elliptical.aspectRatio())).epsilon(0.005));

    const double e = model({UniformFlow{}, rectangle(8.0, 1.0, 5.0 * k_degree, 6, 40)}).wingLoads.at(0).spanEfficiency();
    CHECK(e < loads.spanEfficiency());
    CHECK(e > 0.9);
}

TEST_CASE("wing: the drags of several wings add up to the drag of their wakes") {
    Wing front = rectangle(5.0, 1.0, 5.0 * k_degree);
    Wing rear = rectangle(2.0, 0.6, 1.0 * k_degree, 4, 14);
    rear.position = {3.0, 0.4, 0.6};
    const FlowModel m = model({UniformFlow{}, front, rear});
    REQUIRE(m.wingLoads.size() == 2);
    double sum = 0.0;
    for (const WingLoads& w : m.wingLoads) sum += w.inducedDrag * w.shape.area();
    CHECK(sum == Approx(m.wakeDragArea).epsilon(0.005));

    // The rear wing sits in the downwash of the front one.
    CHECK(m.wingLoads[1].lift < model({UniformFlow{}, rear}).wingLoads.at(0).lift);
    // Beside it, in the upwash, it needs less thrust than alone.
    Wing beside = rectangle(3.0, 0.7, 5.0 * k_degree);
    Wing leader = beside;
    beside.position = {3.0, 3.2, 0.0};
    const FlowModel formation = model({UniformFlow{}, leader, beside});
    const WingLoads alone = model({UniformFlow{}, beside}).wingLoads.at(0);
    CHECK(formation.wingLoads[1].lift > alone.lift);
    CHECK(formation.wingLoads[1].inducedDrag < alone.inducedDrag);
}

TEST_CASE("wing: more lift for less drag near the ground, and none of it far away") {
    const Wing wing = rectangle(5.0, 1.0, 5.0 * k_degree);
    const WingLoads alone = model({UniformFlow{}, wing}).wingLoads.at(0);
    const auto above = [&wing](double height) {
        return model({UniformFlow{}, wing, SymmetryPlane{{0.0, 0.0, -height}, {0.0, 0.5 * k_pi}}}).wingLoads.at(0);
    };
    const WingLoads low = above(0.6);
    CHECK(low.lift > 1.05 * alone.lift);
    CHECK(low.spanEfficiency() > 1.2 * alone.spanEfficiency());
    CHECK(above(500.0).lift == Approx(alone.lift).epsilon(1e-4));
}

TEST_CASE("wing: a wall down the middle of a symmetric one changes nothing") {
    const Wing wing = rectangle(4.0, 1.0, 5.0 * k_degree);
    const FlowModel alone = model({UniformFlow{}, wing});
    const FlowModel walled = model({UniformFlow{}, wing, SymmetryPlane{{}, {0.5 * k_pi, 0.0}}});
    CHECK(walled.field.wings.size() == 1);
    CHECK(walled.wingLoads.at(0).lift == Approx(alone.wingLoads.at(0).lift));
    CHECK(wallLeakage(walled.field, ViewSettings{}.box).value() < 1e-12);
}

TEST_CASE("wing: the loads do not depend on where the scene points or how fast the stream is") {
    const Wing wing = generalWing();
    const auto loadsOf = [](Wing w, double speed, double turn) {
        w.heading += turn;
        w.position = {std::cos(turn) * w.position.x - std::sin(turn) * w.position.y,
                      std::sin(turn) * w.position.x + std::cos(turn) * w.position.y, w.position.z};
        return model({UniformFlow{speed, {turn, 0.0}}, w}).wingLoads.at(0);
    };
    const WingLoads a = loadsOf(wing, 1.0, 0.0);
    const WingLoads b = loadsOf(wing, 37.0, 2.1);
    CHECK(b.alpha == Approx(a.alpha));
    CHECK(b.lift == Approx(a.lift));
    CHECK(b.inducedDrag == Approx(a.inducedDrag));
    CHECK(b.sideForce == Approx(a.sideForce));
    CHECK(b.moment == Approx(a.moment));

    // Banked by 90 degrees, a wing is a fin with the same loads.
    Wing fin = rectangle(4.0, 1.0, 5.0 * k_degree);
    const double lift = model({UniformFlow{}, fin}).wingLoads.at(0).lift;
    fin.bank = 0.5 * k_pi;
    CHECK(model({UniformFlow{}, fin}).wingLoads.at(0).lift == Approx(lift));
}

TEST_CASE("wing: the pressure differences and the lift along the span add up to the lift") {
    const Wing wing = rectangle(5.0, 1.0, 3.0 * k_degree);
    const FlowModel m = model({UniformFlow{}, wing});
    const WingLoads& w = m.wingLoads.at(0);
    const VortexLattice& l = m.field.wings[0];
    REQUIRE(w.stations.size() == l.columns);
    REQUIRE(w.deltaCp.size() == l.controlPoints.size());
    double fromPressure = 0.0;
    double fromStations = 0.0;
    for (std::size_t j = 0; j < l.columns; ++j) {
        const double width = l.corners[l.node(0, j + 1)].y - l.corners[l.node(0, j)].y;
        for (std::size_t i = 0; i < l.rows; ++i) fromPressure += w.deltaCp[l.panel(i, j)] * width / static_cast<double>(l.rows);
        fromStations += w.stations[j].lift * w.stations[j].chord * width;
    }
    // C_L also has the small force on the chordwise vortices, which lie between the strips.
    CHECK(fromStations / wing.area() == Approx(w.lift).epsilon(1e-3));
    CHECK(fromPressure / wing.area() == Approx(w.lift).epsilon(0.01));
    CHECK(w.stations.front().lift == Approx(w.stations.back().lift));
    CHECK(w.stations.front().eta == Approx(-w.stations.back().eta));
}

TEST_CASE("wing: without a stream there are no loads") {
    const FlowModel still = model({Wing{}});
    CHECK(still.field.empty());
    CHECK(still.wingLoads.empty());
    CHECK(still.wakeDragArea == 0.0);
    // In the flow of a source it still turns the flow.
    const FlowModel source = model({Wing{}, PointSource{5.0, {-2.0, 0.0, -0.5}}});
    CHECK(source.wingLoads.empty());
    CHECK(source.panelLeakage < 1e-11);
}

TEST_CASE("wing: warnings where the numbers would mislead") {
    const SymmetryPlane floor{{}, {0.0, 0.5 * k_pi}};
    CHECK(warningsOf({UniformFlow{}, Wing{}}).empty());
    Wing wing;
    wing.incidence = 20.0 * k_degree;
    CHECK(mentions(warningsOf({UniformFlow{}, wing}), "stall"));
    wing = {};
    wing.heading = k_pi;
    CHECK(mentions(warningsOf({UniformFlow{}, wing}), "trailing edge"));
    wing = {};
    CHECK(mentions(warningsOf({UniformFlow{}, wing, floor}), "goes through wall"));
    wing.position.z = -1.0;
    CHECK(mentions(warningsOf({UniformFlow{}, wing, floor}), "behind wall"));
}

TEST_CASE("wing: bad shapes are refused") {
    CHECK_FALSE(elementError(Wing{}).has_value());
    const auto refused = [](auto change) {
        Wing wing;
        change(wing);
        return elementError(wing).has_value();
    };
    CHECK(refused([](Wing& w) { w.span = 0.0; }));
    CHECK(refused([](Wing& w) { w.rootChord = -1.0; }));
    CHECK(refused([](Wing& w) { w.tipChord = -0.1; }));
    CHECK(refused([](Wing& w) { w.sweep = 0.5 * k_pi; }));
    CHECK(refused([](Wing& w) { w.nacaCamber = 12; }));
    CHECK(refused([](Wing& w) { w.chordPanels = 0; }));
    CHECK(refused([](Wing& w) { w.spanPanels = 1000; }));
    CHECK(refused([](Wing& w) { w.position.x = std::nan(""); }));
    CHECK_FALSE(refused([](Wing& w) { w.tipChord = 0.0; }));
}

TEST_CASE("wing: streamlines wind round its tips the way the lift demands") {
    const FlowModel m = model({UniformFlow{}, Wing{}});
    const Box3 box = ViewSettings{}.box;
    const std::vector<Streamline> with = computeStreamlines(m.field, {.box = box}, 1.0);
    const std::vector<Streamline> without = computeStreamlines(model({UniformFlow{}}).field, {.box = box}, 1.0);
    CHECK(with.size() > without.size()); // the extra ones round the tips
    for (const Streamline& line : with) {
        for (const Vec3 p : line.points) CHECK(isFinite(p));
    }
    // Behind the wing the air goes down in the middle, and up outside the tips.
    CHECK(m.field.velocity({3.0, 0.0, 0.5}).z < 0.0);
    CHECK(m.field.velocity({3.0, 2.6, 0.0}).z > 0.0);
    // Outwards below it, inwards above it.
    CHECK(m.field.velocity({3.0, 1.5, -0.4}).y > 0.0);
    CHECK(m.field.velocity({3.0, 1.5, 0.4}).y < 0.0);
}

TEST_CASE("wing: a sphere beside it is still one closed body") {
    const FlowModel m = model({UniformFlow{}, Wing{}, PointDoublet{sphereDoubletStrength(0.7, 1.0), {0.0, 0.0, 1.3}, {}}});
    const Box3 box = ViewSettings{}.box;
    const std::vector<BodySurface> bodies = findBodies(m.field, findStagnationPoints(m.field, box, 1.0), box);
    REQUIRE(bodies.size() == 1);
    CHECK(bodies[0].closed);
    CHECK(bodies[0].maxSpeed == Approx(1.55).epsilon(0.05));
    CHECK(m.wingLoads.size() == 1);
}

TEST_CASE("wing: the mesh has valid indices and colours every panel by its pressure difference") {
    const FlowModel m = model({UniformFlow{}, generalWing()});
    const VortexLattice& l = m.field.wings[0];
    Mesh mesh;
    std::size_t asked = 0;
    addWing(mesh, l, m.wingLoads.at(0).deltaCp, m.field, [&asked](double) {
        ++asked;
        return Color{0xffffffff};
    });
    CHECK(asked >= l.controlPoints.size());
    CHECK(mesh.indices.size() >= 6 * l.controlPoints.size());
    const std::size_t surface = mesh.indices.size();
    addWake(mesh, l, m.field, ViewSettings{}.box, 0.01, Color{0xffffffff});
    CHECK(mesh.indices.size() > surface);
    CHECK(mesh.indices.size() % 3 == 0);
    CHECK(std::ranges::all_of(mesh.indices, [&mesh](std::uint32_t i) { return i < mesh.vertices.size(); }));
}
