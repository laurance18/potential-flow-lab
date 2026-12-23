// 3D mode, solid bodies in a scene: their loads against exact results, with wings and walls, and what drifts past them.
#include "core3d/dye.hpp"
#include "core3d/mesh.hpp"
#include "core3d/particles.hpp"
#include "core3d/scene.hpp"
#include "core3d/slice.hpp"
#include "core3d/streamlines.hpp"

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

FlowModel modelOf(std::vector<SceneElement> elements) {
    Scene scene;
    scene.elements = std::move(elements);
    return buildFlowModel(scene);
}

Body sphere(Vec3 centre, double radius, int rows = 16, int columns = 24) {
    return {.position = centre, .length = 2.0 * radius, .width = 2.0 * radius, .height = 2.0 * radius, .lengthPanels = rows, .roundPanels = columns};
}

bool mentions(const std::vector<std::string>& warnings, const std::string& text) {
    return std::ranges::any_of(warnings, [&text](const std::string& w) { return w.find(text) != std::string::npos; });
}

std::vector<std::string> warningsOf(const Scene& scene) { return sceneWarnings(scene, buildFlowModel(scene)); }

// In the ellipsoid through the nodes, with its axes smaller by `margin`.
bool inside(const Body& body, Vec3 p, double margin) {
    const Vec3 d = p - body.position;
    const double x = dot(d, body.lengthAxis()) / (0.5 * body.length - margin);
    const double y = dot(d, body.widthAxis()) / (0.5 * body.width - margin);
    const double z = dot(d, body.heightAxis()) / (0.5 * body.height - margin);
    return x * x + y * y + z * z < 1.0;
}

} // namespace

TEST_CASE("3D body: the axes of a body turn as a wing's do") {
    const Body body{.incidence = 10.0 * k_degree, .bank = 20.0 * k_degree, .heading = 30.0 * k_degree};
    const Wing wing{.incidence = 10.0 * k_degree, .bank = 20.0 * k_degree, .heading = 30.0 * k_degree};
    CHECK(length(cross(body.lengthAxis(), body.widthAxis()) - body.heightAxis()) < 1e-15);
    CHECK(length(body.widthAxis() - wing.turned({0.0, 1.0, 0.0})) < 1e-15);
    CHECK(angleOfAttack(body, {1.0, 0.0, 0.0}) == Approx(angleOfAttack(wing, {1.0, 0.0, 0.0})));
    CHECK(angleOfAttack(Body{.incidence = 0.2}, {1.0, 0.0, 0.0}) == Approx(0.2));
    CHECK(Body{.incidence = 0.2}.lengthAxis().z < 0.0); // nose up, tail down
    CHECK(Body{.length = 2.0, .width = 2.0, .height = 2.0}.volume() == Approx(4.0 / 3.0 * k_pi));
    CHECK(elementError(Body{.width = 0.0}).has_value());
    CHECK(elementError(Body{.roundPanels = 18}).has_value());
    CHECK(elementError(Body{.lengthPanels = 100}).has_value());
    CHECK_FALSE(elementError(Body{}).has_value());
}

TEST_CASE("3D fuselage: its outline, volume and rings") {
    Body body{.length = 5.0, .width = 0.7, .height = 0.8, .lengthPanels = 24, .shape = BodyShape::Fuselage, .noseShare = 0.16, .tailShare = 0.4};
    CHECK(body.widthAt(0.0) == 0.0);
    CHECK(body.widthAt(0.16) == Approx(1.0));
    CHECK(body.widthAt(0.4) == 1.0);
    CHECK(body.widthAt(0.8) == Approx(0.75));
    CHECK(body.widthAt(1.0) == 0.0);
    double filled = 0.0;
    for (int i = 0; i < 20'000; ++i) filled += std::pow(body.widthAt((i + 0.5) / 20'000), 2.0) / 20'000;
    CHECK(body.volume() == Approx(filled * body.frontalArea() * body.length).epsilon(1e-6));
    CHECK(Body{}.volume() == Approx(k_pi / 6.0 * 2.4 * 0.8 * 0.8));

    // For any proportions the rings go from the nose to the tail, and the panels make a convex body without gaps.
    for (const auto& [nose, tail, length] : {std::array{0.16, 0.4, 5.0}, std::array{0.02, 0.98, 2.0}, std::array{0.98, 0.02, 2.0}, std::array{0.3, 0.02, 0.4}, std::array{0.02, 0.02, 20.0}}) {
        body.noseShare = nose;
        body.tailShare = tail;
        body.length = length;
        REQUIRE_FALSE(elementError(body).has_value());
        const SurfaceGrid grid = bodyGrid(body);
        for (std::size_t i = 0; i < grid.rows; ++i) CHECK(grid.nodes[grid.node(i, 0)].x < grid.nodes[grid.node(i + 1, 0)].x);
        const SourcePanels panels = makeSourcePanels(grid, 0, 0);
        Vec3 sum;
        for (const SourcePanel& panel : panels.panels) {
            CHECK(panel.area > 0.0);
            sum += panel.normal * panel.area;
        }
        CHECK(pfl::flow3d::length(sum) < 1e-12 * panels.area());
        CHECK(std::ranges::all_of(grid.nodes, [&](Vec3 p) { return panels.nearest(p).height < 1e-9; }));
        CHECK(modelOf({UniformFlow{1.0, {0.1, 0.1}}, body}).panelLeakage < 1e-11);
    }
    body.noseShare = 0.7;
    body.tailShare = 0.4;
    CHECK(elementError(body).has_value());
    body.noseShare = 0.0;
    CHECK(elementError(body).has_value());
}

TEST_CASE("3D fuselage: loads and stagnation points settle, and beside a wall and a wing all is solved together") {
    std::vector<double> moments;
    for (const int rows : {16, 24, 40}) {
        const Body body{.length = 5.0, .width = 0.7, .height = 0.8, .incidence = 6.0 * k_degree, .lengthPanels = rows, .shape = BodyShape::Fuselage};
        const FlowModel model = modelOf({UniformFlow{}, body});
        const BodyLoads& loads = model.bodyLoads.at(0);
        CHECK(length(loads.force) < 1e-12); // though its ends are not alike
        CHECK(loads.stagnationPoints.size() == 2);
        moments.push_back(loads.moment);
    }
    CHECK(moments[0] == Approx(moments[2]).epsilon(0.01));
    CHECK(moments[1] == Approx(moments[2]).epsilon(0.005));

    // On the ground the lower half is its image.
    const Body lying{.length = 4.0, .shape = BodyShape::Fuselage};
    CHECK(modelOf({UniformFlow{}, lying, SymmetryPlane{}}).field.bodies.size() == 1);
    const FlowModel all = modelOf({UniformFlow{}, Body{.position = {0.0, 0.0, 0.8}, .length = 4.0, .shape = BodyShape::Fuselage}, SymmetryPlane{}, Wing{.position = {0.0, 0.0, 1.8}, .span = 3.0}});
    CHECK(all.panelLeakage < 1e-12);
}

TEST_CASE("3D fuselage: streamlines go round it to the end of the tail") {
    const Body body{.length = 3.6, .width = 0.8, .height = 0.8, .incidence = 8.0 * k_degree, .lengthPanels = 24, .shape = BodyShape::Fuselage};
    const FlowModel model = modelOf({UniformFlow{}, body});
    const Box3 narrow{{-2.6, -1.0, -1.0}, {2.6, 1.0, 1.0}};
    const std::vector<Streamline> lines = computeStreamlines(model.field, {.box = narrow, .pattern = SeedPattern::Grid, .density = 25}, 1.0);
    REQUIRE(lines.size() > 400);
    std::size_t ended = 0;
    for (const Streamline& line : lines) {
        CHECK(std::ranges::all_of(line.points, [&](Vec3 p) { return model.field.bodies[0].clearance(p) > -0.03; }));
        const Vec3 last = line.points.back();
        if (std::max({last.x / narrow.max.x, std::abs(last.y), std::abs(last.z)}) < 0.95) ++ended;
    }
    CHECK(ended <= 4);
}

TEST_CASE("3D body: a source pulls a sphere, and one sphere another in a stream") {
    // F = rho L^2 a^3 / (4 pi f (f^2 - a^2)^2), towards the source at the distance f.
    constexpr double strength = 2.0;
    constexpr double f = 2.0;
    const double exact = strength * strength / (4.0 * k_pi * f * (f * f - 1.0) * (f * f - 1.0));
    double last = 1.0;
    for (const int rows : {12, 24}) {
        const FlowModel model = modelOf({PointSource{strength, {0.0, f, 0.0}}, sphere({}, 1.0, rows, rows * 4 / 3)});
        const BodyLoads& loads = model.bodyLoads.at(0);
        const double error = std::abs(loads.force.y - exact) / exact;
        CHECK(error < 0.4 * last);
        last = error;
        CHECK(std::abs(loads.force.x) + std::abs(loads.force.z) < 1e-12);
        CHECK(length(loads.turning) < 2e-3 * exact);
        CHECK(loads.lift == 0.0); // coefficients need a stream
    }
    CHECK(last < 0.025);

    // Side by side the flow is faster between them: they attract. In line they repel. The forces are equal and opposite.
    for (const Vec3 apart : {Vec3{0.0, 2.6, 0.0}, Vec3{2.6, 0.0, 0.0}}) {
        const FlowModel model = modelOf({UniformFlow{}, sphere({}, 1.0), sphere(apart, 1.0)});
        const Vec3 first = model.bodyLoads.at(0).force;
        CHECK(length(first + model.bodyLoads.at(1).force) < 1e-9);
        CHECK((dot(first, apart) > 0.0) == (apart.x == 0.0));
    }
}

TEST_CASE("3D body: beside a wall it has the flow of two bodies") {
    const Body body{.position = {0.1, 0.0, 0.8}, .incidence = 8.0 * k_degree, .heading = 5.0 * k_degree};
    const FlowModel wall = modelOf({UniformFlow{}, body, SymmetryPlane{}});
    Body below = body;
    below.position.z = -0.8;
    below.incidence = -body.incidence;
    const FlowModel two = modelOf({UniformFlow{}, body, below});
    CHECK(wall.field.bodies.size() == 2);
    CHECK(wall.imagesExact);
    CHECK(wall.panelLeakage < 1e-12);
    for (const Vec3 p : {Vec3{0.3, 1.0, 0.5}, Vec3{-1.8, 0.1, 0.2}, Vec3{1.6, -0.4, 1.7}}) CHECK(length(wall.field.velocity(p) - two.field.velocity(p)) < 1e-10);
    CHECK(wall.bodyLoads[0].lift == Approx(two.bodyLoads[0].lift).epsilon(1e-4));
    CHECK(wall.bodyLoads[0].lift < 0.0); // the ground pulls it down
}

TEST_CASE("3D body: half a sphere on the ground is its own image") {
    Scene scene;
    scene.elements = {UniformFlow{}, SymmetryPlane{}, sphere({}, 1.0)};
    const FlowModel dome = buildFlowModel(scene);
    const FlowModel whole = modelOf({UniformFlow{}, sphere({}, 1.0)});
    CHECK(dome.field.bodies.size() == 1);
    CHECK(length(dome.field.velocity({0.4, 0.9, 1.0}) - whole.field.velocity({0.4, 0.9, 1.0})) < 1e-12);
    CHECK(sceneWarnings(scene, dome).empty());

    std::get<Body>(scene.elements[2]).position.z = 0.4;
    CHECK(mentions(warningsOf(scene), "goes through wall"));
    std::get<Body>(scene.elements[2]).position.z = -1.5;
    CHECK(mentions(warningsOf(scene), "behind wall"));
    // Between two walls there are images without end: they are cut off, and it says so.
    std::get<Body>(scene.elements[2]).position.z = 1.5;
    scene.elements.push_back(SymmetryPlane{{0.0, 0.0, 3.0}, {0.0, -0.5 * k_pi}});
    const FlowModel channel = buildFlowModel(scene);
    CHECK_FALSE(channel.imagesExact);
    CHECK(channel.field.bodies.size() == 9);
}

TEST_CASE("3D body: with a wing, everything is solved together") {
    const Wing wing{.position = {0.0, 0.0, 0.8}, .span = 4.0, .incidence = 5.0 * k_degree, .chordPanels = 5, .spanPanels = 16};
    const FlowModel alone = modelOf({UniformFlow{}, wing});
    const FlowModel both = modelOf({UniformFlow{}, wing, Body{.position = {0.3, 0.0, 0.1}}});
    CHECK(both.panelLeakage < 1e-12);
    CHECK(both.wingLoads[0].lift < alone.wingLoads[0].lift);
    CHECK(std::abs(both.bodyLoads[0].sideForce) < 1e-9); // the same on the left and right
    // Without incidence the fast flow in the gap sucks them together.
    const FlowModel flat = modelOf({UniformFlow{}, Wing{.position = {0.0, 0.0, 0.8}, .span = 4.0, .incidence = 0.0, .chordPanels = 5, .spanPanels = 16}, Body{.position = {0.3, 0.0, 0.1}}});
    CHECK(flat.wingLoads[0].lift < 0.0);
    CHECK(flat.bodyLoads[0].lift > 0.0);
    CHECK(both.wingLoads[0].lift / alone.wingLoads[0].lift > 0.8);
    // Far away the body does nothing to it.
    const FlowModel far = modelOf({UniformFlow{}, wing, Body{.position = {0.0, 60.0, 0.0}}});
    CHECK(far.wingLoads[0].lift == Approx(alone.wingLoads[0].lift).epsilon(1e-6));
    // The potential and the gradient belong to the velocity.
    constexpr double h = 1e-5;
    const Vec3 p{0.7, 0.4, -0.7};
    const Vec3 dx = (both.field.velocity(p + Vec3{h, 0.0, 0.0}) - both.field.velocity(p - Vec3{h, 0.0, 0.0})) / (2.0 * h);
    CHECK(length(both.field.velocityGradient(p) * Vec3{1.0, 0.0, 0.0} - dx) < 1e-7);
    CHECK((both.field.potential(p + Vec3{h, 0.0, 0.0}) - both.field.potential(p - Vec3{h, 0.0, 0.0})) / (2.0 * h) == Approx(both.field.velocity(p).x).epsilon(1e-8));
}

TEST_CASE("3D body: the quick flow is the exact one to 1e-4, and nothing of it crosses a wall") {
    const std::vector<Body> shapes = {Body{}, Body{.length = 2.0, .width = 2.0, .height = 0.5, .incidence = 0.3, .bank = 0.2, .lengthPanels = 24, .roundPanels = 32},
                                      Body{.length = 0.6, .width = 2.0, .height = 1.4, .heading = 0.4, .lengthPanels = 11, .roundPanels = 20}};
    for (const Body& body : shapes) {
        const FlowModel model = modelOf({UniformFlow{1.0, {0.3, 0.1}}, body, SymmetryPlane{{0.0, 0.0, -1.6}, {0.2, 0.45 * k_pi}}});
        const FlowField& field = model.field;
        REQUIRE(field.bodies.size() == 2);
        CHECK(field.bodies[0].groups.size() == 2 * field.bodies[0].panels.size() - 1);
        double worst = 0.0;
        double worstPotential = 0.0;
        double worstGradient = 0.0;
        for (int i = 0; i < 900; ++i) { // from the surface outwards
            const SourcePanel& panel = field.bodies[0].panels[static_cast<std::size_t>(i * 7) % field.bodies[0].panels.size()];
            const Vec3 p = panel.centre + panel.normal * (1e-4 * std::pow(1.012, i));
            worst = std::max(worst, length(field.quickVelocity(p) - field.velocity(p)));
            worstPotential = std::max(worstPotential, std::abs(field.quickPotential(p) - field.potential(p)));
            const Vec3 e{0.6, 0.0, 0.8};
            worstGradient = std::max(worstGradient, length(field.quickVelocityGradient(p) * e - field.velocityGradient(p) * e));
        }
        CHECK(worst < 1.5e-4);
        CHECK(worst > 1e-8); // it is another way
        CHECK(worstPotential < 1e-4);
        CHECK(worstGradient < 5e-3);

        const SymmetryPlane& wall = field.walls[0];
        const Vec3 n = wall.normal.unit();
        const auto [u, v] = frameAround(n);
        for (int i = -10; i <= 10; ++i) {
            for (int k = -10; k <= 10; ++k) CHECK(std::abs(dot(field.quickVelocity(wall.point + u * (0.3 * i) + v * (0.3 * k)), n)) < 1e-12);
        }
    }
    // The potential, the velocity and its gradient of one group belong together.
    const PanelGroup group = modelOf({UniformFlow{}, Body{.incidence = 0.3}, PointSource{1.0, {0.0, 1.0, 1.0}}}).field.bodies[0].groups[0];
    const Vec3 r{2.0, 1.1, -0.7};
    constexpr double h = 1e-4;
    for (const Vec3 e : {Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}}) {
        CHECK((potential(group, r + e * h) - potential(group, r - e * h)) / (2.0 * h) == Approx(dot(velocity(group, r), e)).epsilon(1e-6));
        CHECK(length((velocity(group, r + e * h) - velocity(group, r - e * h)) / (2.0 * h) - velocityGradient(group, r) * e) < 1e-7);
    }
}

TEST_CASE("3D body: stagnation points on a sphere and an ellipsoid") {
    for (const Direction stream : {Direction{0.0, 0.0}, Direction{0.4, 0.3}, Direction{0.0, 0.5 * k_pi}, Direction{1.1, -0.7}}) {
        const FlowModel model = modelOf({UniformFlow{1.0, stream}, sphere({0.2, 0.1, 0.0}, 1.0)});
        const std::vector<StagnationPoint> points = stagnationPoints(model, ViewSettings{}.box, 1.0);
        REQUIRE(points.size() == 2);
        for (const double side : {-1.0, 1.0}) {
            const Vec3 exact = Vec3{0.2, 0.1, 0.0} + stream.unit() * side;
            CHECK(std::ranges::any_of(points, [&](const StagnationPoint& p) { return length(p.position - exact) < 0.04; }));
        }
        CHECK(points[0].body == std::optional<std::size_t>(0));
        CHECK(findBodies(model.field, points, ViewSettings{}.box).empty()); // it has its own surface
    }
    // Where the normal is along w (see the ellipsoid check): below the nose and above the tail.
    const FlowModel model = modelOf({UniformFlow{}, Body{.length = 3.0, .width = 1.0, .height = 1.0, .incidence = 0.25}});
    const std::vector<StagnationPoint> points = stagnationPoints(model, ViewSettings{}.box, 1.0);
    REQUIRE(points.size() == 2);
    CHECK(length(points[0].position + points[1].position) < 1e-6);
    const Vec3 nose = points[0].position.x < 0.0 ? points[0].position : points[1].position;
    CHECK(dot(nose, model.bodies[0].heightAxis()) < -0.05);
}

TEST_CASE("3D body: streamlines, particles and dye go round it") {
    const Body body{.position = {0.0, 0.1, 0.0}, .length = 2.6, .width = 1.0, .height = 0.7, .incidence = 12.0 * k_degree, .heading = 10.0 * k_degree};
    const FlowModel model = modelOf({UniformFlow{}, body});
    const Box3 box = ViewSettings{}.box;
    const double tolerance = 0.03; // the flat panels lie a little inside the ellipsoid, and lines may dip in a little

    // Lines close together, many of them straight at it. All go on out of the box but those that end on a stagnation point.
    const Box3 narrow{{-2.6, -1.0, -1.0}, {2.6, 1.0, 1.0}};
    const std::vector<Streamline> lines = computeStreamlines(model.field, {.box = narrow, .pattern = SeedPattern::Grid, .density = 33}, 1.0);
    REQUIRE(lines.size() > 800);
    std::size_t ended = 0;
    for (const Streamline& line : lines) {
        CHECK(std::ranges::none_of(line.points, [&](Vec3 p) { return inside(body, p, tolerance); }));
        const Vec3 last = line.points.back();
        if (std::max({last.x / narrow.max.x, std::abs(last.y), std::abs(last.z)}) < 0.95) ++ended;
    }
    CHECK(ended <= 4);

    ParticleSystem particles(1500);
    const ParticleSettings settings{.box = {{-1.8, -1.0, -1.0}, {1.8, 1.0, 1.0}}, .maxAge = 30.0, .maxStepLength = 0.04};
    particles.respawnAll(model.field, settings);
    for (int i = 0; i < 200; ++i) particles.step(model.field, 0.04, settings);
    CHECK(std::ranges::none_of(particles.particles(), [&](const Particle& q) { return inside(body, q.position, tolerance); }));
    CHECK(std::ranges::count_if(particles.particles(), [&](const Particle& q) { return length(q.position - body.position) < 1.5; }) > 5);

    std::vector<DyeEmitter> emitters;
    for (int i = -2; i <= 2; ++i) emitters.push_back({{-1.8, 0.1, 0.3 + 0.1 * i}, 0});
    DyeSystem dye;
    dye.settings() = {.bounds = box, .maxAge = 20.0, .releaseInterval = 0.2, .maxStepLength = 0.04};
    for (int i = 0; i < 160; ++i) {
        dye.step(1.0 / 30.0, emitters, [&](Vec3 p) { return model.field.guidedVelocity(p); }, [&](Vec3 p) { return model.field.follows(p); });
    }
    std::size_t behind = 0;
    for (const DyeStreak& streak : dye.streaks()) {
        CHECK(std::ranges::none_of(streak.points, [&](const DyePoint& q) { return inside(body, q.pos, tolerance); }));
        if (std::ranges::any_of(streak.points, [](const DyePoint& q) { return q.pos.x > 1.8; })) ++behind;
    }
    CHECK(behind >= 4);
}

TEST_CASE("3D body: the slice stops at it, and the picture closes the gap") {
    const Body body = sphere({}, 1.0);
    const FlowModel model = modelOf({UniformFlow{}, body});
    const SliceGrid grid = sampleSlice(model.field, ViewSettings{}.box, {.show = true, .axis = SliceAxis::Y}, 61);
    const SliceGrid closed = closedAtBodies(grid, model.field);
    int filled = 0;
    for (std::size_t i = 0; i < grid.velocities.size(); ++i) {
        const Vec3 p = grid.point(i % grid.columns, i / grid.columns);
        CHECK(isFinite(grid.velocities[i]) == !model.field.bodies[0].contains(p));
        if (isFinite(grid.velocities[i])) {
            CHECK(closed.velocities[i] == grid.velocities[i]);
        } else if (isFinite(closed.velocities[i])) {
            ++filled;
            CHECK(length(closed.velocities[i]) == Approx(1.5 * std::abs(p.z) / length(p)).epsilon(0.1));
        }
    }
    CHECK(filled > 20);
}

TEST_CASE("3D body: the drawn surface") {
    const FlowModel model = modelOf({UniformFlow{}, SymmetryPlane{}, sphere({}, 1.0)});
    Mesh mesh;
    addBody(mesh, model.field.bodies[0], model.bodyLoads[0].velocities, model.field, [](double) { return Color{0xffffffff}; });
    CHECK(mesh.indices.size() == 3 * 2 * 15 * 24 / 2); // the upper half: rows of quadrilaterals between two of triangles
    for (std::size_t i = 0; i < mesh.indices.size(); i += 3) {
        const auto at = [&](std::size_t k) { return mesh.vertices[mesh.indices[i + k]]; };
        const auto point = [&](std::size_t k) { return Vec3{at(k).position[0], at(k).position[1], at(k).position[2]}; };
        const Vec3 n = cross(point(1) - point(0), point(2) - point(0));
        CHECK(dot(n, point(0) + point(1) + point(2)) > 0.0); // facing outwards
        CHECK(point(0).z > -1e-6);
    }
    std::vector<LineVertex> lines;
    addBodyLines(lines, model.field.bodies[0], model.field, Color{0}, 0.01);
    CHECK_FALSE(lines.empty());
}

TEST_CASE("3D body: what the scene warns of") {
    Scene scene;
    scene.elements = {UniformFlow{}, Body{}};
    CHECK(warningsOf(scene).empty());
    const auto with = [&scene](SceneElement extra) {
        Scene other = scene;
        other.elements.push_back(std::move(extra));
        return warningsOf(other);
    };
    CHECK(mentions(with(PointSource{1.0, {0.2, 0.0, 0.0}}), "inside body #2"));
    CHECK(with(PointSource{1.0, {-2.0, 0.0, 0.0}}).empty());
    CHECK(mentions(with(VortexLine{1.0, {0.0, 0.0, 0.0}, {0.0, 0.5 * k_pi}}), "goes through body #2"));
    CHECK(mentions(with(Body{.position = {0.5, 0.3, 0.0}}), "overlap"));
    CHECK(mentions(with(Body{.length = 0.2, .width = 0.1, .height = 0.1}), "overlap")); // one within the other
    CHECK(mentions(with(Wing{.position = {0.0, 0.0, 0.0}}), "goes into body #2"));
    CHECK(mentions(with(Wing{.position = {-3.0, 0.0, 0.0}}), "wake of wing #3 runs straight into body #2"));
    CHECK_FALSE(mentions(with(Wing{.position = {-3.0, 0.0, 1.0}}), "body #2"));
    CHECK_FALSE(mentions(with(Wing{.position = {3.0, 0.0, 0.0}}), "body #2")); // behind it
    scene.elements[1] = Body{.position = {ViewSettings{}.box.max.x, 0.0, 0.0}};
    CHECK(mentions(warningsOf(scene), "reaches out of the region"));
    scene.elements[1] = Body{.length = 3.0, .width = 0.1, .height = 1.0};
    CHECK(mentions(warningsOf(scene), "thin for its panels"));
}
