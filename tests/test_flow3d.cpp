// 3D mode, physics: elementary flows, wall images, streamlines and body surfaces against exact results.
#include "core3d/camera.hpp"
#include "core3d/mesh.hpp"
#include "core3d/particles.hpp"
#include "core3d/scene.hpp"
#include "core3d/streamlines.hpp"

#include <doctest/doctest.h>

#include <cmath>
#include <limits>
#include <numbers>
#include <random>
#include <vector>

using namespace pfl::flow3d;
using doctest::Approx;

namespace {

constexpr double k_pi = std::numbers::pi;
constexpr double k_quarterTurn = 0.5 * k_pi;

FlowModel model(std::vector<SceneElement> elements) {
    Scene scene;
    scene.elements = std::move(elements);
    return buildFlowModel(scene);
}

// Uniform flow at unit speed along `stream` with the doublet of a sphere of radius `radius` at `centre`.
std::vector<SceneElement> sphere(double radius, Vec3 centre = {}, Direction stream = {}) {
    return {UniformFlow{1.0, stream}, PointDoublet{sphereDoubletStrength(radius, 1.0), centre, stream}};
}

std::vector<BodySurface> bodiesOf(const FlowModel& m, const Box3& box = ViewSettings{}.box) {
    return findBodies(m.field, findStagnationPoints(m.field, box, typicalSpeed(m.field, box)), box);
}

double distanceBetween(Vec3 a, Vec3 b) { return length(a - b); }

} // namespace

TEST_CASE("3D: velocity is the gradient of the potential, and the gradient tensor that of the velocity") {
    FlowField field;
    field.freeStream = {0.7, -0.2, 0.4};
    field.sources = {{3.0, {0.5, 0.2, -0.3}}, {-2.0, {-1.0, 0.8, 0.1}}};
    field.doublets = {{2.5, {-0.4, -0.9, 0.6}, {0.7, -0.5}}};
    field.lines = {{1.7, {0.2, -1.4, 0.3}, {0.4, 0.9}}};
    field.rings = {{-2.2, {-1.1, 0.7, -0.5}, {-0.6, 0.8}, 0.8}};
    std::mt19937 rng(1);
    std::uniform_real_distribution<double> x(-3.0, 3.0);
    constexpr double h = 1e-5;
    const Vec3 axes[3] = {{h, 0, 0}, {0, h, 0}, {0, 0, h}};
    for (int i = 0; i < 200; ++i) {
        const Vec3 p{x(rng), x(rng), x(rng)};
        if (field.singularDistance(p) < 0.4) continue;
        const Vec3 v = field.velocity(p);
        const Gradient g = field.velocityGradient(p);
        const Vec3 columns[3] = {{g.xx, g.xy, g.xz}, {g.xy, g.yy, g.yz}, {g.xz, g.yz, g.zz}};
        const double components[3] = {v.x, v.y, v.z};
        for (int k = 0; k < 3; ++k) {
            CHECK((field.potential(p + axes[k]) - field.potential(p - axes[k])) / (2 * h) == Approx(components[k]).epsilon(1e-6));
            const Vec3 slope = (field.velocity(p + axes[k]) - field.velocity(p - axes[k])) / (2 * h);
            CHECK(distanceBetween(slope, columns[k]) < 1e-6);
        }
        CHECK(std::abs(g.trace()) < 1e-12); // incompressible
    }
}

TEST_CASE("3D: a source sends its strength through any sphere round it, and nothing through one beside it") {
    FlowField field;
    field.sources = {{5.0, {0.3, -0.2, 0.1}}};
    const auto flux = [&](Vec3 centre, double radius) { // midpoint rule in z and angle
        constexpr int n = 200;
        double sum = 0.0;
        for (int i = 0; i < n; ++i) {
            const double z = -1.0 + 2.0 * (i + 0.5) / n;
            const double r = std::sqrt(1.0 - z * z);
            for (int k = 0; k < n; ++k) {
                const double a = 2.0 * k_pi * (k + 0.5) / n;
                const Vec3 normal{r * std::cos(a), r * std::sin(a), z};
                sum += dot(field.velocity(centre + normal * radius), normal);
            }
        }
        return sum * 4.0 * k_pi * radius * radius / (n * n);
    };
    CHECK(flux({}, 1.0) == Approx(5.0).epsilon(1e-4));
    CHECK(flux({}, 2.5) == Approx(5.0).epsilon(1e-4));
    CHECK(std::abs(flux({3.0, 0.0, 0.0}, 1.0)) < 1e-3);
}

TEST_CASE("3D: sphere in a uniform flow matches the exact solution, in any direction") {
    for (const Direction stream : {Direction{}, Direction{0.6, 0.35}, Direction{-2.4, -1.1}, Direction{0.0, k_quarterTurn}}) {
        constexpr double radius = 1.2;
        const Vec3 centre{0.3, -0.2, 0.4};
        const FlowModel m = model(sphere(radius, centre, stream));
        const Vec3 d = stream.unit();
        const auto [u, v] = frameAround(d);
        for (int i = 0; i <= 18; ++i) {
            const double theta = k_pi * i / 18;
            const double around = 0.7 * i;
            const Vec3 n = d * std::cos(theta) + (u * std::cos(around) + v * std::sin(around)) * std::sin(theta);
            const Vec3 velocity = m.field.velocity(centre + n * radius);
            CHECK(std::abs(dot(velocity, n)) < 1e-12);                                     // no flow through it
            CHECK(length(velocity) == Approx(1.5 * std::sin(theta)).epsilon(1e-9).scale(1.0)); // V = 3/2 V_inf sin(theta)
        }
        CHECK(sphereRadius(sphereDoubletStrength(radius, 1.0), 1.0) == Approx(radius));

        const auto points = findStagnationPoints(m.field, ViewSettings{}.box, 1.0);
        REQUIRE(points.size() == 2);
        for (const StagnationPoint& s : points) {
            CHECK(std::abs(std::abs(dot(s.position - centre, d)) - radius) < 1e-9);
            CHECK(std::abs(s.gradient.values[0] + s.gradient.values[1] + s.gradient.values[2]) < 1e-9);
        }
    }
}

TEST_CASE("3D: the traced surface of the sphere is a sphere, with Cp from 1 to -1.25") {
    for (const Direction stream : {Direction{}, Direction{0.6, 0.35}}) {
        const Vec3 centre{0.2, -0.1, 0.3};
        const auto bodies = bodiesOf(model(sphere(1.0, centre, stream)));
        REQUIRE(bodies.size() == 1);
        const BodySurface& body = bodies.front();
        CHECK(body.closed);
        CHECK(distanceBetween(body.front, centre - stream.unit()) < 1e-9);
        CHECK(distanceBetween(body.rear, centre + stream.unit()) < 1e-6);
        CHECK(dot(body.upstream, stream.unit()) == Approx(-1.0));
        double worst = 0.0;
        for (const Vec3 p : body.points) worst = std::max(worst, std::abs(distanceBetween(p, centre) - 1.0));
        CHECK(worst < 1e-3);
        CHECK(body.maxSpeed == Approx(1.5).epsilon(1e-3));
        CHECK(pressureCoefficient(body.maxSpeed, 1.0) == Approx(-1.25).epsilon(3e-3));
    }
}

TEST_CASE("3D: a small sphere is found in a large box") {
    const auto bodies = bodiesOf(model(sphere(0.08, {1.13, -0.77, 0.41})));
    REQUIRE(bodies.size() == 1);
    CHECK(bodies.front().closed);
    CHECK(bodies.front().maxSpeed == Approx(1.5).epsilon(0.01));
}

TEST_CASE("3D: Rankine half-body: nose, width far downstream and shape") {
    // Lambda = 4 pi, V = 1: nose sqrt(Lambda / (4 pi V)) = 1 ahead of the source; radius 2 far downstream.
    const FlowModel m = model({UniformFlow{}, PointSource{4.0 * k_pi, {-2.0, 0.0, 0.0}}});
    const auto bodies = bodiesOf(m);
    REQUIRE(bodies.size() == 1);
    const BodySurface& body = bodies.front();
    CHECK_FALSE(body.closed);
    CHECK(distanceBetween(body.front, {-3.0, 0.0, 0.0}) < 1e-9);
    // Stokes stream function: psi = V r^2 / 2 - Lambda cos(theta) / (4 pi) = -Lambda / (4 pi) on the body, so
    // its radius is r^2 = 2 (1 + cos(theta)) with theta measured at the source from +x.
    for (const Vec3 p : body.points) {
        const double r = std::hypot(p.y, p.z);
        const double cosine = (p.x + 2.0) / std::hypot(p.x + 2.0, r);
        CHECK(std::abs(r * r - 2.0 * (1.0 + cosine)) < 5e-3);
    }
    // The end is flat to a few percent and close to the final radius.
    const double endRadius = std::hypot(body.points.back().y, body.points.back().z);
    CHECK(endRadius > 1.93);
    CHECK(endRadius < 2.0);
}

TEST_CASE("3D: Rankine ovoid closes at both ends") {
    const FlowModel m = model({UniformFlow{}, PointSource{4.0, {-1.0, 0.0, 0.0}}, PointSource{-4.0, {1.0, 0.0, 0.0}}});
    const auto bodies = bodiesOf(m);
    REQUIRE(bodies.size() == 1);
    const BodySurface& body = bodies.front();
    CHECK(body.closed);
    CHECK(distanceBetween(body.front, -body.rear) < 1e-6); // fore-and-aft symmetric
    // On the axis: V = Lambda / (4 pi) (1 / (x - 1)^2 - 1 / (x + 1)^2) at x = the half-length.
    const double x = body.rear.x;
    CHECK(4.0 / (4.0 * k_pi) * (1.0 / ((x - 1.0) * (x - 1.0)) - 1.0 / ((x + 1.0) * (x + 1.0))) == Approx(1.0).epsilon(1e-6));
    for (const Vec3 p : body.points) { // psi = 0 on the body
        const double r = std::hypot(p.y, p.z);
        const double psi = 0.5 * r * r - 4.0 / (4.0 * k_pi) * ((p.x + 1.0) / std::hypot(p.x + 1.0, r) - (p.x - 1.0) / std::hypot(p.x - 1.0, r));
        CHECK(std::abs(psi) < 5e-3);
    }
}

TEST_CASE("3D: one wall: no flow through it, at any angle") {
    const SymmetryPlane wall{{0.2, -0.3, -1.5}, {0.8, 1.1}};
    auto elements = sphere(0.7, {0.1, 0.2, 0.3}, {0.5, 0.2});
    elements.push_back(PointSource{2.0, {-1.5, 0.5, 0.4}});
    elements.push_back(wall);
    const FlowModel m = model(elements);
    CHECK(m.imagesExact);
    CHECK(m.images.size() == 2);
    CHECK(std::abs(dot(m.field.freeStream, wall.normal.unit())) < 1e-12);
    const auto leak = wallLeakage(m.field, ViewSettings{}.box);
    REQUIRE(leak);
    CHECK(*leak < 1e-12);
    // Mirroring twice gives the point back.
    const Vec3 p{0.4, 1.3, 2.0};
    CHECK(distanceBetween(reflect(reflect(p, wall), wall), p) < 1e-12);
    CHECK(wall.distance(reflect(p, wall)) == Approx(-wall.distance(p)));
}

TEST_CASE("3D: walls at right angles close, parallel walls are cut off and say so") {
    const SymmetryPlane ground{{0, 0, -2}, {0, k_quarterTurn}};
    const SymmetryPlane side{{0, 2, 0}, {-k_quarterTurn, 0}};
    const SymmetryPlane roof{{0, 0, 2}, {0, -k_quarterTurn}};
    const PointSource source{3.0, {0.2, 0.5, -0.6}};
    const FlowModel corner = model({UniformFlow{}, source, ground, side});
    CHECK(corner.imagesExact);
    CHECK(corner.images.size() == 3);
    CHECK(*wallLeakage(corner.field, ViewSettings{}.box) < 1e-12);
    CHECK(corner.freeStreamSpeed == Approx(1.0)); // along both

    const FlowModel channel = model({source, ground, roof});
    CHECK_FALSE(channel.imagesExact);
    CHECK(*wallLeakage(channel.field, ViewSettings{}.box) < 0.01);

    Scene scene;
    scene.elements = {source, ground, roof};
    CHECK(sceneWarnings(scene, channel).size() == 1);
}

TEST_CASE("3D: scene warnings") {
    const auto warnings = [](std::vector<SceneElement> elements) {
        Scene scene;
        scene.elements = std::move(elements);
        return sceneWarnings(scene, buildFlowModel(scene)).size();
    };
    const SymmetryPlane ground{{0, 0, -1}, {0, k_quarterTurn}};
    CHECK(warnings(sphere(1.0)) == 0);
    CHECK(warnings({PointSource{1.0, {}}, PointSource{2.0, {}}}) == 1);           // same point
    CHECK(warnings({PointSource{1.0, {0, 0, -2}}, ground}) == 1);                 // behind the wall
    CHECK(warnings({PointSource{1.0, {0, 0, -1}}, ground}) == 1);                 // on the wall
    CHECK(warnings({PointSource{1.0, {9, 0, 0}}}) == 1);                          // out of sight
    CHECK(warnings({UniformFlow{1.0, {0.0, 0.5}}, ground}) == 1);                 // stream into the wall
}

TEST_CASE("3D: a sphere above the ground is still one closed body") {
    auto elements = sphere(1.0, {0.0, 0.0, 0.0});
    elements.push_back(SymmetryPlane{{0, 0, -1.6}, {0, k_quarterTurn}});
    const auto bodies = bodiesOf(model(elements));
    REQUIRE(bodies.size() == 1); // its image, behind the wall, is not in the flow
    CHECK(bodies.front().closed);
    CHECK(bodies.front().maxSpeed > 1.5); // the gap speeds the flow up
    for (const Vec3 p : bodies.front().points) CHECK(p.z > -1.6);
}

TEST_CASE("3D: streamlines keep their Stokes stream function and stay out of the sphere") {
    const FlowModel m = model(sphere(1.0));
    const Box3 box = ViewSettings{}.box;
    StreamlineSettings settings{.box = box};
    const auto lines = computeStreamlines(m.field, settings, 1.0);
    CHECK(lines.size() == 9 * 9);
    for (const Streamline& line : lines) {
        REQUIRE(line.points.size() == line.speeds.size());
        const auto psi = [](Vec3 p) {
            const double r2 = p.y * p.y + p.z * p.z;
            const double d = length(p);
            return 0.5 * r2 * (1.0 - 1.0 / (d * d * d));
        };
        const double start = psi(line.points.front());
        for (const Vec3 p : line.points) {
            CHECK(std::abs(psi(p) - start) < 2e-5);
            CHECK(length(p) > 0.999);
        }
        CHECK(line.points.front().x == Approx(box.min.x).epsilon(1e-6));
    }
}

TEST_CASE("3D: streamline seeds: sheets, walls and flows without a stream") {
    const Box3 box = ViewSettings{}.box;
    const FlowModel stream = model({UniformFlow{}});
    StreamlineSettings settings{.box = box, .pattern = SeedPattern::HorizontalSheet, .density = 5, .sheetOffset = 0.4};
    auto lines = computeStreamlines(stream.field, settings, 1.0);
    CHECK(lines.size() == 5);
    for (const Streamline& line : lines) CHECK(line.points.front().z == Approx(0.4));

    const FlowModel ground = model({UniformFlow{}, SymmetryPlane{{0, 0, 0.0}, {0, k_quarterTurn}}});
    settings = {.box = box, .density = 8};
    for (const Streamline& line : computeStreamlines(ground.field, settings, 1.0)) CHECK(line.points.front().z > 0.0);

    // Source to sink: every line starts at the source; those that end inside the box end at the sink.
    const FlowModel pair = model({PointSource{4.0, {-1, 0, 0}}, PointSource{-4.0, {1, 0, 0}}});
    lines = computeStreamlines(pair.field, settings, typicalSpeed(pair.field, box));
    CHECK_FALSE(lines.empty());
    for (const Streamline& line : lines) {
        const bool leaves = !box.contains(line.points.back() * 1.001);
        const bool enters = !box.contains(line.points.front() * 1.001);
        CHECK((leaves || distanceBetween(line.points.back(), {1, 0, 0}) < 0.05));
        CHECK((enters || distanceBetween(line.points.front(), {-1, 0, 0}) < 0.05));
    }
    CHECK(computeStreamlines(FlowField{}, settings, 1.0).empty());
    CHECK_FALSE(computeStreamlines(model({PointDoublet{}}).field, settings, 1.0).empty());
}

TEST_CASE("3D: particles stay in the box, in the fluid and off the singular points") {
    auto elements = sphere(1.0);
    elements.push_back(SymmetryPlane{{0, 0, -1.5}, {0, k_quarterTurn}});
    const FlowModel m = model(elements);
    ParticleSettings wide;
    wide.box = ViewSettings{}.box;
    ParticleSystem system(2000);
    system.respawnAll(m.field, wide);
    for (int i = 0; i < 100; ++i) system.step(m.field, 0.05, wide);
    for (const Particle& p : system.particles()) {
        CHECK(wide.box.contains(p.position));
        CHECK(m.field.inDomain(p.position));
        CHECK(m.field.singularDistance(p.position) >= wide.guard);
    }
}

TEST_CASE("3D: a lopsided body is covered evenly") {
    // A source beside a doublet: the flow over the nose spreads much faster one way than the other.
    const Box3 box = ViewSettings{}.box;
    const FlowModel m = model({UniformFlow{}, PointDoublet{2.0 * std::numbers::pi, {}, {}}, PointSource{4.0 * std::numbers::pi, {0, 1, 0}}});
    const auto bodies = findBodies(m.field, findStagnationPoints(m.field, box, 1.0), box);
    REQUIRE(bodies.size() == 1);
    const BodySurface& body = bodies[0];
    CHECK_FALSE(body.closed);
    double around = 0.0;
    double widest = 0.0;
    for (std::size_t line = 0; line < body.lines; ++line) {
        const std::size_t ring = body.rings - 1;
        const double gap = length(body.points[body.index(ring, line + 1)] - body.points[body.index(ring, line)]);
        around += gap;
        widest = std::max(widest, gap);
    }
    CHECK(widest < 3.0 * around / static_cast<double>(body.lines));
    // The final cross-section carries the source's flow at the free-stream speed: area 4 pi, nearly.
    CHECK(around > 2.0 * std::numbers::pi * 1.6);
}

TEST_CASE("3D: particles stay evenly spread along a stream") {
    const FlowModel m = model({UniformFlow{}});
    ParticleSettings settings;
    settings.box = ViewSettings{}.box; // 8 long, so a particle is replaced every 8 time units at most
    ParticleSystem system(8000);
    system.respawnAll(m.field, settings);
    for (int i = 0; i < 300; ++i) system.step(m.field, 0.05, settings);
    int quarters[4] = {};
    for (const Particle& p : system.particles()) ++quarters[std::clamp(static_cast<int>((p.position.x + 4.0) / 2.0), 0, 3)];
    for (const int count : quarters) CHECK(count == Approx(2000).epsilon(0.1)); // 5 standard deviations
}

TEST_CASE("3D: gradient tensor: solve and eigenvalues") {
    const Gradient g{2.0, -3.0, 1.0, 0.5, -0.7, 1.2};
    const Vec3 x{0.3, -1.1, 2.0};
    const auto solved = solve(g, g * x);
    REQUIRE(solved);
    CHECK(distanceBetween(*solved, x) < 1e-12);
    CHECK_FALSE(solve(Gradient{1.0, 1.0, 0.0}, {1, 1, 1}));
    const Eigen e = eigen(g);
    CHECK(e.values[0] <= e.values[1]);
    CHECK(e.values[1] <= e.values[2]);
    for (std::size_t i = 0; i < 3; ++i) {
        CHECK(length(e.vectors[i]) == Approx(1.0));
        CHECK(distanceBetween(g * e.vectors[i], e.vectors[i] * e.values[i]) < 1e-12);
    }
}

TEST_CASE("3D: wall outline is the wall's part of the box") {
    const Box3 box{{-4, -2, -1}, {4, 2, 1}};
    const auto level = wallOutline({{7, 7, 0.5}, {0, k_quarterTurn}}, box);
    CHECK(level.size() == 4);
    for (const Vec3 p : level) CHECK(p.z == Approx(0.5));
    CHECK(wallOutline({{0, 0, 3}, {0, k_quarterTurn}}, box).empty());
    // A wall lying in a side of the box is all of that side, whatever the rounding of its normal.
    for (const double height : {-1.25, 2.75}) {
        const Box3 onFloor{{-4, -2.5, -1.25}, {4, 2.5, 2.75}};
        for (const double azimuth : {0.0, 0.3, 1.0, 2.5}) {
            const auto side = wallOutline({{0, 0, height}, {azimuth, k_quarterTurn}}, onFloor);
            Vec3 doubleArea;
            for (std::size_t i = 1; i + 1 < side.size(); ++i) doubleArea += cross(side[i] - side[0], side[i + 1] - side[0]);
            CHECK(length(doubleArea) == Approx(2.0 * 8.0 * 5.0));
        }
    }
    const SymmetryPlane slanted{{0, 0, 0}, {0.6, 0.7}};
    for (const Vec3 p : wallOutline(slanted, box)) {
        CHECK(std::abs(slanted.distance(p)) < 1e-9);
        CHECK(Box3{box.min * 1.0001, box.max * 1.0001}.contains(p));
    }
}

TEST_CASE("3D camera: screen positions agree with the matrix OpenGL gets, and gestures behave") {
    const Box3 box = ViewSettings{}.box;
    constexpr double width = 900.0;
    constexpr double height = 600.0;
    for (const bool orthographic : {false, true}) {
        for (const double elevation : {0.4, k_quarterTurn, -0.9}) {
            Camera camera{.azimuth = -1.9, .elevation = elevation, .orthographic = orthographic};
            camera.frame(box, width / height);
            const Matrix4 m = viewProjection(camera, width / height, 0.5 * box.diagonal());
            for (const Vec3 p : box.corners()) {
                const auto row = [&](std::size_t r) { return m[r] * p.x + m[4 + r] * p.y + m[8 + r] * p.z + m[12 + r]; };
                const double w = row(3);
                REQUIRE(w > 0.0);
                const auto screen = project(camera, p, width, height);
                REQUIRE(screen);
                CHECK(screen->x == Approx(0.5 * width * (1.0 + row(0) / w)));
                CHECK(screen->y == Approx(0.5 * height * (1.0 - row(1) / w)));
                CHECK(std::abs(row(2) / w) <= 1.0); // between the near and far planes
                CHECK(screen->x >= 0.0);            // framed: the whole box is on screen
                CHECK(screen->x <= width);
                CHECK(screen->y >= 0.0);
                CHECK(screen->y <= height);
            }
            // Up is up.
            const auto low = project(camera, camera.target, width, height);
            const auto high = project(camera, camera.target + camera.up(), width, height);
            CHECK(high->y < low->y);
            CHECK(low->x == Approx(0.5 * width));
            // Panning moves the target's image with the mouse.
            const Vec3 target = camera.target;
            camera.pan(30.0, -20.0, height);
            const auto moved = project(camera, target, width, height);
            CHECK(moved->x == Approx(0.5 * width + 30.0));
            CHECK(moved->y == Approx(0.5 * height - 20.0));
        }
    }
    Camera camera;
    camera.orbit(0.0, 1e6, height);
    CHECK(camera.elevation == Approx(k_quarterTurn)); // never over the top
    CHECK_FALSE(project(Camera{}, Camera{}.eye() + Camera{}.backward(), width, height)); // behind the eye
}

TEST_CASE("3D mesh: body normals point out of the sphere and every index is valid") {
    const FlowModel m = model(sphere(1.0));
    const auto bodies = bodiesOf(m);
    REQUIRE(bodies.size() == 1);
    Mesh mesh;
    addBody(mesh, bodies.front(), m.field, [](double) { return rgba(1, 2, 3); });
    for (const MeshVertex& v : mesh.vertices) {
        const Vec3 p{v.position[0], v.position[1], v.position[2]};
        const Vec3 n{v.normal[0], v.normal[1], v.normal[2]};
        CHECK(length(n) == Approx(1.0).epsilon(1e-5));
        CHECK(dot(n, normalized(p)) > 0.97);
    }
    const auto lines = computeStreamlines(m.field, {.box = ViewSettings{}.box}, 1.0);
    for (const Streamline& line : lines) {
        addTube(mesh, line, 0.02, speedColor);
        addArrows(mesh, line, 1.5, 0.1, speedColor);
    }
    CHECK(mesh.indices.size() % 3 == 0);
    for (const std::uint32_t i : mesh.indices) REQUIRE(i < mesh.vertices.size());
}

TEST_CASE("3D slice: the flow on the cut is the flow of the scene, and nothing behind a wall") {
    const FlowModel m = model({UniformFlow{}, PointDoublet{sphereDoubletStrength(1.0, 1.0), {}, {}}, SymmetryPlane{{0.0, 0.0, -1.5}, {0.0, k_quarterTurn}}});
    const Box3 box = ViewSettings{}.box;
    for (const SliceAxis axis : {SliceAxis::X, SliceAxis::Y, SliceAxis::Z}) {
        const SliceSettings settings{.show = true, .axis = axis, .position = 0.7};
        const SliceGrid grid = sampleSlice(m.field, box, settings, 41);
        REQUIRE(grid.velocities.size() == grid.columns * grid.rows);
        CHECK(std::max(grid.columns, grid.rows) == 41);
        // Its corners are on the sides of the box.
        CHECK(dot(grid.point(0, 0), sliceNormal(axis)) == Approx(0.7));
        CHECK(length(grid.point(grid.columns - 1, grid.rows - 1) - grid.point(0, 0) -
                     (box.size() - sliceNormal(axis) * dot(box.size(), sliceNormal(axis)))) < 1e-12);
        for (std::size_t row = 0; row < grid.rows; ++row) {
            for (std::size_t column = 0; column < grid.columns; ++column) {
                const Vec3 p = grid.point(column, row);
                const Vec3 v = grid.velocities[grid.node(column, row)];
                CHECK(isFinite(v) == m.field.inDomain(p));
                if (isFinite(v)) CHECK(length(v - m.field.velocity(p)) == 0.0);
            }
        }
        Mesh mesh;
        addSlice(mesh, grid, [](Vec3) { return Color{0xffffffff}; });
        CHECK(mesh.vertices.size() == grid.velocities.size());
        CHECK_FALSE(mesh.indices.empty());
        for (const std::uint32_t i : mesh.indices) CHECK(isFinite(grid.velocities[i]));
    }
    // A position outside the box is moved to its side.
    CHECK(slicePosition({.show = true, .axis = SliceAxis::X, .position = 99.0}, box) == box.max.x);
    CHECK(sliceCentre({.show = true, .axis = SliceAxis::Z, .position = -99.0}, box) == Vec3{0.0, 0.0, box.min.z});
}

TEST_CASE("3D slice: the scale leaves out the fastest nodes") {
    SliceGrid grid;
    grid.columns = 100;
    grid.rows = 1;
    for (int i = 0; i < 100; ++i) grid.velocities.push_back({1.0 + 0.01 * i, 0.0, 0.0});
    grid.velocities.back() = {1e9, 0.0, 0.0};
    CHECK(highSpeed(grid, 0.0) == 1e9);
    CHECK(highSpeed(grid, 0.02) == Approx(1.97));
    CHECK(highSpeed(grid, 0.02, {1.0, 0.0, 0.0}) == Approx(0.97));
    CHECK(highSpeed(SliceGrid{}, 0.0) == 0.0);
}

TEST_CASE("3D camera: a ray through a pixel meets everything drawn there") {
    for (const bool flat : {false, true}) {
        Camera camera;
        camera.target = {0.3, -0.2, 0.5};
        camera.azimuth = 0.7;
        camera.elevation = 0.4;
        camera.orthographic = flat;
        constexpr double width = 900.0;
        constexpr double height = 600.0;
        for (const Vec3 p : {Vec3{1.0, 2.0, -1.0}, Vec3{-2.0, 0.5, 0.7}, Vec3{0.0, 0.0, 0.0}}) {
            const ScreenPoint at = project(camera, p, width, height).value();
            const Ray ray = rayThrough(camera, at, width, height);
            CHECK(length(cross(p - ray.origin, ray.direction)) < 1e-12 * camera.distance + 1e-12);
            CHECK(dot(p - ray.origin, ray.direction) > 0.0);

            // One pixel up on screen is pixelSize() in the plane that faces the camera.
            const ScreenPoint above = project(camera, p + camera.up() * pixelSize(camera, p, height), width, height).value();
            CHECK(at.y - above.y == Approx(1.0));

            // Dragging: the mouse stays on the point it moves, along an axis or across the view.
            const Vec3 axis{0.0, 0.0, 1.0};
            const Vec3 along = p + axis * 0.8;
            const Ray toAlong = rayThrough(camera, project(camera, along, width, height).value(), width, height);
            CHECK(alongAxis(toAlong, p, axis).value() == Approx(0.8));
            const Vec3 across = p + camera.right() * 0.4 - camera.up() * 0.3;
            const Ray toAcross = rayThrough(camera, project(camera, across, width, height).value(), width, height);
            CHECK(length(onViewPlane(camera, toAcross, p) - across) < 1e-9);
            CHECK_FALSE(alongAxis(ray, p, ray.direction).has_value());

            // Turning: the tip follows the mouse on its side of the sphere, near or far.
            for (const Vec3 d : {normalized(camera.backward() + camera.up() * 0.5), normalized(camera.up() * 0.4 - camera.backward())}) {
                const Ray toTip = rayThrough(camera, project(camera, p + d * 0.6, width, height).value(), width, height);
                CHECK(length(onSphere(toTip, p, 0.6, d) - d) < 1e-6);
            }
        }
        // Looking at a slice.
        const SliceSettings settings{.show = true, .axis = SliceAxis::Z, .position = 0.25};
        const Vec3 p{0.4, -0.6, 0.25};
        const Ray ray = rayThrough(camera, project(camera, p, width, height).value(), width, height);
        CHECK(length(hitSlice(ray.origin, ray.direction, ViewSettings{}.box, settings).value() - p) < 1e-9);
        CHECK_FALSE(hitSlice({0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, ViewSettings{}.box, settings).has_value());
        CHECK_FALSE(hitSlice({0.0, 0.0, 9.0}, normalized({9.0, 0.0, -1.0}), ViewSettings{}.box, settings).has_value());
    }
}

TEST_CASE("3D: every element with a place can be moved, and turned if it has a direction") {
    for (const ElementKind kind : k_elementKinds) {
        SceneElement element = defaultElement(kind, {1.0, 2.0, 3.0});
        const Vec3 to{-0.5, 0.25, 4.0};
        moveTo(element, to);
        if (kind == ElementKind::Uniform) CHECK(element == SceneElement{UniformFlow{}});
        else CHECK(anchorPoint(element) == to);
        CHECK((elementDirection(element) != nullptr) == (kind != ElementKind::Uniform && kind != ElementKind::Source && kind != ElementKind::Wing &&
                                                       kind != ElementKind::Body));
    }
}

TEST_CASE("3D vortex line: circulation, speed and the corkscrew it makes of a stream") {
    const VortexLine line{.circulation = 3.0, .position = {0.4, -0.3, 0.2}, .axis = {0.7, 0.5}};
    const auto [u, v] = frameAround(line.axis.unit());
    for (const double r : {0.1, 1.0, 5.0}) {
        // Anywhere along it, and the right way round.
        const Vec3 p = line.position + line.axis.unit() * (2.0 * r - 3.0) + u * r;
        CHECK(length(velocity(line, p) - v * (3.0 / (2.0 * std::numbers::pi * r))) < 1e-12 / r);
        CHECK(singularDistance(line, p) == Approx(r));
    }

    // In a stream along it, a streamline stays at its distance and climbs 4 pi^2 r^2 V / Gamma a turn.
    const FlowModel m = model({UniformFlow{}, VortexLine{.circulation = 6.0}});
    StreamlineSettings settings{.box = ViewSettings{}.box, .density = 5};
    const std::vector<Streamline> lines = computeStreamlines(m.field, settings, 1.0);
    REQUIRE_FALSE(lines.empty());
    int turns = 0;
    for (const Streamline& l : lines) {
        const double r = std::hypot(l.points[0].y, l.points[0].z);
        double angle = 0.0;
        double longest = 0.0;
        for (std::size_t i = 1; i < l.points.size(); ++i) {
            const Vec3 a = l.points[i - 1];
            const Vec3 b = l.points[i];
            longest = std::max(longest, std::abs(std::hypot(b.y, b.z) - r));
            angle += std::atan2(a.y * b.z - a.z * b.y, a.y * b.y + a.z * b.z);
        }
        CHECK(longest < 1e-4 * r);
        const double climbed = l.points.back().x - l.points.front().x;
        CHECK(angle == Approx(climbed * 6.0 / (2.0 * std::numbers::pi * r * r)).epsilon(1e-4));
        turns += angle > 2.0 * std::numbers::pi ? 1 : 0;
    }
    CHECK(turns > 0);
}

TEST_CASE("3D vortex ring: the flow on its axis, and the Biot-Savart law everywhere else") {
    const VortexRing ring{.circulation = 2.5, .position = {0.3, 0.1, -0.4}, .axis = {0.9, -0.4}, .radius = 0.8};
    const Vec3 a = ring.axis.unit();
    const auto [u, v] = frameAround(a);
    for (const double z : {-3.0, -0.5, 0.0, 0.2, 7.0}) {
        const double s = std::hypot(ring.radius, z);
        const double speed = 0.5 * ring.circulation * ring.radius * ring.radius / (s * s * s);
        CHECK(length(velocity(ring, ring.position + a * z) - a * speed) < 1e-13);
        // The series near the axis joins the formula.
        for (const double rho : {0.9e-3 * s, 1.1e-3 * s}) {
            const double step = 1e-7;
            const Vec3 q = ring.position + a * z + u * rho;
            CHECK(length(velocity(ring, q + u * step) - velocity(ring, q - u * step)) / (2.0 * step) < 10.0);
        }
        const Vec3 inner = velocity(ring, ring.position + a * z + u * (0.999999e-3 * s));
        const Vec3 outer = velocity(ring, ring.position + a * z + u * (1.000001e-3 * s));
        CHECK(length(inner - outer) < 1e-8 * std::max(speed, 1e-3));
    }
    // The trapezium rule round a closed curve converges very fast.
    const auto biotSavart = [&](Vec3 p) {
        constexpr int n = 4000;
        Vec3 sum;
        for (int i = 0; i < n; ++i) {
            const double t = 2.0 * std::numbers::pi * i / n;
            const Vec3 out = u * std::cos(t) + v * std::sin(t);
            const Vec3 dl = (v * std::cos(t) - u * std::sin(t)) * (ring.radius * 2.0 * std::numbers::pi / n);
            const Vec3 r = p - (ring.position + out * ring.radius);
            sum += cross(dl, r) / std::pow(length(r), 3.0);
        }
        return sum * (ring.circulation / (4.0 * std::numbers::pi));
    };
    for (const double rho : {0.0005, 0.02, 0.4, 0.75, 0.8, 0.9, 1.7, 30.0}) {
        for (const double z : {-0.6, 0.05, 1.3}) {
            const Vec3 p = ring.position + a * z + (u * 0.6 + v * 0.8) * rho;
            const Vec3 exact = biotSavart(p);
            CHECK(length(velocity(ring, p) - exact) < 1e-10 * std::max(length(exact), 1e-2));
        }
    }
    // Far away it is a doublet of strength Gamma times its area, the other way round: a doublet's axis points along
    // the stream it stops.
    const PointDoublet doublet{-ring.circulation * std::numbers::pi * ring.radius * ring.radius, ring.position, ring.axis};
    const Vec3 far = ring.position + Vec3{60.0, 80.0, -50.0};
    CHECK(length(velocity(ring, far) - velocity(doublet, far)) < 1e-3 * length(velocity(doublet, far)));
}

TEST_CASE("3D vortex ring: the potential jumps by the circulation, across its disc and nowhere else") {
    const VortexRing ring{.circulation = 2.5, .position = {}, .axis = {0.0, k_quarterTurn}, .radius = 1.0};
    for (const double x : {0.0, 0.3, 0.9}) CHECK(potential(ring, {x, 0.0, 1e-9}) - potential(ring, {x, 0.0, -1e-9}) == Approx(-2.5));
    for (const double x : {1.1, 4.0}) CHECK(std::abs(potential(ring, {x, 0.0, 1e-9}) - potential(ring, {x, 0.0, -1e-9})) < 1e-6);
    // Smooth over the edge of the disc.
    CHECK(potential(ring, {1.0 - 1e-9, 0.0, 0.5}) == Approx(potential(ring, {1.0 + 1e-9, 0.0, 0.5})));
    CHECK(potential(ring, {1.0, 0.0, 0.5}) == Approx(potential(ring, {1.0 + 1e-9, 0.0, 0.5})));
}

TEST_CASE("3D vortices: walls mirror them so that nothing crosses") {
    const SymmetryPlane wall{{0.1, 0.0, -1.0}, {0.3, 1.1}};
    const VortexLine alongWall{.circulation = 2.0, .position = {0.0, 0.3, 1.0}, .axis = Direction::of(frameAround(wall.normal.unit()).first)};
    const FlowModel m = model({UniformFlow{}, VortexRing{.circulation = 3.0, .position = {0.0, 0.0, 0.8}, .axis = {0.4, 0.2}, .radius = 0.7}, alongWall, wall});
    CHECK(m.field.rings.size() == 2);
    CHECK(m.field.lines.size() == 2);
    CHECK(wallLeakage(m.field, ViewSettings{}.box).value() < 1e-12);

    // A line at right angles to the wall is its own image, and one in it cancels.
    const SymmetryPlane floor{{}, {0.0, k_quarterTurn}};
    CHECK(model({VortexLine{.axis = {0.0, k_quarterTurn}}, floor}).field.lines.size() == 1);
    const Scene cancelled{.elements = {VortexLine{}, floor}, .view = {}};
    const FlowModel none = buildFlowModel(cancelled);
    CHECK(length(none.field.velocity({0.3, 0.4, 0.5})) < 1e-15);
    CHECK(sceneWarnings(cancelled, none).size() == 1);
    const Scene slanted{.elements = {VortexLine{.axis = {0.0, 0.5}}, floor}, .view = {}};
    CHECK(sceneWarnings(slanted, buildFlowModel(slanted)).size() == 1);
    const Scene halfRing{.elements = {VortexRing{}, floor}, .view = {}};
    CHECK(buildFlowModel(halfRing).field.rings.size() == 1);
    CHECK(sceneWarnings(halfRing, buildFlowModel(halfRing)).empty());
}

TEST_CASE("3D vortex ring in a stream: the body of fluid it holds on to") {
    const double circulation = 5.0;
    const FlowModel m = model({UniformFlow{}, VortexRing{.circulation = circulation, .position = {}, .axis = {std::numbers::pi, 0.0}, .radius = 1.0}});
    const Box3 box = ViewSettings{}.box;
    const std::vector<StagnationPoint> points = findStagnationPoints(m.field, box, 1.0);
    REQUIRE(points.size() == 2);
    const double nose = std::sqrt(std::pow(0.5 * circulation, 2.0 / 3.0) - 1.0);
    for (const StagnationPoint& p : points) {
        CHECK(std::abs(p.position.x) == Approx(nose));
        CHECK(std::hypot(p.position.y, p.position.z) < 1e-8);
    }
    const std::vector<BodySurface> bodies = findBodies(m.field, points, box);
    REQUIRE(bodies.size() == 1);
    const BodySurface& body = bodies[0];
    CHECK(body.closed);
    // Nothing crosses it: the stream function of the stream and the ring is 0 on all of it. In terms of the ring's
    // potential-free flux, that is the flow through a disc from the axis to the surface.
    for (std::size_t ring = 4; ring + 4 < body.rings; ring += 7) {
        const Vec3 p = body.points[body.index(ring, 0)];
        const double rho = std::hypot(p.y, p.z);
        constexpr int n = 4000;
        double flux = 0.0;
        for (int i = 0; i < n; ++i) {
            const double r = rho * (i + 0.5) / n;
            flux += m.field.velocity({p.x, r, 0.0}).x * 2.0 * std::numbers::pi * r * rho / n;
        }
        CHECK(std::abs(flux) < 2e-3 * std::numbers::pi * rho * rho + 1e-4);
        CHECK(std::hypot(body.points[body.index(ring, 18)].y, body.points[body.index(ring, 18)].z) == Approx(rho).epsilon(1e-3));
    }
    // The fluid inside goes round in closed loops.
    const std::vector<Streamline> lines = computeStreamlines(m.field, {.box = box, .density = 7}, 1.0);
    const auto loops = std::ranges::count_if(lines, [](const Streamline& l) { return l.points.front() == l.points.back(); });
    CHECK(loops >= 21);
}

TEST_CASE("3D dye: a streakline of a steady flow lies on the streamline through its emitter") {
    const FlowModel m = model({UniformFlow{}, VortexLine{.circulation = 6.0}});
    DyeRake rake{.start = {-3.0, 1.0, 0.0}, .end = {-3.0, 0.0, 1.5}, .emitters = 3};
    std::vector<DyeEmitter> emitters;
    for (const Vec3 p : emitterPositions(rake)) emitters.push_back({p, 0});
    REQUIRE(emitters.size() == 3);
    CHECK(emitters[1].position == Vec3{-3.0, 0.5, 0.75});

    DyeSystem dye;
    dye.settings() = {.bounds = ViewSettings{}.box, .maxAge = 20.0, .releaseInterval = 0.05, .maxStepLength = 0.02};
    for (int i = 0; i < 200; ++i) {
        dye.step(1.0 / 60.0, emitters, [&](Vec3 p) { return m.field.velocity(p); }, [&](Vec3 p) { return m.field.inDomain(p); });
    }
    REQUIRE(dye.streaks().size() == 3);
    for (std::size_t i = 0; i < 3; ++i) {
        const Vec3 start = emitters[i].position;
        const double r = std::hypot(start.y, start.z);
        const DyeStreak& streak = dye.streaks()[i];
        REQUIRE(streak.points.size() > 60);
        for (const DyePoint& p : streak.points) {
            CHECK(p.pos.x - start.x == Approx(p.age).epsilon(1e-6)); // carried along at V = 1
            CHECK(std::hypot(p.pos.y, p.pos.z) == Approx(r).epsilon(1e-3));
            const double turned = 6.0 / (2.0 * std::numbers::pi * r * r) * p.age;
            const Vec3 expected{p.pos.x, start.y * std::cos(turned) - start.z * std::sin(turned), start.y * std::sin(turned) + start.z * std::cos(turned)};
            CHECK(length(p.pos - expected) < 5e-3);
        }
    }
    Mesh mesh;
    addDye(mesh, dye.streaks()[0], {}, 0xffffffff, 0xff808080);
    CHECK_FALSE(mesh.indices.empty());

    rake.emitters = 1;
    CHECK(emitterPositions(rake) == std::vector<Vec3>{{-3.0, 0.5, 0.75}});
    CHECK_FALSE(dyeRakeError(rake).has_value());
    rake.emitters = 0;
    CHECK(dyeRakeError(rake).has_value());
}
