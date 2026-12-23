#include "core/surface_pressure.hpp"
#include "core/vortex_motion.hpp"
#include "io/data_export.hpp"
#include "io/examples.hpp"
#include "io/scene_io.hpp"

#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <string>
#include <vector>

using namespace pfl;

namespace {

constexpr double pi = std::numbers::pi;

Scene freeScene(std::vector<SceneElement> elements) {
    return {.elements = std::move(elements), .motion = {.freeVortices = true}};
}

Vec2 at(const Scene& scene, std::size_t i) { return *anchorPoint(scene.elements[i]); }

// Moves `scene` on by `time` in frames of `dt`.
VortexMotion run(Scene& scene, double time, double dt) {
    VortexMotion motion;
    motion.begin(scene);
    const int frames = static_cast<int>(std::lround(time / dt));
    for (int i = 0; i < frames; ++i) motion.advance(scene, time / frames);
    return motion;
}

Scene example(const std::string& file) {
    const auto examples = exampleScenes();
    const auto found = std::ranges::find_if(examples, [&](const ExampleScene& e) { return file == e.file; });
    REQUIRE(found != examples.end());
    const SceneLoadResult result = loadExampleScene(*found);
    REQUIRE(result.scene);
    return *result.scene;
}

} // namespace

TEST_CASE("free vortices: two of them keep their distance and turn once in 4 pi^2 d^2 / (Gamma1 + Gamma2)") {
    const double g1 = 5.0;
    const double g2 = 2.0;
    const Vec2 a{-0.7, 0.2};
    const Vec2 b{1.1, 0.9};
    Scene scene = freeScene({Vortex{.circulation = g1, .position = a}, Vortex{.circulation = g2, .position = b}});
    const double d = length(a - b);
    const double period = 4.0 * pi * pi * d * d / (g1 + g2);

    VortexMotion motion = run(scene, period / 4.0, 1.0 / 60.0);
    CHECK(motion.time() == doctest::Approx(period / 4.0));
    CHECK(length(at(scene, 0) - at(scene, 1)) == doctest::Approx(d).epsilon(1e-8));
    // A quarter turn about the centre of vorticity, clockwise since the circulations are positive.
    const Vec2 centre = (a * g1 + b * g2) / (g1 + g2);
    CHECK(length(at(scene, 0) - (centre - perp(a - centre))) < 1e-7);

    for (int i = 0; i < 400; ++i) motion.advance(scene, period * (0.75 + 2.0) / 400.0); // three turns in all
    CHECK(length(at(scene, 0) - a) < 1e-6);
    CHECK(length(at(scene, 1) - b) < 1e-6);
    CHECK_FALSE(motion.collision());
    CHECK(motion.paths().size() == 2);
    CHECK(motion.paths()[0].points.front() == a);
    CHECK(motion.paths()[0].points.back() == at(scene, 0));
}

TEST_CASE("free vortices: an opposite pair travels straight on at Gamma / 2 pi d") {
    Scene scene = example("free_vortex_dipole.json");
    REQUIRE(vorticesMove(scene));
    run(scene, 5.0, 0.02);
    CHECK(length(at(scene, 0) - Vec2{2.0, 0.5}) < 1e-8);
    CHECK(length(at(scene, 1) - Vec2{2.0, -0.5}) < 1e-8);
}

TEST_CASE("free vortices: the images in walls carry a vortex along them") {
    SUBCASE("one wall: Gamma / 4 pi a") {
        Scene scene = example("free_vortex_wall.json");
        run(scene, 8.0, 0.05);
        CHECK(length(at(scene, 1) - Vec2{-1.0, 1.0}) < 1e-8);
    }
    SUBCASE("a channel: (Gamma / 4 h) cot(pi a / h)") {
        const double h = 2.0;
        const double a = 0.6;
        Scene scene = freeScene({SymmetryWall{.point = {0.0, -1.0}}, SymmetryWall{.point = {0.0, 1.0}},
                                 Vortex{.circulation = 3.0, .position = {0.0, -1.0 + a}}});
        run(scene, 4.0, 0.1);
        CHECK(length(at(scene, 2) - Vec2{-4.0 * 3.0 / (4.0 * h) / std::tan(pi * a / h), -1.0 + a}) < 1e-8);
    }
    SUBCASE("a corner: 1 / x^2 + 1 / y^2 stays the same") {
        Scene scene = freeScene({SymmetryWall{}, SymmetryWall{.angle = pi / 2.0}, Vortex{.circulation = -4.0, .position = {0.5, 2.0}}});
        const auto invariant = [&] { return 1.0 / (at(scene, 2).x * at(scene, 2).x) + 1.0 / (at(scene, 2).y * at(scene, 2).y); };
        const double before = invariant();
        run(scene, 10.0, 0.05);
        CHECK(length(at(scene, 2) - Vec2{0.5, 2.0}) > 1.0);
        CHECK(invariant() == doctest::Approx(before).epsilon(1e-7));
    }
}

TEST_CASE("free vortices: the three of the example meet at the origin at t = 3 sqrt 2") {
    Scene scene = example("free_vortex_collapse.json");
    const double side = length(at(scene, 0) - at(scene, 1));
    VortexMotion motion;
    motion.begin(scene);
    // The triangle keeps its shape, and the squares of its sides shrink in proportion to the time left.
    const double end = 3.0 * std::numbers::sqrt2;
    for (int i = 0; i < 60; ++i) motion.advance(scene, end / 80.0);
    CHECK(length(at(scene, 0) - at(scene, 1)) == doctest::Approx(0.5 * side).epsilon(1e-6));
    CHECK(length(at(scene, 0) - at(scene, 2)) / length(at(scene, 0) - at(scene, 1)) == doctest::Approx(std::sqrt(1.5)).epsilon(1e-6));
    CHECK_FALSE(motion.collision());
    for (int i = 0; i < 60; ++i) motion.advance(scene, end / 80.0);
    REQUIRE(motion.collision());
    CHECK(motion.time() == doctest::Approx(end).epsilon(1e-5));
    CHECK(motion.collision()->elements == std::vector<std::size_t>{0, 1, 2});
    CHECK(length(motion.collision()->position) < 1e-6);

    const double time = motion.time();
    motion.advance(scene, 1.0); // nothing moves after it
    CHECK(motion.time() == time);

    motion.reset(scene);
    CHECK_FALSE(motion.collision());
    CHECK(motion.time() == 0.0);
    CHECK(scene.elements == example("free_vortex_collapse.json").elements);
}

TEST_CASE("free vortices: the circulation's centre, its spread and the energy are conserved") {
    Scene scene = freeScene({Vortex{.circulation = 4.0, .position = {-1.0, 0.0}}, Vortex{.circulation = -2.5, .position = {0.8, 0.4}},
                             Vortex{.circulation = 3.0, .position = {0.1, -1.2}}, Vortex{.circulation = 1.5, .position = {0.3, 1.5}}});
    struct Invariants {
        Vec2 centre;
        double spread = 0.0;
        double energy = 0.0;
    };
    const auto invariants = [&scene] {
        Invariants r;
        for (std::size_t i = 0; i < scene.elements.size(); ++i) {
            const auto& a = std::get<Vortex>(scene.elements[i]);
            r.centre += a.position * a.circulation;
            r.spread += a.circulation * lengthSquared(a.position);
            for (std::size_t j = 0; j < i; ++j) {
                const auto& b = std::get<Vortex>(scene.elements[j]);
                r.energy -= a.circulation * b.circulation * std::log(length(a.position - b.position));
            }
        }
        return r;
    };
    const Invariants before = invariants();
    Scene coarse = scene;
    run(scene, 20.0, 1.0 / 60.0);
    const Invariants after = invariants();
    CHECK(length(after.centre - before.centre) < 1e-9);
    CHECK(std::abs(after.spread - before.spread) < 1e-7);
    CHECK(std::abs(after.energy - before.energy) < 1e-7);

    // The same paths at another frame rate.
    run(coarse, 20.0, 0.25);
    for (std::size_t i = 0; i < 4; ++i) CHECK(length(at(scene, i) - at(coarse, i)) < 1e-5);
}

TEST_CASE("free vortices: a stream carries one along, a sink swallows it") {
    Scene stream = freeScene({UniformFlow{.speed = 1.5, .angle = 0.4}, Vortex{.circulation = 9.0, .position = {1.0, 1.0}}});
    run(stream, 2.0, 0.1);
    CHECK(length(at(stream, 1) - (Vec2{1.0, 1.0} + Vec2{std::cos(0.4), std::sin(0.4)} * 3.0)) < 1e-9);

    // dr/dt = -Lambda / 2 pi r: it arrives at t = pi r0^2 / Lambda.
    Scene sink = freeScene({SourceSink{.strength = -4.0, .position = {0.0, 0.5}}, Vortex{.position = {1.2, 0.5}}});
    const VortexMotion motion = run(sink, 2.0, 0.02);
    REQUIRE(motion.collision());
    CHECK(motion.time() == doctest::Approx(pi * 1.44 / 4.0).epsilon(1e-4));
    CHECK(motion.collision()->elements == std::vector<std::size_t>{0, 1});
    CHECK(motion.collision()->position == Vec2{0.0, 0.5});
}

TEST_CASE("free vortices: pinned ones stay, and what stops the rest") {
    Scene scene = freeScene({Vortex{.circulation = 2.0 * pi, .position = {0.0, 0.0}, .pinned = true},
                             Vortex{.circulation = 2.0 * pi, .position = {1.0, 0.0}}});
    CHECK(vorticesMove(scene));
    run(scene, 2.0 * pi, 0.05); // once round the pinned one, at speed 1 and radius 1
    CHECK(at(scene, 0) == Vec2{0.0, 0.0});
    CHECK(length(at(scene, 1) - Vec2{1.0, 0.0}) < 1e-7);

    std::get<Vortex>(scene.elements[1]).pinned = true;
    CHECK(motionObstacle(scene));
    CHECK_FALSE(vorticesMove(scene));
    CHECK(motionObstacle(freeScene({UniformFlow{}})));
    for (const SceneElement& e : {SceneElement{Doublet{}}, SceneElement{SectorFlow{}}, SceneElement{PanelBody{}}, SceneElement{ThinAirfoil{}}}) {
        Scene blocked = freeScene({Vortex{.position = {3.0, 0.0}}, Vortex{.position = {4.0, 0.0}}, e});
        const std::optional<std::string> why = motionObstacle(blocked);
        REQUIRE(why);
        CHECK(why->find("#3") != std::string::npos);
        const Scene before = blocked;
        CHECK_FALSE(run(blocked, 1.0, 0.1).started());
        CHECK(blocked.elements == before.elements);
    }
    Scene off = freeScene({Vortex{}, Vortex{.position = {1.0, 0.0}}});
    off.motion.freeVortices = false;
    CHECK_FALSE(run(off, 1.0, 0.1).started());
}

TEST_CASE("free vortices: no Cp while they move") {
    // A Rankine oval, and a vortex too weak to disturb it.
    Scene scene{.elements = {UniformFlow{}, SourceSink{.strength = 2.0, .position = {-1.0, 0.0}},
                             SourceSink{.strength = -2.0, .position = {1.0, 0.0}}, Vortex{.circulation = 1e-9, .position = {0.0, 2.0}}}};
    const Rect view{{-4.0, -2.5}, {4.0, 2.5}};
    const FlowModel steady = buildFlowModel(scene);
    CHECK(steady.steady);
    CHECK(steady.pressureReference() == doctest::Approx(1.0));
    CHECK_FALSE(findBodySurfaces(steady, view).empty());

    scene.motion.freeVortices = true;
    const FlowModel moving = buildFlowModel(scene);
    CHECK_FALSE(moving.steady);
    CHECK(moving.freeStreamSpeed == doctest::Approx(1.0));
    CHECK(moving.pressureReference() == 0.0);
    CHECK(findBodySurfaces(moving, view).empty());
    const std::string csv = fieldCsv(moving, view, 2, 2);
    CHECK(csv.find("NaN") != std::string::npos);

    std::get<Vortex>(scene.elements[3]).pinned = true;
    CHECK(buildFlowModel(scene).steady);
}

TEST_CASE("free vortices: edits on the way") {
    const Scene original = freeScene({UniformFlow{.speed = 0.5}, Vortex{.position = {0.0, 0.0}}, Vortex{.position = {1.0, 0.0}},
                                      Vortex{.position = {0.0, 2.0}}});
    Scene scene = original;
    VortexMotion motion = run(scene, 1.0, 0.1);
    CHECK(at(scene, 1) != at(original, 1));
    CHECK(motion.startOf(scene).elements == original.elements);

    SUBCASE("a circulation or another element: the motion goes on, and keeps its start") {
        std::get<Vortex>(scene.elements[1]).circulation = 7.0;
        std::get<UniformFlow>(scene.elements[0]).speed = 2.0;
        motion.edited(scene);
        CHECK(motion.started());
        motion.advance(scene, 0.5);
        motion.reset(scene);
        CHECK(at(scene, 1) == at(original, 1));
        CHECK(std::get<Vortex>(scene.elements[1]).circulation == 7.0);
    }
    SUBCASE("a vortex moved by hand: the arrangement is the new start") {
        std::get<Vortex>(scene.elements[2]).position = {-2.0, -2.0};
        motion.edited(scene);
        CHECK_FALSE(motion.started());
        CHECK(motion.paths().empty());
        CHECK(motion.startOf(scene).elements == scene.elements);
    }
    SUBCASE("a new element: likewise") {
        scene.elements.push_back(Vortex{.position = {3.0, 3.0}});
        motion.edited(scene);
        CHECK_FALSE(motion.started());
        CHECK(motion.startOf(scene).elements == scene.elements);
    }
    SUBCASE("a deleted element: the others keep their start and paths") {
        const Vec2 last = at(scene, 3);
        scene.elements.erase(scene.elements.begin() + 2);
        motion.erased(2);
        motion.edited(scene);
        CHECK(motion.started());
        REQUIRE(motion.paths().size() == 2);
        CHECK(motion.paths()[1].element == 2);
        CHECK(motion.paths()[1].points.back() == last);
        motion.reset(scene);
        CHECK(at(scene, 1) == at(original, 1));
        CHECK(at(scene, 2) == at(original, 3));
    }
}

TEST_CASE("free vortices: saved with the scene; older files have none") {
    Scene scene = freeScene({Vortex{.circulation = 1.0, .pinned = true}, Vortex{.position = {1.0, 0.0}}});
    scene.motion.showPaths = false;
    scene.motion.speed = 0.25;
    const SceneLoadResult result = sceneFromJson(sceneToJson(scene));
    REQUIRE_MESSAGE(result.scene, result.error);
    CHECK(result.scene->motion == scene.motion);
    CHECK(result.scene->elements == scene.elements);
    CHECK(describe(scene.elements[0]).find("pinned") != std::string::npos);

    const std::string plain = sceneToJson(Scene{.elements = {Vortex{}}});
    CHECK(plain.find("motion") == std::string::npos);
    CHECK(plain.find("pinned") == std::string::npos);
    CHECK(sceneFromJson(plain).scene->motion == MotionSettings{});
    CHECK_FALSE(sceneFromJson(R"({"format": "pfl-scene", "version": 1, "elements": [], "motion": {"speed": 0}})").scene);
}
