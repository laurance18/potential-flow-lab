#include "core/scene.hpp"
#include "core/streamline.hpp"
#include "core/surface_pressure.hpp"
#include "core/vortex_cloud.hpp"
#include "core/vortex_motion.hpp"
#include "core/vortex_patch.hpp"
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

const VortexPatch& patchOf(const Scene& scene, std::size_t i) { return std::get<VortexPatch>(scene.elements[i]); }

// The sum over the vortices, one by one.
Vec2 direct(const std::vector<CloudVortex>& vortices, Vec2 p) {
    Vec2 v;
    for (const CloudVortex& c : vortices) {
        const Vec2 r = p - c.position;
        const double r2 = lengthSquared(r);
        const double s = r2 / (c.core * c.core);
        const double share = s < 1.0 ? 1.0 - std::pow(1.0 - s, 3) : 1.0;
        if (r2 > 0.0) v += Vec2{r.y, -r.x} * (c.circulation * share / (2.0 * pi * r2));
    }
    return v;
}

std::vector<CloudVortex> cloudOf(const VortexPatch& patch) {
    std::vector<CloudVortex> vortices;
    for (const Vec2 p : patchVortices(patch)) vortices.push_back({p, patch.circulation / patch.count, patchCore(patch)});
    return vortices;
}

template <typename Check>
void overView(Check check) {
    for (int j = 0; j < 25; ++j) {
        for (int i = 0; i < 40; ++i) check(Vec2{-3.9 + 0.2 * i, -2.4 + 0.2 * j});
    }
}

// Sum of Gamma, Gamma z, Gamma |z|^2 over the patches.
struct Moments {
    double circulation = 0.0;
    Vec2 centre;
    double spread = 0.0;
};
Moments momentsOf(const Scene& scene) {
    Moments m;
    for (const SceneElement& e : scene.elements) {
        const auto* patch = std::get_if<VortexPatch>(&e);
        if (patch == nullptr) continue;
        for (const Vec2 p : patchVortices(*patch)) {
            const double g = patch->circulation / patch->count;
            m.circulation += g;
            m.centre += p * g;
            m.spread += g * lengthSquared(p);
        }
    }
    return m;
}

Scene pairOf(double distance, int count) {
    return {.elements = {VortexPatch{.circulation = 2.0 * pi, .position = {-0.5 * distance, 0.0}, .radius = 0.5, .count = count},
                         VortexPatch{.circulation = 2.0 * pi, .position = {0.5 * distance, 0.0}, .radius = 0.5, .count = count}},
            .motion = {.freeVortices = true}};
}

} // namespace

TEST_CASE("vortex patch: a point vortex outside, a solid body inside") {
    const VortexPatch patch{.circulation = 3.0, .position = {0.4, -0.3}, .radius = 0.8, .count = 1000};
    const FlowModel model = buildFlowModel(Scene{.elements = {patch}});
    const double edge = 3.0 / (2.0 * pi * 0.8); // the speed there
    overView([&](Vec2 p) {
        const Vec2 r = p - patch.position;
        const double d = length(r);
        const Vec2 v = model.field.velocity(p);
        if (d > 0.8 + patchCore(patch)) {
            CHECK(length(v - Vec2{r.y, -r.x} * (3.0 / (2.0 * pi * d * d))) < 3e-3 * edge);
            CHECK_FALSE(model.field.rotational(p));
        } else if (d < 0.8 - patchCore(patch)) {
            CHECK(length(v - Vec2{r.y, -r.x} * (3.0 / (2.0 * pi * 0.64))) < 1e-2 * edge);
            CHECK(model.field.rotational(p));
        }
    });
    CHECK(length(model.field.velocity(patch.position)) < 1e-3);

    Vec2 centroid;
    for (const Vec2 p : patchVortices(patch)) centroid += p / 1000.0;
    CHECK(length(centroid - patch.position) < 1e-14);
    CHECK_FALSE(vortexPatchError(patch));
    CHECK(vortexPatchError(VortexPatch{.radius = 0.0}));
    CHECK(vortexPatchError(VortexPatch{.count = k_minPatchVortices - 1}));
    CHECK(vortexPatchError(VortexPatch{.count = k_maxPatchVortices + 1}));
    CHECK(vortexPatchError(VortexPatch{.circulation = std::nan("")}));
}

TEST_CASE("vortex cloud: the tree and the images give the direct sum") {
    std::vector<CloudVortex> vortices = cloudOf({.circulation = 5.0, .position = {-1.0, 0.3}, .radius = 0.7, .count = 500});
    const std::vector<CloudVortex> other = cloudOf({.circulation = -2.0, .position = {1.2, -0.4}, .radius = 0.4, .count = 200});
    vortices.insert(vortices.end(), other.begin(), other.end());

    SUBCASE("alone") {
        const VortexCloud cloud(vortices, {});
        overView([&](Vec2 p) { CHECK(length(cloud.velocity(p) - direct(vortices, p)) < 1e-6); });
        const CloudGrid grid(cloud, {{-4.0, -2.5}, {4.0, 2.5}});
        overView([&](Vec2 p) { CHECK(length(grid.velocity(p) - cloud.velocity(p)) < 5e-3); });
    }
    SUBCASE("walls at 60 degrees: five images, and no flow through them") {
        const std::vector<SymmetryWall> walls = {{.point = {-3.0, -2.0}}, {.point = {-3.0, -2.0}, .angle = pi / 3.0}};
        const ImageGroup group = buildImageGroup(walls);
        CHECK(group.exact);
        REQUIRE(group.images.size() == 5);
        std::vector<CloudVortex> all = vortices;
        for (const Isometry& image : group.images) {
            for (const CloudVortex& v : vortices) {
                all.push_back({image.apply(v.position), image.mirrored ? -v.circulation : v.circulation, v.core});
                CHECK(length(image.inverse(image.apply(v.position)) - v.position) < 1e-13);
            }
        }
        const VortexCloud cloud(vortices, group);
        overView([&](Vec2 p) { CHECK(length(cloud.velocity(p) - direct(all, p)) < 1e-6); });
        for (const SymmetryWall& wall : walls) {
            for (int i = 0; i < 40; ++i) CHECK(std::abs(dot(cloud.velocity(wall.point + wall.direction() * (0.2 * i)), wall.normal())) < 1e-13);
        }
    }
    SUBCASE("a channel: the endless rows, as for point vortices") {
        const std::vector<SymmetryWall> walls = {{.point = {0.0, -2.6}, .angle = 0.1}, {.point = {0.0, 2.6}, .angle = 0.1}};
        const VortexCloud cloud(vortices, buildImageGroup(walls));
        std::vector<FlowElement> points;
        for (const CloudVortex& v : vortices) points.push_back(Vortex{.circulation = v.circulation, .position = v.position});
        const ImageSystem images = buildImageSystem(points, walls);
        REQUIRE(images.rows.size() == 2 * vortices.size());
        int compared = 0;
        overView([&](Vec2 p) {
            if (cloud.rotational(p)) return;
            Vec2 v;
            for (const PeriodicRow& row : images.rows) v += velocityFromW(complexVelocity(row, p));
            CHECK(length(cloud.velocity(p) - v) < 1e-6);
            ++compared;
        });
        CHECK(compared > 700);
        for (const SymmetryWall& wall : walls) {
            for (int i = -20; i < 20; ++i) CHECK(std::abs(dot(cloud.velocity(wall.point + wall.direction() * (0.2 * i)), wall.normal())) < 1e-13);
        }
        // Within a core too: next to it and on it the velocity is finite and joins on.
        const Vec2 q = vortices.front().position;
        CHECK(length(cloud.velocity(q) - cloud.velocity(q + Vec2{1e-7, 0.0})) < 1e-4);
    }
    SUBCASE("psi gives the velocity, inside and out; phi only outside") {
        for (const ImageGroup& group : {ImageGroup{}, buildImageGroup(std::vector<SymmetryWall>{{.point = {0.0, -1.5}}}),
                                        buildImageGroup(std::vector<SymmetryWall>{{.point = {0.0, -2.0}}, {.point = {0.0, 2.0}}})}) {
            const VortexCloud cloud(vortices, group);
            const double h = 1e-4;
            for (const Vec2 p : {Vec2{-1.0, 0.3}, Vec2{-0.6, 0.6}, Vec2{1.3, -0.5}, Vec2{0.2, 1.4}, Vec2{2.9, -1.1}}) {
                const auto psi = [&](Vec2 d) { return cloud.complexPotential(p + d).imag(); };
                const Vec2 v = cloud.velocity(p);
                CHECK((psi({0.0, h}) - psi({0.0, -h})) / (2.0 * h) == doctest::Approx(v.x).epsilon(1e-5).scale(1.0));
                CHECK((psi({-h, 0.0}) - psi({h, 0.0})) / (2.0 * h) == doctest::Approx(v.y).epsilon(1e-5).scale(1.0));
                CHECK(std::isnan(cloud.complexPotential(p).real()) == cloud.rotational(p));
            }
        }
    }
}

TEST_CASE("vortex patch: no Cp, no equipotentials inside it, and its centre is a stagnation point") {
    Scene scene{.elements = {UniformFlow{}, VortexPatch{.circulation = 4.0, .position = {0.0, 5.0}, .radius = 0.5}}};
    const FlowModel stream = buildFlowModel(scene);
    CHECK(stream.freeStreamSpeed == doctest::Approx(1.0));
    CHECK(stream.pressureReference() == 0.0);
    REQUIRE(stream.noPressureReason() != nullptr);
    CHECK(std::string(stream.noPressureReason()).find("patch") != std::string::npos);
    CHECK(buildFlowModel(Scene{.elements = {UniformFlow{}}}).noPressureReason() == nullptr);

    const FlowField field = buildFlowModel(Scene{.elements = {VortexPatch{.circulation = 4.0, .position = {0.3, 0.2}, .radius = 0.8}}}).field;
    const Rect view{{-4.0, -2.5}, {4.0, 2.5}};
    const std::vector<Vec2> stagnation = findStagnationPoints(field, view, typicalSpeed(field, view));
    CHECK(std::ranges::any_of(stagnation, [](Vec2 p) { return length(p - Vec2{0.3, 0.2}) < 0.02; }));
    const StreamlineSet lines = computeStreamlines(field, {.bounds = view, .orthogonal = true});
    REQUIRE_FALSE(lines.lines.empty());
    for (const auto& line : lines.lines) {
        for (const Vec2 p : line) CHECK(length(p - Vec2{0.3, 0.2}) > 0.75);
    }
}

TEST_CASE("free patches: a round one only turns; a stream and a wall carry it like a point vortex") {
    Scene alone{.elements = {VortexPatch{.circulation = 2.0 * pi, .position = {0.2, 0.1}, .radius = 1.0, .count = 300}},
                .motion = {.freeVortices = true}};
    const std::vector<Vec2> before = patchVortices(patchOf(alone, 0));
    VortexMotion motion;
    motion.begin(alone);
    for (int i = 0; i < 20; ++i) motion.advance(alone, 0.05); // it turns by 1 radian, clockwise
    CHECK(motion.time() == doctest::Approx(1.0));
    CHECK(length(patchOf(alone, 0).position - Vec2{0.2, 0.1}) < 1e-9);
    const std::vector<Vec2> after = patchVortices(patchOf(alone, 0));
    for (std::size_t i = 0; i < before.size(); ++i) {
        const Vec2 r = before[i] - Vec2{0.2, 0.1};
        if (length(r) > 0.7) continue;
        const Vec2 turned{std::cos(1.0) * r.x + std::sin(1.0) * r.y, -std::sin(1.0) * r.x + std::cos(1.0) * r.y};
        CHECK(length(after[i] - Vec2{0.2, 0.1} - turned) < 0.03);
    }

    Scene wall{.elements = {SymmetryWall{}, UniformFlow{.speed = 0.5}, VortexPatch{.circulation = -2.0 * pi, .position = {0.0, 2.0}, .radius = 0.3, .count = 200}},
               .motion = {.freeVortices = true}};
    motion.begin(wall);
    for (int i = 0; i < 40; ++i) motion.advance(wall, 0.05);
    CHECK(length(patchOf(wall, 2).position - Vec2{2.0 * (0.5 + 0.25), 2.0}) < 2e-3); // Gamma / 4 pi a = 1/4
}

TEST_CASE("free patches: close ones merge, distant ones do not, and what is conserved stays so") {
    for (const bool close : {true, false}) {
        const double distance = close ? 1.4 : 2.1; // 2.8 and 4.2 radii
        Scene scene = pairOf(distance, 150);
        const Scene original = scene;
        const Moments start = momentsOf(scene);
        VortexMotion motion;
        motion.begin(scene);
        double smallest = distance;
        const double period = pi * distance * distance; // of two point vortices
        for (int i = 0; i < 160; ++i) {
            motion.advance(scene, 1.5 * period / 160.0);
            smallest = std::min(smallest, length(patchOf(scene, 0).position - patchOf(scene, 1).position));
        }
        CHECK(motion.time() == doctest::Approx(1.5 * period));
        if (close) CHECK(smallest < 0.5 * distance);
        else CHECK(smallest > 0.95 * distance);
        const Moments end = momentsOf(scene);
        CHECK(end.circulation == doctest::Approx(start.circulation).epsilon(1e-12));
        CHECK(length(end.centre - start.centre) < 1e-6);
        CHECK(end.spread == doctest::Approx(start.spread).epsilon(1e-6));
        CHECK(motion.startOf(scene).elements == original.elements);
        motion.reset(scene);
        CHECK(scene.elements == original.elements);
    }
}

TEST_CASE("free patches: with point vortices, sinks and pinned ones") {
    // A point vortex inside a patch: the total is conserved, and nothing collides.
    Scene mixed{.elements = {VortexPatch{.circulation = 4.0, .position = {0.0, 0.0}, .radius = 0.6, .count = 100},
                             Vortex{.circulation = 3.0, .position = {0.31, 0.02}}, Vortex{.circulation = -1.0, .position = {1.5, 0.0}}},
                .motion = {.freeVortices = true}};
    const auto centre = [&] {
        const Moments m = momentsOf(mixed);
        return m.centre + std::get<Vortex>(mixed.elements[1]).position * 3.0 - std::get<Vortex>(mixed.elements[2]).position;
    };
    const Vec2 before = centre();
    VortexMotion motion;
    motion.begin(mixed);
    for (int i = 0; i < 100; ++i) motion.advance(mixed, 0.02);
    CHECK(motion.time() == doctest::Approx(2.0));
    CHECK(length(centre() - before) < 1e-6);
    CHECK_FALSE(motion.collision());

    Scene sink{.elements = {SourceSink{.strength = -6.0, .position = {1.0, 0.0}}, VortexPatch{.position = {0.0, 0.0}, .radius = 0.3, .count = 60}},
               .motion = {.freeVortices = true}};
    motion.begin(sink);
    for (int i = 0; i < 200; ++i) motion.advance(sink, 0.01);
    REQUIRE(motion.collision());
    CHECK(motion.collision()->elements == std::vector<std::size_t>{0, 1});
    CHECK(motion.collision()->position == Vec2{1.0, 0.0});

    Scene pinned{.elements = {VortexPatch{.circulation = 2.0 * pi, .radius = 0.5, .count = 100, .pinned = true}, Vortex{.position = {2.0, 0.0}}},
                 .motion = {.freeVortices = true}};
    const SceneElement still = pinned.elements[0];
    motion.begin(pinned);
    for (int i = 0; i < 100; ++i) motion.advance(pinned, 0.05);
    CHECK(pinned.elements[0] == still);
    CHECK(length(std::get<Vortex>(pinned.elements[1]).position) == doctest::Approx(2.0).epsilon(1e-3));
    CHECK(std::atan2(std::get<Vortex>(pinned.elements[1]).position.y, std::get<Vortex>(pinned.elements[1]).position.x) ==
          doctest::Approx(-5.0 / 4.0).epsilon(2e-3)); // Gamma t / 2 pi r^2, clockwise
}

TEST_CASE("free patches: edits on the way, and files") {
    Scene scene = pairOf(1.5, 80);
    VortexMotion motion;
    motion.begin(scene);
    for (int i = 0; i < 20; ++i) motion.advance(scene, 0.05);
    REQUIRE(patchOf(scene, 0).deformed());

    std::get<VortexPatch>(scene.elements[0]).circulation = 5.0;
    motion.edited(scene);
    CHECK(motion.started());

    // Moved by hand: it keeps its shape, and what is shown is the new start, which a file can hold.
    const std::vector<Vec2> shape = patchOf(scene, 0).shape;
    scene.elements[0] = movedTo(scene.elements[0], {-2.0, 1.0});
    motion.edited(scene);
    CHECK_FALSE(motion.started());
    CHECK(patchOf(scene, 0).shape == shape);
    CHECK(motion.startOf(scene).elements == scene.elements);
    const SceneLoadResult loaded = sceneFromJson(sceneToJson(scene));
    REQUIRE_MESSAGE(loaded.scene, loaded.error);
    CHECK(loaded.scene->elements == scene.elements);

    // Another number of vortices makes it round again.
    std::get<VortexPatch>(scene.elements[0]).count = 90;
    CHECK_FALSE(patchOf(scene, 0).deformed());
    CHECK(patchVortices(patchOf(scene, 0)).size() == 90);

    const std::string round = sceneToJson(Scene{.elements = {VortexPatch{.pinned = true}}});
    CHECK(round.find("shape") == std::string::npos);
    CHECK(sceneFromJson(round).scene->elements == std::vector<SceneElement>{VortexPatch{.pinned = true}});
    const auto file = [](const std::string& patch) {
        return sceneFromJson(R"({"format": "pfl-scene", "version": 1, "elements": [{"type": "vortex_patch", "circulation": 1, "x": 0, "y": 0, )" + patch + "}]}");
    };
    CHECK(file(R"("radius": 1, "vortices": 50)").scene);
    CHECK_FALSE(file(R"("radius": -1, "vortices": 50)").scene);
    CHECK_FALSE(file(R"("radius": 1, "vortices": 5)").scene);
    CHECK_FALSE(file(R"("radius": 1, "vortices": 50, "shape": [[0, 0]])").scene);
}

TEST_CASE("vortex patch: warnings about walls") {
    const Scene across{.elements = {SymmetryWall{}, VortexPatch{.position = {0.0, 0.3}, .radius = 0.5}}};
    const std::vector<std::string> warnings = sceneWarnings(across, buildFlowModel(across));
    CHECK(std::ranges::any_of(warnings, [](const std::string& w) { return w.find("reaches across wall #1") != std::string::npos; }));
    const Scene clear{.elements = {SymmetryWall{}, VortexPatch{.position = {0.0, 0.8}, .radius = 0.5}}};
    for (const std::string& w : sceneWarnings(clear, buildFlowModel(clear))) FAIL_CHECK(w);
}
