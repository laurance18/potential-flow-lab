// The 3D mode's parameters, sweeps and CSV exports.
#include "core3d/sweep.hpp"
#include "io/data_export3d.hpp"

#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

using namespace pfl::flow3d;
using doctest::Approx;

namespace {

constexpr double k_degree = std::numbers::pi / 180.0;

Scene sphereScene() { return {.elements = {UniformFlow{}, PointDoublet{sphereDoubletStrength(1.0, 1.0), {}, {}}}, .rakes = {}, .view = {}}; }

std::vector<std::vector<std::string>> parse(const std::string& csv) {
    std::vector<std::vector<std::string>> rows;
    std::istringstream text(csv);
    for (std::string line; std::getline(text, line);) {
        std::istringstream cells(line);
        rows.emplace_back();
        for (std::string cell; std::getline(cells, cell, ',');) rows.back().push_back(cell);
    }
    return rows;
}

double number(const std::string& cell) { return std::strtod(cell.c_str(), nullptr); }

} // namespace

TEST_CASE("3D parameters: every one reads back what was set, and sets nothing else") {
    for (const ElementKind kind : k_elementKinds) {
        Scene scene;
        scene.elements = {defaultElement(kind, {0.1, 0.2, 0.3})};
        const auto parameters = elementParameters(kind);
        REQUIRE_FALSE(parameters.empty());
        for (std::size_t p = 0; p < parameters.size(); ++p) {
            const std::optional<SceneElement> changed = withParameter(scene, {0, p}, 0.625);
            REQUIRE(changed.has_value());
            for (std::size_t q = 0; q < parameters.size(); ++q) {
                CHECK(parameters[q].get(*changed) == (q == p ? 0.625 : parameters[q].get(scene.elements[0])));
            }
        }
    }
    Scene scene;
    scene.elements = {UniformFlow{}, Wing{}};
    CHECK(parameterName(scene, {1, 0}) == "#2 Wing: Incidence");
    CHECK(findParameter(scene, {2, 0}) == nullptr);
    CHECK(findParameter(scene, {1, 99}) == nullptr);
    CHECK_FALSE(withParameter(scene, {1, 1}, -1.0).has_value()); // a negative span
}

TEST_CASE("3D sweep: the lift of a wing against its incidence") {
    Scene scene;
    scene.elements = {UniformFlow{}, Wing{.span = 6.0, .chordPanels = 4, .spanPanels = 16}};
    SweepRun run(scene, {1, 0}, pfl::sweepValues(-4.0 * k_degree, 8.0 * k_degree, 4));
    int steps = 0;
    while (!run.done()) {
        CHECK(run.progress() == Approx(steps / 4.0));
        run.step();
        ++steps;
    }
    CHECK(steps == 4);
    REQUIRE(run.samples().size() == 4);
    CHECK(run.samples()[1].wings.at(0).lift == Approx(0.0).epsilon(1e-9)); // flat, at 0 degrees
    const double slope = run.samples()[2].wings[0].lift / std::sin(4.0 * k_degree);
    for (const SweepSample& sample : run.samples()) {
        const WingLoads& w = sample.wings.at(0);
        CHECK(w.alpha == Approx(sample.value));
        CHECK(w.lift == Approx(slope * std::sin(sample.value) * std::cos(sample.value) / std::cos(4.0 * k_degree)).epsilon(0.02));
        CHECK(sample.bodies.empty());
    }
    CHECK(sampleSweep(scene, {1, 0}, 0.1)->wings.at(0).lift == buildFlowModel({.elements = {UniformFlow{}, *withParameter(scene, {1, 0}, 0.1)}, .rakes = {}, .view = {}}).wingLoads.at(0).lift);

    // Values that are not allowed have no sample.
    SweepRun chords(scene, {1, 3}, {-1.0, 0.0, 1.0});
    while (!chords.done()) chords.step();
    CHECK(chords.samples().size() == 2);

    const auto rows = parse(sweepCsv(run.samples()));
    REQUIRE(rows.size() == 5);
    CHECK(rows[0].size() == 19);
    CHECK(rows[4].size() == 19);
    CHECK(rows[4][0] == "4");
    CHECK(rows[4][2] == "wing");
    CHECK(rows[4][3] == "2");
    CHECK(number(rows[4][4]) == Approx(8.0));
    CHECK(number(rows[4][5]) == run.samples()[3].wings[0].lift);
}

TEST_CASE("3D sweep: a sphere grows with its doublet") {
    const std::optional<SweepSample> sample = sampleSweep(sphereScene(), {1, 0}, sphereDoubletStrength(1.5, 1.0));
    REQUIRE(sample.has_value());
    REQUIRE(sample->bodies.size() == 1);
    CHECK(sample->bodies[0].closed);
    CHECK(sample->bodies[0].maxSpeed == Approx(1.5).epsilon(1e-3));
    CHECK(length(sample->bodies[0].rear - sample->bodies[0].front) == Approx(3.0).epsilon(1e-3));
    CHECK(sample->stagnationPoints.size() == 2);
    const auto rows = parse(sweepCsv(std::vector{*sample}));
    REQUIRE(rows.size() == 4);
    CHECK(rows[1][2] == "body");
    CHECK(rows[1][4] == "NaN");
    CHECK(number(rows[1][13]) == Approx(-1.5));
    CHECK(rows[3][2] == "stagnation");
}

TEST_CASE("3D sweep and CSV: a solid body at an angle") {
    Scene scene;
    scene.elements = {UniformFlow{}, Body{}};
    CHECK(parameterName(scene, {1, 0}) == "#2 Body: Incidence");
    SweepRun run(scene, {1, 0}, pfl::sweepValues(-10.0 * k_degree, 10.0 * k_degree, 3));
    while (!run.done()) run.step();
    REQUIRE(run.samples().size() == 3);
    for (const SweepSample& sample : run.samples()) {
        REQUIRE(sample.bodies.size() == 1);
        const SweepBody& b = sample.bodies[0];
        CHECK(b.element == std::optional<std::size_t>(1));
        CHECK(b.loads.alpha == Approx(sample.value));
        CHECK(std::abs(b.loads.lift) < 1e-10);
        CHECK(length(b.rear - b.front) == Approx(2.4));
        CHECK(sample.stagnationPoints.size() == 2);
    }
    CHECK(run.samples()[2].bodies[0].loads.moment > 0.05);
    CHECK(run.samples()[0].bodies[0].loads.moment == Approx(-run.samples()[2].bodies[0].loads.moment));

    const auto rows = parse(sweepCsv(run.samples()));
    REQUIRE(rows.size() == 1 + 3 * 3);
    CHECK(rows[7].size() == rows[0].size());
    CHECK(rows[7][2] == "solid");
    CHECK(rows[7][3] == "2");
    CHECK(number(rows[7][4]) == Approx(10.0));
    CHECK(number(rows[7][7]) == run.samples()[2].bodies[0].loads.moment);

    const FlowModel model = buildFlowModel(scene);
    const auto surface = parse(surfaceCsv(model, {}));
    REQUIRE(surface.size() == 1 + 16 * 24);
    CHECK(surface[1][0] == "solid");
    CHECK(surface[1][1] == "2");
    CHECK(number(surface[1][8]) > 0.5); // at the nose
    const Vec3 inside{0.0, 0.0, 0.0};
    CHECK_FALSE(model.field.inDomain(inside));
}

TEST_CASE("3D CSV: field, slice, lines, surfaces and wing loads hold the numbers of the flow") {
    Scene scene = sphereScene();
    scene.elements.push_back(SymmetryPlane{{0.0, 0.0, -1.5}, {}});
    std::get<SymmetryPlane>(scene.elements[2]).normal = {0.0, 90.0 * k_degree};
    const FlowModel model = buildFlowModel(scene);
    const Box3& box = scene.view.box; // 8 x 5 x 5
    const auto field = parse(fieldCsv(model, box, 9));
    REQUIRE(field.size() == 1 + 9 * 6 * 6);
    CHECK(field[0] == std::vector<std::string>{"x", "y", "z", "u", "v", "w", "speed", "cp"});
    CHECK(field[1][3] == "NaN"); // under the wall
    for (std::size_t i = 1; i < field.size(); ++i) {
        const Vec3 p{number(field[i][0]), number(field[i][1]), number(field[i][2])};
        if (field[i][3] == "NaN") continue;
        CHECK(model.field.inDomain(p));
        CHECK(number(field[i][3]) == model.field.velocity(p).x);
        CHECK(number(field[i][7]) == Approx(1.0 - std::pow(number(field[i][6]), 2.0)));
    }
    const SliceGrid grid = sampleSlice(model.field, box, {.show = true, .axis = SliceAxis::Y}, 9);
    CHECK(parse(sliceCsv(model, grid)).size() == 1 + grid.columns * grid.rows);

    const std::vector<Streamline> lines = computeStreamlines(model.field, {.box = box, .density = 3}, 1.0);
    std::size_t points = 0;
    for (const Streamline& line : lines) points += line.points.size();
    const auto rows = parse(linesCsv(model, lines));
    CHECK(rows.size() == 1 + points);
    CHECK(rows.back()[0] == std::to_string(lines.size()));

    const std::vector<BodySurface> bodies = findBodies(model.field, findStagnationPoints(model.field, box, 1.0), box);
    REQUIRE_FALSE(bodies.empty());
    const auto surface = parse(surfaceCsv(model, bodies));
    CHECK(surface[1][0] == "body");
    CHECK(number(surface[1][8]) == Approx(1.0).epsilon(1e-2)); // beside the stagnation point

    const FlowModel winged = buildFlowModel({.elements = {UniformFlow{}, Wing{}}, .rakes = {}, .view = {}});
    const auto panels = parse(surfaceCsv(winged, {}));
    CHECK(panels.size() == 1 + 6 * 24);
    CHECK(panels[1][0] == "wing");
    CHECK(number(panels[1][9]) == winged.wingLoads[0].deltaCp[0]);
    const auto loads = parse(wingLoadsCsv(winged.wingLoads));
    REQUIRE(loads.size() == 1 + 24);
    CHECK(number(loads[1][2]) == winged.wingLoads[0].lift);
    CHECK(number(loads[1][6]) < -0.9);
}
