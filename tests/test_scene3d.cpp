// 3D mode, files: scenes survive saving and loading, bad files are refused with a reason, and 2D and 3D
// files are told apart.
#include "core/history.hpp"
#include "io/examples.hpp"
#include "io/scene3d_io.hpp"

#include <doctest/doctest.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <string>

using namespace pfl;
using doctest::Approx;

namespace {

flow3d::Scene sampleScene() {
    flow3d::Scene scene;
    scene.elements = {flow3d::UniformFlow{1.7, {0.4, -0.2}}, flow3d::PointSource{-3.5, {0.1, 0.2, 0.3}},
                      flow3d::PointDoublet{2.25, {-1.0, 0.5, 0.0}, {1.0, 0.7}}, flow3d::SymmetryPlane{{0.0, 0.0, -1.0}, {}}};
    flow3d::Wing wing{.position = {0.5, 0.25, 1.0}, .planform = flow3d::Planform::Elliptical, .span = 3.5, .rootChord = 0.9, .tipChord = 0.4};
    wing.sweep = 0.3;
    wing.dihedral = 0.1;
    wing.incidence = 0.05;
    wing.twist = -0.04;
    wing.bank = 0.2;
    wing.heading = -0.3;
    wing.nacaCamber = 2;
    wing.nacaPosition = 5;
    wing.chordPanels = 7;
    wing.spanPanels = 18;
    scene.elements.push_back(wing);
    scene.elements.push_back(flow3d::VortexLine{.circulation = -1.25, .position = {0.0, 1.0, 2.0}, .axis = {0.5, 0.25}});
    scene.elements.push_back(flow3d::VortexRing{.circulation = 3.5, .position = {1.0, 0.0, 0.5}, .axis = {-0.5, 0.75}, .radius = 0.625});
    scene.rakes = {{.start = {-1.0, 0.5, 0.25}, .end = {-1.0, 0.5, 1.25}, .emitters = 5}, {}};
    scene.view.showWakes = false;
    scene.view.slice = {.show = true, .axis = flow3d::SliceAxis::Z, .position = 0.375, .quantity = flow3d::SliceQuantity::Disturbance};
    scene.view.box = {{-1.0, -2.0, -3.0}, {4.0, 5.0, 6.0}};
    scene.view.camera = {.target = {0.1, 0.2, 0.3}, .azimuth = 0.5, .elevation = -0.25, .distance = 7.5, .orthographic = true};
    scene.view.seeds = flow3d::SeedPattern::VerticalSheet;
    scene.view.density = 13;
    scene.view.sheetOffset = 0.75;
    scene.view.showArrows = false;
    scene.view.showParticles = false;
    return scene;
}

struct TemporaryFile {
    std::filesystem::path path;
    TemporaryFile(const char* name, const std::string& text) : path(std::filesystem::temp_directory_path() / name) {
        std::ofstream(path, std::ios::binary) << text;
    }
    ~TemporaryFile() {
        std::error_code ignored;
        std::filesystem::remove(path, ignored);
    }
};

std::string withElement(const std::string& element) {
    return R"({"format": "pfl-scene-3d", "version": 1, "elements": [)" + element + "]}";
}

} // namespace

TEST_CASE("3D scene: saving and loading gives the same scene") {
    const flow3d::Scene scene = sampleScene();
    const Scene3DLoadResult loaded = scene3dFromJson(scene3dToJson(scene));
    REQUIRE_MESSAGE(loaded.scene.has_value(), loaded.error);
    const flow3d::Scene& s = *loaded.scene;
    REQUIRE(s.elements.size() == 7);
    const auto& line = std::get<flow3d::VortexLine>(s.elements[5]);
    CHECK(line.circulation == -1.25);
    CHECK(line.position == flow3d::Vec3{0.0, 1.0, 2.0});
    CHECK(line.axis.azimuth == Approx(0.5));
    const auto& ring = std::get<flow3d::VortexRing>(s.elements[6]);
    CHECK(ring.circulation == 3.5);
    CHECK(ring.radius == 0.625);
    CHECK(ring.position == flow3d::Vec3{1.0, 0.0, 0.5});
    CHECK(ring.axis.elevation == Approx(0.75));
    const auto& uniform = std::get<flow3d::UniformFlow>(s.elements[0]);
    CHECK(uniform.speed == 1.7);
    CHECK(uniform.direction.azimuth == Approx(0.4));
    CHECK(uniform.direction.elevation == Approx(-0.2));
    CHECK(std::get<flow3d::PointSource>(s.elements[1]) == std::get<flow3d::PointSource>(scene.elements[1]));
    const auto& doublet = std::get<flow3d::PointDoublet>(s.elements[2]);
    CHECK(doublet.position == flow3d::Vec3{-1.0, 0.5, 0.0});
    CHECK(doublet.axis.elevation == Approx(0.7));
    CHECK(std::get<flow3d::SymmetryPlane>(s.elements[3]).normal == flow3d::Direction{});
    const auto& wing = std::get<flow3d::Wing>(s.elements[4]);
    const auto& saved = std::get<flow3d::Wing>(scene.elements[4]);
    CHECK(wing.position == saved.position);
    CHECK(wing.planform == saved.planform);
    CHECK(wing.span == saved.span);
    CHECK(wing.rootChord == saved.rootChord);
    CHECK(wing.tipChord == saved.tipChord);
    CHECK(wing.sweep == Approx(saved.sweep));
    CHECK(wing.dihedral == Approx(saved.dihedral));
    CHECK(wing.incidence == Approx(saved.incidence));
    CHECK(wing.twist == Approx(saved.twist));
    CHECK(wing.bank == Approx(saved.bank));
    CHECK(wing.heading == Approx(saved.heading));
    CHECK(wing.nacaCamber == saved.nacaCamber);
    CHECK(wing.nacaPosition == saved.nacaPosition);
    CHECK(wing.chordPanels == saved.chordPanels);
    CHECK(wing.spanPanels == saved.spanPanels);
    CHECK(s.view.showWings);
    CHECK_FALSE(s.view.showWakes);
    CHECK(s.view.slice == scene.view.slice);
    CHECK(s.rakes == scene.rakes);
    CHECK(s.view.box == scene.view.box);
    CHECK(s.view.camera.target == scene.view.camera.target);
    CHECK(s.view.camera.azimuth == Approx(0.5));
    CHECK(s.view.camera.distance == 7.5);
    CHECK(s.view.camera.orthographic);
    CHECK(s.view.seeds == flow3d::SeedPattern::VerticalSheet);
    CHECK(s.view.density == 13);
    CHECK(s.view.sheetOffset == 0.75);
    CHECK_FALSE(s.view.showArrows);
    CHECK_FALSE(s.view.showParticles);
    CHECK(s.view.showBodies);
}

TEST_CASE("3D scene: files that are wrong are refused with a reason") {
    const auto error = [](const std::string& text) {
        const Scene3DLoadResult result = scene3dFromJson(text);
        CHECK_FALSE(result.scene.has_value());
        return result.error;
    };
    CHECK(error("not json").find("JSON") != std::string::npos);
    CHECK(error("[]").find("JSON") != std::string::npos);
    CHECK(error(R"({"format": "pfl-scene", "version": 1, "elements": []})").find("3D") != std::string::npos);
    CHECK(error(R"({"format": 3})").find("could not be read") != std::string::npos);
    CHECK(error(R"({"format": "pfl-scene-3d", "version": 9, "elements": []})").find("version 9") != std::string::npos);
    CHECK(error(R"({"format": "pfl-scene-3d", "version": 1})").find("elements") != std::string::npos);
    CHECK(error(withElement(R"({"type": "vortex"})")).find("vortex") != std::string::npos);
    CHECK(error(withElement(R"({"type": "source", "strength": 1, "x": 0, "y": 0})")).find("element #1") != std::string::npos);
    CHECK(error(withElement(R"({"type": "uniform", "speed": -1, "azimuth_deg": 0, "elevation_deg": 0})")).find("negative") !=
          std::string::npos);
    const std::string wing = R"({"type": "wing", "x": 0, "y": 0, "z": 0, "root_chord": 1, )";
    CHECK(error(withElement(wing + R"("sweep_deg": 10})")).find("element #1") != std::string::npos); // no span
    CHECK(error(withElement(wing + R"("span": -2})")).find("span") != std::string::npos);
    CHECK(error(withElement(wing + R"("span": 2, "planform": "round"})")).find("round") != std::string::npos);
    CHECK(error(withElement(wing + R"("span": 2, "span_panels": 5000})")).find("anels") != std::string::npos);
    const std::string body = R"({"type": "body", "x": 0, "y": 0, "z": 0, "length": 2, "width": 1, )";
    CHECK(error(withElement(body + R"("shape": "ellipsoid"})")).find("element #1") != std::string::npos); // no height
    CHECK(error(withElement(body + R"("height": 1, "shape": "cube"})")).find("cube") != std::string::npos);
    CHECK(error(withElement(body + R"("height": 0})")).find("height") != std::string::npos);
    CHECK(error(withElement(body + R"("height": 1, "round_panels": 13})")).find("multiple of 4") != std::string::npos);
    CHECK(scene3dFromJson(withElement(body + R"("height": 1})")).scene.has_value()); // the rest has defaults
    CHECK(error(withElement(body + R"("height": 1, "shape": "fuselage", "nose_share": 0.8})")).find("nose") != std::string::npos);
    const std::string head = R"({"format": "pfl-scene-3d", "version": 1, "elements": [], "view": )";
    CHECK(error(head + R"({"x_min": 5}})").find("view") != std::string::npos);
    CHECK(error(head + R"({"streamline_density": 0}})").find("density") != std::string::npos);
    CHECK(error(head + R"({"streamline_density": 100000}})").find("density") != std::string::npos);
    CHECK(error(head + R"({"camera": {"distance": 0}}})").find("camera") != std::string::npos);
    CHECK(error(head + R"({"streamline_seeds": "spiral"}})").find("spiral") != std::string::npos);
    const std::string rakes = R"({"format": "pfl-scene-3d", "version": 1, "elements": [], "dye_rakes": )";
    CHECK(error(rakes + R"([{"x1": 0, "y1": 0, "z1": 0, "x2": 1, "y2": 0, "z2": 0, "emitters": 99}]})").find("dye rake #1") != std::string::npos);
    CHECK(error(rakes + R"([{"x1": 0}]})").find("dye rake #1") != std::string::npos);
    CHECK(error(head + R"({"slice": {"axis": "w"}}})").find("axis \"w\"") != std::string::npos);
    CHECK(error(head + R"({"slice": {"quantity": "heat"}}})").find("heat") != std::string::npos);
}

TEST_CASE("2D and 3D scene files are told apart, and neither mode reads the other's") {
    const TemporaryFile flat("pfl_kind_2d.json", sceneToJson(Scene{}));
    const TemporaryFile solid("pfl_kind_3d.json", scene3dToJson(sampleScene()));
    const TemporaryFile other("pfl_kind_other.json", R"({"format": 7})");
    CHECK(sceneFileKind(flat.path) == SceneFileKind::Flow2D);
    CHECK(sceneFileKind(solid.path) == SceneFileKind::Flow3D);
    CHECK(sceneFileKind(other.path) == SceneFileKind::Unknown);
    CHECK(sceneFileKind("no such file.json") == SceneFileKind::Unknown);
    CHECK_FALSE(loadSceneFile(solid.path).scene.has_value());
    CHECK_FALSE(loadScene3dFile(flat.path).scene.has_value());
    CHECK(loadScene3dFile(solid.path).scene.has_value());
}

TEST_CASE("3D examples: every file is built in, loads without warnings and gives a flow") {
    std::size_t files = 0;
    for (const auto& entry : std::filesystem::directory_iterator(std::filesystem::path(PFL_EXAMPLES_DIR) / "3d")) {
        const std::string name = entry.path().filename().string();
        INFO(name);
        CHECK(std::ranges::any_of(examples3d(), [&name](const Example3D& e) { return name == e.file; }));
        CHECK(sceneFileKind(entry.path()) == SceneFileKind::Flow3D);
        ++files;
    }
    CHECK(files == examples3d().size());
    for (const Example3D& example : examples3d()) {
        INFO(example.file);
        const Scene3DLoadResult result = loadExample3d(example);
        REQUIRE_MESSAGE(result.scene.has_value(), result.error);
        const flow3d::FlowModel model = flow3d::buildFlowModel(*result.scene);
        CHECK_FALSE(model.field.empty());
        CHECK(flow3d::sceneWarnings(*result.scene, model).empty());
    }
}

TEST_CASE("the edit history works for 3D elements too") {
    SnapshotHistory<std::vector<flow3d::SceneElement>> history;
    history.reset({});
    const std::vector<flow3d::SceneElement> one = {flow3d::PointSource{}};
    CHECK(history.commit(one));
    CHECK_FALSE(history.commit(one));
    CHECK(history.undo(one)->empty());
    CHECK(history.redo({})->size() == 1);
}
