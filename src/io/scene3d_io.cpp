#include "io/scene3d_io.hpp"

#include "embedded_resources.hpp"
#include "io/data_export.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pfl {
namespace flow3d {
namespace {

using nlohmann::json;

constexpr const char* k_format2d = "pfl-scene";
constexpr const char* k_format3d = "pfl-scene-3d";
constexpr int k_version = 1;
constexpr double k_degrees = 180.0 / std::numbers::pi;
constexpr int k_maxDensity = 40; // lines across the box

constexpr std::array<std::pair<SeedPattern, const char*>, 3> k_seedPatterns = {
    {{SeedPattern::Grid, "grid"}, {SeedPattern::HorizontalSheet, "horizontal"}, {SeedPattern::VerticalSheet, "vertical"}}};

// Keep in step with the files listed in src/io/CMakeLists.txt.
constexpr Example3D k_examples[] = {
    {"sphere.json", "Sphere",
     "Uniform flow V∞ = 1 and a doublet μ = 2π: a sphere of radius R = (μ/2πV∞)^(1/3) = 1.\n"
     "The flow is 1.5 V∞ round its middle (2 V∞ on a cylinder), where Cp = -1.25."},
    {"rankine_half_body.json", "Rankine half-body",
     "Uniform flow V∞ = 1 and a source Λ = 4π at (-2, 0, 0).\n"
     "The nose is √(Λ/4πV∞) = 1 ahead of the source; far downstream the radius is √(Λ/πV∞) = 2."},
    {"rankine_ovoid.json", "Rankine ovoid",
     "Uniform flow V∞ = 1, a source Λ = 5 at (-1.5, 0, 0) and an equal sink at (1.5, 0, 0): a closed body."},
    {"sphere_over_ground.json", "Sphere over the ground",
     "A sphere close to a symmetry wall. Its image on the other side speeds the flow up in the gap,\n"
     "so the pressure is lowest underneath."},
    {"two_spheres.json", "Two spheres side by side",
     "Two doublets across the stream. The flow is fastest between them. Each one disturbs the other,\n"
     "so the bodies are only nearly spheres."},
    {"source_and_sink.json", "Source and sink", "A source Λ = 4π and an equal sink, without a stream."},
    {"vortex_ring.json", "Vortex ring",
     "A ring of radius 1 and Γ = 5 that blows against a stream V∞ = 1. At its centre the flow is Γ/2R = 2.5, faster\n"
     "than the stream, so fluid goes round and round with the ring, as in a smoke ring. View → Body surfaces shows it."},
    {"vortex_ring_ground.json", "Vortex ring over the ground",
     "A ring blowing down on a wall, without a stream. The flow spreads out along the wall."},
    {"swirling_flow.json", "Swirling flow",
     "A vortex line Γ = 6 along a stream V∞ = 1. Each streamline is a corkscrew with a pitch of 4π²r²V∞/Γ."},
    {"wing_rectangular.json", "Wing: rectangular",
     "A flat wing of aspect ratio 5 at α = 6°. The pressure difference drives air round the tips, which\n"
     "leaves two trailing vortices, lowers the lift and causes induced drag."},
    {"wing_tip_dye.json", "Wing: dye at the tips",
     "Dye released just ahead of both tips. The flow round the tips, from the high pressure below the wing to the\n"
     "low pressure above it, winds it up behind the wing."},
    {"wing_swept.json", "Wing: swept and tapered",
     "28° sweep, 5° dihedral, a NACA 24xx mean line and 3° of washout (tips turned nose down)."},
    {"wing_delta.json", "Wing: delta",
     "A slender triangle at α = 8°. On a real delta wing the flow leaves the sharp leading edges and rolls\n"
     "up into vortices that add lift; potential flow does not show them."},
    {"wing_elliptical.json", "Wing: elliptical",
     "The planform with the least induced drag: its span efficiency is 1 and C_Di = C_L²/(π AR)."},
    {"wing_and_tail.json", "Wing and tail",
     "The tail at 0° sits in the downwash of the wing, so the stream meets it from above and pushes it down."},
    {"wing_ground_effect.json", "Wing in ground effect",
     "A wing 0.6 chords above a wall. Its image pushes the tip vortices apart: more lift for less drag.\n"
     "Drag the wall's z₀ down to see the effect fade."},
    {"wing_formation.json", "Two wings in formation",
     "The rear wing flies in the upwash beside the other's tip vortex and needs less thrust, as birds in a V."},
    {"body_ellipsoid.json", "Body: ellipsoid",
     "An ellipsoid at 15° to the stream, solved with source panels. The flow stops below its nose and above its tail,\n"
     "so nothing lifts it or holds it back, but the pressures there turn it broadside on."},
    {"body_fuselage.json", "Body: fuselage",
     "A fuselage at 6° to the stream. The flow speeds up where the nose turns into the straight middle, and slows down\n"
     "towards the end of the tail. Without a wing or a tailplane the stream turns its nose up further."},
    {"body_dome.json", "Body: dome on the ground",
     "The upper half of a sphere on a wall. With its image it is a whole sphere, so the flow is 1.5 V∞ over the top."},
    {"body_and_wing.json", "Body beside a wing",
     "A tank below a wing, as an aircraft carries them. The flow speeds up in the gap, which costs the wing some lift."},
};

constexpr std::array<std::pair<SliceAxis, const char*>, 3> k_sliceAxes = {{{SliceAxis::X, "x"}, {SliceAxis::Y, "y"}, {SliceAxis::Z, "z"}}};
constexpr std::array<std::pair<SliceQuantity, const char*>, 3> k_sliceQuantities = {
    {{SliceQuantity::Speed, "speed"}, {SliceQuantity::Pressure, "cp"}, {SliceQuantity::Disturbance, "disturbance"}}};

constexpr std::array<std::pair<BodyShape, const char*>, 2> k_bodyShapes = {{{BodyShape::Ellipsoid, "ellipsoid"}, {BodyShape::Fuselage, "fuselage"}}};

// The name of `value` in one of the tables above.
template <typename Value, std::size_t N>
std::string nameOf(const std::array<std::pair<Value, const char*>, N>& names, Value value) {
    return std::ranges::find(names, value, [](const auto& entry) { return entry.first; })->second;
}

// The value named by j[key], or `otherwise` without that key. Throws for a name that is not in the table.
template <typename Value, std::size_t N>
Value valueNamed(const std::array<std::pair<Value, const char*>, N>& names, const json& j, const char* key, Value otherwise) {
    if (!j.contains(key)) return otherwise;
    const std::string name = j.at(key).get<std::string>();
    const auto known = std::ranges::find(names, name, [](const auto& entry) { return std::string(entry.second); });
    if (known == names.end()) throw std::runtime_error(std::string("unknown ") + key + " \"" + name + "\"");
    return known->first;
}

json directionToJson(json j, Direction d) {
    j["azimuth_deg"] = d.azimuth * k_degrees;
    j["elevation_deg"] = d.elevation * k_degrees;
    return j;
}

json elementToJson(const SceneElement& element) {
    if (const auto* e = std::get_if<UniformFlow>(&element)) {
        return directionToJson({{"type", "uniform"}, {"speed", e->speed}}, e->direction);
    }
    if (const auto* e = std::get_if<PointSource>(&element)) {
        return {{"type", "source"}, {"strength", e->strength}, {"x", e->position.x}, {"y", e->position.y}, {"z", e->position.z}};
    }
    if (const auto* e = std::get_if<PointDoublet>(&element)) {
        return directionToJson({{"type", "doublet"}, {"strength", e->strength}, {"x", e->position.x}, {"y", e->position.y}, {"z", e->position.z}},
                               e->axis);
    }
    if (const auto* e = std::get_if<VortexLine>(&element)) {
        return directionToJson(
            {{"type", "vortex_line"}, {"circulation", e->circulation}, {"x", e->position.x}, {"y", e->position.y}, {"z", e->position.z}}, e->axis);
    }
    if (const auto* e = std::get_if<VortexRing>(&element)) {
        return directionToJson({{"type", "vortex_ring"},
                                {"circulation", e->circulation},
                                {"radius", e->radius},
                                {"x", e->position.x},
                                {"y", e->position.y},
                                {"z", e->position.z}},
                               e->axis);
    }
    if (const auto* e = std::get_if<Wing>(&element)) {
        return {{"type", "wing"},
                {"x", e->position.x},
                {"y", e->position.y},
                {"z", e->position.z},
                {"planform", e->planform == Planform::Elliptical ? "elliptical" : "tapered"},
                {"span", e->span},
                {"root_chord", e->rootChord},
                {"tip_chord", e->tipChord},
                {"sweep_deg", e->sweep * k_degrees},
                {"dihedral_deg", e->dihedral * k_degrees},
                {"incidence_deg", e->incidence * k_degrees},
                {"twist_deg", e->twist * k_degrees},
                {"bank_deg", e->bank * k_degrees},
                {"heading_deg", e->heading * k_degrees},
                {"naca_camber", e->nacaCamber},
                {"naca_position", e->nacaPosition},
                {"chord_panels", e->chordPanels},
                {"span_panels", e->spanPanels}};
    }
    if (const auto* e = std::get_if<Body>(&element)) {
        return {{"type", "body"},
                {"shape", nameOf(k_bodyShapes, e->shape)},
                {"x", e->position.x},
                {"y", e->position.y},
                {"z", e->position.z},
                {"length", e->length},
                {"width", e->width},
                {"height", e->height},
                {"incidence_deg", e->incidence * k_degrees},
                {"bank_deg", e->bank * k_degrees},
                {"heading_deg", e->heading * k_degrees},
                {"nose_share", e->noseShare},
                {"tail_share", e->tailShare},
                {"length_panels", e->lengthPanels},
                {"round_panels", e->roundPanels}};
    }
    const auto& e = std::get<SymmetryPlane>(element);
    return directionToJson({{"type", "wall"}, {"x", e.point.x}, {"y", e.point.y}, {"z", e.point.z}}, e.normal);
}

// Throws json exceptions (missing keys, wrong types) or std::runtime_error for an unknown type.
SceneElement elementFromJson(const json& j) {
    const std::string type = j.at("type").get<std::string>();
    const auto num = [&j](const char* key) { return j.at(key).get<double>(); };
    const auto point = [&num] { return Vec3{num("x"), num("y"), num("z")}; };
    const auto direction = [&num] { return Direction{num("azimuth_deg") / k_degrees, num("elevation_deg") / k_degrees}; };
    const auto angle = [&j](const char* key, double otherwise) { return j.contains(key) ? j.at(key).get<double>() / k_degrees : otherwise; };
    if (type == "uniform") return UniformFlow{.speed = num("speed"), .direction = direction()};
    if (type == "source") return PointSource{.strength = num("strength"), .position = point()};
    if (type == "doublet") return PointDoublet{.strength = num("strength"), .position = point(), .axis = direction()};
    if (type == "wall") return SymmetryPlane{.point = point(), .normal = direction()};
    if (type == "vortex_line") return VortexLine{.circulation = num("circulation"), .position = point(), .axis = direction()};
    if (type == "vortex_ring") {
        return VortexRing{.circulation = num("circulation"), .position = point(), .axis = direction(), .radius = num("radius")};
    }
    if (type == "wing") {
        Wing w{.position = point(), .span = num("span"), .rootChord = num("root_chord")};
        const std::string planform = j.value("planform", std::string("tapered"));
        if (planform == "elliptical") w.planform = Planform::Elliptical;
        else if (planform != "tapered") throw std::runtime_error("unknown planform \"" + planform + "\"");
        w.tipChord = j.value("tip_chord", w.rootChord);
        w.sweep = angle("sweep_deg", w.sweep);
        w.dihedral = angle("dihedral_deg", w.dihedral);
        w.incidence = angle("incidence_deg", w.incidence);
        w.twist = angle("twist_deg", w.twist);
        w.bank = angle("bank_deg", w.bank);
        w.heading = angle("heading_deg", w.heading);
        w.nacaCamber = j.value("naca_camber", w.nacaCamber);
        w.nacaPosition = j.value("naca_position", w.nacaPosition);
        w.chordPanels = j.value("chord_panels", w.chordPanels);
        w.spanPanels = j.value("span_panels", w.spanPanels);
        return w;
    }
    if (type == "body") {
        Body b{.position = point(), .length = num("length"), .width = num("width"), .height = num("height")};
        b.incidence = angle("incidence_deg", b.incidence);
        b.bank = angle("bank_deg", b.bank);
        b.heading = angle("heading_deg", b.heading);
        b.shape = valueNamed(k_bodyShapes, j, "shape", b.shape);
        b.noseShare = j.value("nose_share", b.noseShare);
        b.tailShare = j.value("tail_share", b.tailShare);
        b.lengthPanels = j.value("length_panels", b.lengthPanels);
        b.roundPanels = j.value("round_panels", b.roundPanels);
        return b;
    }
    throw std::runtime_error("unknown element type \"" + type + "\"");
}

json rakeToJson(const DyeRake& r) {
    return {{"x1", r.start.x}, {"y1", r.start.y}, {"z1", r.start.z}, {"x2", r.end.x}, {"y2", r.end.y}, {"z2", r.end.z}, {"emitters", r.emitters}};
}

DyeRake rakeFromJson(const json& j) {
    const auto num = [&j](const char* key) { return j.at(key).get<double>(); };
    return {.start = {num("x1"), num("y1"), num("z1")}, .end = {num("x2"), num("y2"), num("z2")}, .emitters = j.value("emitters", DyeRake{}.emitters)};
}

json viewToJson(const ViewSettings& v) {
    return {{"x_min", v.box.min.x},
            {"x_max", v.box.max.x},
            {"y_min", v.box.min.y},
            {"y_max", v.box.max.y},
            {"z_min", v.box.min.z},
            {"z_max", v.box.max.z},
            {"camera",
             {{"x", v.camera.target.x},
              {"y", v.camera.target.y},
              {"z", v.camera.target.z},
              {"azimuth_deg", v.camera.azimuth * k_degrees},
              {"elevation_deg", v.camera.elevation * k_degrees},
              {"distance", v.camera.distance},
              {"orthographic", v.camera.orthographic}}},
            {"streamline_seeds", nameOf(k_seedPatterns, v.seeds)},
            {"streamline_density", v.density},
            {"sheet_offset", v.sheetOffset},
            {"streamlines", v.showStreamlines},
            {"arrows", v.showArrows},
            {"bodies", v.showBodies},
            {"particles", v.showParticles},
            {"stagnation_points", v.showStagnationPoints},
            {"wings", v.showWings},
            {"wakes", v.showWakes},
            {"slice",
             {{"show", v.slice.show},
              {"axis", nameOf(k_sliceAxes, v.slice.axis)},
              {"position", v.slice.position},
              {"quantity", nameOf(k_sliceQuantities, v.slice.quantity)}}},
            {"show_images", v.showImages},
            {"axes", v.showAxes}};
}

// Missing keys keep their defaults. Without a camera, the view is framed when it is first drawn, so a
// hand-written file needs none.
ViewSettings viewFromJson(const json& j) {
    ViewSettings v;
    v.box.min = {j.value("x_min", v.box.min.x), j.value("y_min", v.box.min.y), j.value("z_min", v.box.min.z)};
    v.box.max = {j.value("x_max", v.box.max.x), j.value("y_max", v.box.max.y), j.value("z_max", v.box.max.z)};
    if (j.contains("camera")) {
        const json& c = j.at("camera");
        v.camera.target = {c.value("x", 0.0), c.value("y", 0.0), c.value("z", 0.0)};
        v.camera.azimuth = c.value("azimuth_deg", v.camera.azimuth * k_degrees) / k_degrees;
        v.camera.elevation = c.value("elevation_deg", v.camera.elevation * k_degrees) / k_degrees;
        v.camera.distance = c.value("distance", v.camera.distance);
        v.camera.orthographic = c.value("orthographic", v.camera.orthographic);
    } else {
        v.camera.frame(v.box, 1.4);
    }
    v.seeds = valueNamed(k_seedPatterns, j, "streamline_seeds", v.seeds);
    if (j.contains("slice")) {
        const json& s = j.at("slice");
        v.slice.show = s.value("show", true);
        v.slice.axis = valueNamed(k_sliceAxes, s, "axis", v.slice.axis);
        v.slice.position = s.value("position", v.slice.position);
        v.slice.quantity = valueNamed(k_sliceQuantities, s, "quantity", v.slice.quantity);
    }
    v.density = j.value("streamline_density", v.density);
    v.sheetOffset = j.value("sheet_offset", v.sheetOffset);
    v.showStreamlines = j.value("streamlines", v.showStreamlines);
    v.showArrows = j.value("arrows", v.showArrows);
    v.showBodies = j.value("bodies", v.showBodies);
    v.showParticles = j.value("particles", v.showParticles);
    v.showStagnationPoints = j.value("stagnation_points", v.showStagnationPoints);
    v.showWings = j.value("wings", v.showWings);
    v.showWakes = j.value("wakes", v.showWakes);
    v.showImages = j.value("show_images", v.showImages);
    v.showAxes = j.value("axes", v.showAxes);
    return v;
}

void checkView(const ViewSettings& v) {
    const Vec3 size = v.box.size();
    if (!isFinite(v.box.min) || !isFinite(v.box.max) || !(size.x > 0.0 && size.y > 0.0 && size.z > 0.0)) {
        throw std::runtime_error("the limits must be finite, each minimum below its maximum");
    }
    const Camera& c = v.camera;
    if (!isFinite(c.target) || !std::isfinite(c.azimuth) || !(std::abs(c.elevation) <= 1.6) || !(c.distance > 0.0) ||
        !std::isfinite(c.distance)) {
        throw std::runtime_error("the camera's distance must be positive and its elevation between -90 and 90 degrees");
    }
    if (v.density < 1 || v.density > k_maxDensity || !std::isfinite(v.sheetOffset)) {
        throw std::runtime_error("streamline_density must be from 1 to " + std::to_string(k_maxDensity) + " and sheet_offset finite");
    }
    if (!std::isfinite(v.slice.position)) throw std::runtime_error("the slice's position must be finite");
}

std::optional<std::string> readFile(const std::filesystem::path& path) {
    std::ifstream file(path, std::ios::binary);
    if (!file) return std::nullopt;
    std::ostringstream text;
    text << file.rdbuf();
    return text.str();
}

} // namespace
} // namespace flow3d

using nlohmann::json;

std::string scene3dToJson(const flow3d::Scene& scene) {
    json elements = json::array();
    for (const flow3d::SceneElement& e : scene.elements) elements.push_back(flow3d::elementToJson(e));
    json doc = {{"format", flow3d::k_format3d}, {"version", flow3d::k_version}, {"elements", elements}, {"view", flow3d::viewToJson(scene.view)}};
    if (!scene.rakes.empty()) {
        json rakes = json::array();
        for (const flow3d::DyeRake& r : scene.rakes) rakes.push_back(flow3d::rakeToJson(r));
        doc["dye_rakes"] = rakes;
    }
    return doc.dump(2);
}

Scene3DLoadResult scene3dFromJson(std::string_view text) {
    const json doc = json::parse(text, nullptr, false);
    if (doc.is_discarded() || !doc.is_object()) return {.scene = std::nullopt, .error = "The file is not valid JSON."};
    try {
        if (doc.value("format", std::string{}) != flow3d::k_format3d) {
            return {.scene = std::nullopt,
                    .error = "The file is not a 3D Potential Flow Lab scene (missing \"format\": \"pfl-scene-3d\")."};
        }
        if (const int version = doc.value("version", 0); version != flow3d::k_version) {
            return {.scene = std::nullopt, .error = "Unsupported scene version " + std::to_string(version) + " (this program reads version " +
                                                    std::to_string(flow3d::k_version) + ")."};
        }
        flow3d::Scene scene;
        const json& elements = doc.at("elements");
        if (!elements.is_array()) throw std::runtime_error("\"elements\" must be an array");
        for (std::size_t i = 0; i < elements.size(); ++i) {
            const std::string where = "element #" + std::to_string(i + 1) + ": ";
            try {
                scene.elements.push_back(flow3d::elementFromJson(elements[i]));
            } catch (const std::exception& e) {
                throw std::runtime_error(where + e.what());
            }
            if (const auto error = flow3d::elementError(scene.elements.back())) throw std::runtime_error(where + *error);
        }
        if (doc.contains("dye_rakes")) {
            const json& rakes = doc.at("dye_rakes");
            if (!rakes.is_array()) throw std::runtime_error("\"dye_rakes\" must be an array");
            for (std::size_t i = 0; i < rakes.size(); ++i) {
                const std::string where = "dye rake #" + std::to_string(i + 1) + ": ";
                try {
                    scene.rakes.push_back(flow3d::rakeFromJson(rakes[i]));
                } catch (const std::exception& e) {
                    throw std::runtime_error(where + e.what());
                }
                if (const auto error = flow3d::dyeRakeError(scene.rakes.back())) throw std::runtime_error(where + *error);
            }
        }
        scene.view = flow3d::viewFromJson(doc.contains("view") ? doc.at("view") : json::object());
        try {
            flow3d::checkView(scene.view);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("view: ") + e.what());
        }
        return {.scene = std::move(scene), .error = {}};
    } catch (const std::exception& e) {
        return {.scene = std::nullopt, .error = std::string("The scene could not be read: ") + e.what()};
    }
}

bool saveScene3dFile(const flow3d::Scene& scene, const std::filesystem::path& path, std::string& error) {
    return writeTextFile(path, scene3dToJson(scene) + '\n', error);
}

Scene3DLoadResult loadScene3dFile(const std::filesystem::path& path) {
    const std::optional<std::string> text = flow3d::readFile(path);
    if (!text) return {.scene = std::nullopt, .error = "Could not open the file."};
    return scene3dFromJson(*text);
}

SceneFileKind sceneFileKind(const std::filesystem::path& path) {
    const std::optional<std::string> text = flow3d::readFile(path);
    if (!text) return SceneFileKind::Unknown;
    const json doc = json::parse(*text, nullptr, false);
    if (doc.is_discarded() || !doc.is_object() || !doc.contains("format") || !doc["format"].is_string()) return SceneFileKind::Unknown;
    const std::string format = doc["format"].get<std::string>();
    if (format == flow3d::k_format2d) return SceneFileKind::Flow2D;
    if (format == flow3d::k_format3d) return SceneFileKind::Flow3D;
    return SceneFileKind::Unknown;
}

std::span<const Example3D> examples3d() { return flow3d::k_examples; }

Scene3DLoadResult loadExample3d(const Example3D& example) {
    const auto text = examples::findText(std::string("examples/3d/") + example.file);
    if (!text) return {.scene = std::nullopt, .error = std::string("Example ") + example.file + " is not built in."};
    return scene3dFromJson(*text);
}

} // namespace pfl
