#include "io/verification_checks3d.hpp"

#include "core3d/parameters.hpp"
#include "io/scene3d_io.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <format>
#include <limits>
#include <numbers>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace pfl::flow3d {
namespace {

constexpr double deg = std::numbers::pi / 180.0;

// Every kind of element, a rake, and view settings that differ from the defaults.
Scene everythingScene() {
    Scene scene;
    scene.elements = {UniformFlow{1.3, {12.0 * deg, 3.0 * deg}},
                      PointSource{2.5, {-1.5, 0.6, 0.4}},
                      PointDoublet{0.7, {1.5, 1.4, 0.3}, {35.0 * deg, -20.0 * deg}},
                      VortexLine{-1.3, {0.7, -1.9, 1.1}, {8.0 * deg, 0.0}},
                      VortexRing{.circulation = 1.1, .position = {2.6, -0.8, 1.2}, .axis = {15.0 * deg, 50.0 * deg}, .radius = 0.45},
                      Wing{.position = {-0.3, 0.1, 0.2}, .span = 3.1, .rootChord = 1.1, .tipChord = 0.7, .sweep = 17.0 * deg, .dihedral = 4.0 * deg, .incidence = 6.0 * deg,
                           .twist = -2.0 * deg, .bank = 9.0 * deg, .heading = 11.0 * deg, .nacaCamber = 2, .nacaPosition = 3, .chordPanels = 4, .spanPanels = 12},
                      Body{.position = {-0.4, 0.9, 1.6}, .length = 1.7, .width = 0.6, .height = 0.5, .incidence = 7.0 * deg, .bank = 14.0 * deg, .heading = -9.0 * deg,
                           .lengthPanels = 10, .roundPanels = 12, .shape = BodyShape::Fuselage, .noseShare = 0.25, .tailShare = 0.35},
                      SymmetryPlane{{0.0, 0.0, -1.7}, {0.0, 90.0 * deg}}};
    scene.rakes = {{.start = {-3.0, 0.0, -0.5}, .end = {-3.0, 0.2, 1.0}, .emitters = 7}};
    scene.view.seeds = SeedPattern::HorizontalSheet;
    scene.view.density = 11;
    scene.view.sheetOffset = 0.15;
    scene.view.showParticles = false;
    scene.view.slice = {.show = true, .axis = SliceAxis::X, .position = 1.25, .quantity = SliceQuantity::Disturbance};
    return scene;
}

// Largest relative difference between the parameters of two element lists; infinite if the kinds differ.
double elementDifference(const Scene& a, const Scene& b) {
    double worst = 0.0;
    for (std::size_t i = 0; i < a.elements.size(); ++i) {
        const ElementKind kind = kindOf(a.elements[i]);
        if (kind != kindOf(b.elements[i])) return std::numeric_limits<double>::infinity();
        for (const ElementParameter& parameter : elementParameters(kind)) {
            const double x = parameter.get(a.elements[i]);
            worst = std::max(worst, std::abs(x - parameter.get(b.elements[i])) / std::max(std::abs(x), 1.0));
        }
    }
    return worst;
}

VerificationResult unable(std::string why) { return {.error = std::numeric_limits<double>::infinity(), .note = std::move(why)}; }

VerificationResult saveAndReopen() {
    const Scene saved = everythingScene();
    std::error_code ec;
    const std::filesystem::path folder = std::filesystem::temp_directory_path(ec);
    if (ec) return unable("No temporary folder to save in: " + ec.message());
    const auto tick = std::chrono::steady_clock::now().time_since_epoch().count();
    const std::filesystem::path path = folder / std::format("potential_flow_lab_check3d_{}.json", tick);
    std::string error;
    if (!saveScene3dFile(saved, path, error)) return unable("Could not save: " + error);
    const Scene3DLoadResult loaded = loadScene3dFile(path);
    std::filesystem::remove(path, ec);
    if (!loaded.scene) return unable("Could not reopen: " + loaded.error);
    const Scene& reopened = *loaded.scene;
    if (reopened.elements.size() != saved.elements.size()) {
        return unable(std::format("{} elements came back, expected {}.", reopened.elements.size(), saved.elements.size()));
    }

    // The velocity across the region, which depends on everything about the elements.
    const FlowModel before = buildFlowModel(saved);
    const FlowModel after = buildFlowModel(reopened);
    const Box3& box = saved.view.box;
    double flow = 0.0;
    int samples = 0;
    constexpr int n = 12;
    for (int i = 0; i < n * n * n; ++i) {
        const auto at = [n](int k, double low, double high) { return std::lerp(low, high, (k + 0.5) / n); };
        const Vec3 p{at(i % n, box.min.x, box.max.x), at(i / n % n, box.min.y, box.max.y), at(i / (n * n), box.min.z, box.max.z)};
        if (!before.field.inDomain(p)) continue;
        const Vec3 v = before.field.velocity(p);
        flow = std::max(flow, length(after.field.velocity(p) - v) / length(v));
        ++samples;
    }
    const double elements = elementDifference(saved, reopened);
    const ViewSettings& a = saved.view;
    const ViewSettings& b = reopened.view;
    const bool view = a.box == b.box && a.seeds == b.seeds && a.density == b.density && a.sheetOffset == b.sheetOffset && a.showParticles == b.showParticles && a.slice == b.slice;
    const bool rakes = saved.rakes == reopened.rakes;

    VerificationResult r;
    r.error = view && rakes ? std::max(elements, flow) : std::numeric_limits<double>::infinity();
    r.tolerance = 1e-9;
    r.passed = std::isfinite(r.error) && r.error <= r.tolerance;
    r.errorLabel = "max relative change of any parameter, and of the velocity on a grid across the region";
    r.samples = samples;
    const auto shown = [](double x) { return x == 0.0 ? std::string("0") : std::format("{:.1e}", x); };
    r.comparisons = {{"Elements reopened", std::to_string(reopened.elements.size()), std::format("{}, one of each kind", k_elementKinds.size())},
                     {"Largest change of a parameter", shown(elements), "0"},
                     {"Largest change of the velocity", shown(flow), "0"},
                     {"Dye rakes", rakes ? "the same" : "different", "the same"},
                     {"View settings and slice", view ? "the same" : "different", "the same"}};
    r.note = "Written to a temporary file and read back. Angles are stored in degrees, so they may come back a rounding error away.";
    return r;
}

constexpr VerificationCheck k_saveAndReopen{
    "Saving and reopening", "Save a scene and reopen it",
    "A saved scene must come back complete: every element with its parameters, the dye rakes and the view, and with them the same flow.",
    "Save a scene with every kind of element to a file, reopen it, and compare everything, then the velocity across the region.",
    everythingScene, saveAndReopen};

} // namespace

std::span<const VerificationCheck> allVerificationChecks() {
    static const std::vector<VerificationCheck> checks = [] {
        const std::span<const VerificationCheck> core = verificationChecks();
        std::vector<VerificationCheck> all(core.begin(), core.end());
        all.push_back(k_saveAndReopen);
        return all;
    }();
    return checks;
}

} // namespace pfl::flow3d
