#define IMGUI_DEFINE_MATH_OPERATORS
#include "ui/panels3d.hpp"

#include "io/scene3d_io.hpp"
#include "ui/style.hpp"
#include "ui/viewport3d.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <format>
#include <numbers>

namespace pfl::flow3d {
namespace {

constexpr double k_degrees = 180.0 / std::numbers::pi;
constexpr double k_largest = 1e6;       // of any parameter, so nothing overflows
constexpr double k_smallestSide = 1e-3; // of the region shown
constexpr ImVec4 k_warningText{1.0f, 0.8f, 0.35f, 1.0f};
constexpr ImGuiWindowFlags k_fixedPanel = ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
                                          ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoSavedSettings |
                                          ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoBringToFrontOnFocus;

// A number to drag, or to type after a double-click.
bool dragNumber(const char* label, double& value, double speed, const char* help, double low = -k_largest, double high = k_largest) {
    ImGui::SetNextItemWidth(130.0f * uiScale());
    const bool changed = ImGui::DragScalar(label, ImGuiDataType_Double, &value, static_cast<float>(speed), &low, &high, "%.4g",
                                           ImGuiSliderFlags_AlwaysClamp);
    ImGui::SetItemTooltip("%s\nDrag to change it (Alt: finer, Shift: faster); double-click to type.", help);
    return changed && std::isfinite(value);
}

bool dragDegrees(const char* label, double& radians, double low, double high, const char* help) {
    double degrees = radians * k_degrees;
    if (!dragNumber(label, degrees, 0.5, help, low, high)) return false;
    radians = degrees / k_degrees;
    return true;
}

bool dragDirection(Direction& direction, const char* what) {
    bool changed = dragDegrees("Azimuth [°]", direction.azimuth, -360.0, 360.0,
                               std::format("Direction of the {} seen from above, counter-clockwise from +x", what).c_str());
    changed |= dragDegrees("Elevation [°]", direction.elevation, -90.0, 90.0,
                           std::format("Angle of the {} above the horizontal: 90° is straight up", what).c_str());
    return changed;
}

bool dragPoint(Vec3& p, double speed, const char* what) {
    bool changed = dragNumber("x₀", p.x, speed, std::format("x coordinate of the {}", what).c_str());
    changed |= dragNumber("y₀", p.y, speed, std::format("y coordinate of the {}", what).c_str());
    changed |= dragNumber("z₀", p.z, speed, std::format("z coordinate of the {} (z is up)", what).c_str());
    return changed;
}

void note(const std::string& text) {
    ImGui::PushTextWrapPos(0.0f);
    ImGui::TextDisabled("%s", text.c_str());
    ImGui::PopTextWrapPos();
}

bool drawFields(SceneElement& element, const FlowModel& model, double moveSpeed) {
    const double stream = model.freeStreamSpeed;
    if (auto* uniform = std::get_if<UniformFlow>(&element)) {
        bool changed = dragNumber("Speed V∞", uniform->speed, 0.01, "Free-stream speed", 0.0);
        changed |= dragDirection(uniform->direction, "stream");
        return changed;
    }
    if (auto* source = std::get_if<PointSource>(&element)) {
        bool changed = dragNumber("Strength Λ", source->strength, 0.05, "Volume flow rate: > 0 source, < 0 sink");
        changed |= dragPoint(source->position, moveSpeed, "source");
        std::string text = "V_r = Λ / 4πr².";
        if (stream > 0.0 && source->strength > 0.0) {
            text += std::format(" Alone in this stream: a half-body with its nose √(Λ/4πV∞) = {:.4g} ahead and a final radius of {:.4g}.",
                                std::sqrt(source->strength / (4.0 * std::numbers::pi * stream)),
                                std::sqrt(source->strength / (std::numbers::pi * stream)));
        }
        note(text);
        return changed;
    }
    if (auto* doublet = std::get_if<PointDoublet>(&element)) {
        bool changed = dragNumber("Strength μ", doublet->strength, 0.05, "φ = μ cos θ / 4πr², θ measured from the axis");
        const Vec3 along = normalized(model.field.freeStream);
        if (stream > 0.0) {
            double radius = sphereRadius(doublet->strength, stream);
            if (dragNumber("Sphere radius R", radius, 0.01, "Sets μ = 2πV∞R³, which makes a sphere of this radius in the stream", 0.0, 1e3)) {
                doublet->strength = sphereDoubletStrength(radius, stream);
                changed = true;
            }
        }
        changed |= dragPoint(doublet->position, moveSpeed, "doublet");
        changed |= dragDirection(doublet->axis, "axis");
        if (stream > 0.0 && dot(along, doublet->axis.unit()) < 1.0 - 1e-9) {
            if (ImGui::Button("Turn the axis along the stream")) {
                doublet->axis = Direction::of(along);
                changed = true;
            }
            note("The body is a sphere only when the axis is along the stream.");
        } else if (!(stream > 0.0)) {
            note("With a uniform flow along its axis, a doublet makes a sphere.");
        }
        return changed;
    }
    auto& wall = std::get<SymmetryPlane>(element);
    bool changed = dragPoint(wall.point, moveSpeed, "point on the wall");
    changed |= dragDirection(wall.normal, "wall's normal");
    if (ImGui::Button("Swap sides")) {
        wall.normal = Direction::of(-wall.normal.unit());
        changed = true;
    }
    ImGui::SetItemTooltip("Turn the normal round: the fluid moves to the other side of the wall.");
    note("The fluid is on the side the normal points to. Sources and doublets are mirrored behind the wall, and the "
         "uniform flow keeps only its part along it.");
    return changed;
}

void drawBodies(std::span<const BodySurface> bodies, const FlowModel& model) {
    ImGui::SeparatorText("Bodies");
    if (bodies.empty()) {
        note(model.freeStreamSpeed > 0.0 ? "None: no dividing stream surface was found in the region shown."
                                         : "Bodies need a uniform flow.");
        return;
    }
    // A lone doublet along the stream is a sphere, with an exact answer to compare with.
    const bool sphere = bodies.size() == 1 && bodies[0].closed && model.field.sources.empty() && model.field.doublets.size() == 1 &&
                        dot(model.field.doublets[0].axis.unit(), normalized(model.field.freeStream)) > 1.0 - 1e-9;
    if (!ImGui::BeginTable("##bodies", 3, ImGuiTableFlags_SizingStretchProp | ImGuiTableFlags_RowBg)) return;
    ImGui::TableSetupColumn("Body");
    ImGui::TableSetupColumn("max |V|/V∞");
    ImGui::TableSetupColumn("min Cp");
    ImGui::TableHeadersRow();
    const auto row = [](const std::string& name, double ratio) {
        ImGui::TableNextRow();
        ImGui::TableNextColumn();
        ImGui::TextUnformatted(name.c_str());
        ImGui::TableNextColumn();
        ImGui::Text("%.4f", ratio);
        ImGui::TableNextColumn();
        ImGui::Text("%.4f", 1.0 - ratio * ratio);
    };
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        row(std::format("{} ({})", i + 1, bodies[i].closed ? "closed" : "open"), bodies[i].maxSpeed / model.freeStreamSpeed);
    }
    if (sphere) row("exact sphere", 1.5);
    ImGui::EndTable();
}

void drawViewMenu(Scene& scene, const MenuState& state, MenuActions& actions) {
    if (!ImGui::BeginMenu("View")) return;
    ViewSettings& view = scene.view;
    bool changed = false;
    if (ImGui::MenuItem("Three-quarter view")) setStandardView(view, StandardView::Perspective, state.aspect);
    if (ImGui::MenuItem("Front (x, z)")) setStandardView(view, StandardView::Front, state.aspect);
    if (ImGui::MenuItem("Side (y, z)")) setStandardView(view, StandardView::Side, state.aspect);
    if (ImGui::MenuItem("Top (x, y)")) setStandardView(view, StandardView::Top, state.aspect);
    ImGui::Separator();

    if (ImGui::BeginMenu("Region shown")) {
        const auto limits = [&](const char* name, double& low, double& high) {
            ImGui::PushID(name);
            ImGui::AlignTextToFramePadding();
            ImGui::TextUnformatted(name);
            ImGui::SameLine();
            changed |= dragNumber("to", low, 0.05, "Where the region starts", -k_largest, high - k_smallestSide);
            ImGui::SameLine();
            changed |= dragNumber("##high", high, 0.05, "Where it ends", low + k_smallestSide, k_largest);
            ImGui::PopID();
        };
        limits("x", view.box.min.x, view.box.max.x);
        limits("y", view.box.min.y, view.box.max.y);
        limits("z", view.box.min.z, view.box.max.z);
        if (ImGui::Button("Default region")) {
            view.box = ViewSettings{}.box;
            view.camera.frame(view.box, state.aspect);
            changed = true;
        }
        ImGui::EndMenu();
    }
    ImGui::Separator();

    changed |= ImGui::Checkbox("Streamlines", &view.showStreamlines);
    ImGui::BeginDisabled(!view.showStreamlines);
    ImGui::SetNextItemWidth(180.0f * uiScale());
    changed |= ImGui::SliderInt("Density", &view.density, 1, 25, "%d", ImGuiSliderFlags_AlwaysClamp);
    ImGui::SetItemTooltip("Streamlines across the region.");
    int seeds = static_cast<int>(view.seeds);
    ImGui::SetNextItemWidth(180.0f * uiScale());
    if (ImGui::Combo("Start on", &seeds, "A grid across the stream\0One horizontal row\0One vertical row\0")) {
        view.seeds = static_cast<SeedPattern>(seeds);
        changed = true;
    }
    ImGui::SetItemTooltip("Where the streamlines of a uniform flow start. One row makes a single sheet, which is\n"
                          "easier to read. Flows without a uniform flow start at their sources and doublets.");
    ImGui::BeginDisabled(view.seeds == SeedPattern::Grid);
    changed |= dragNumber("Row offset", view.sheetOffset, 0.02, "Moves the row away from the middle of the region");
    ImGui::EndDisabled();
    changed |= ImGui::Checkbox("Direction arrows", &view.showArrows);
    ImGui::EndDisabled();
    ImGui::Separator();
    changed |= ImGui::Checkbox("Body surfaces, coloured by Cp", &view.showBodies);
    ImGui::SetItemTooltip("The stream surface that divides the oncoming stream from the flow inside the body,\n"
                          "traced from the stagnation point on its nose. Cp = 1 - |V|²/V∞².");
    changed |= ImGui::Checkbox("Stagnation points", &view.showStagnationPoints);
    changed |= ImGui::Checkbox("Tracer particles", &view.showParticles);
    changed |= ImGui::Checkbox("Wall images", &view.showImages);
    changed |= ImGui::Checkbox("Box and axes", &view.showAxes);
    if (changed) actions.viewChanged = true;
    ImGui::EndMenu();
}

} // namespace

MenuActions drawMenuBar(Scene& scene, const MenuState& state) {
    MenuActions actions;
    constexpr ImGuiInputFlags route = ImGuiInputFlags_RouteGlobal;
    if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiKey_N, route)) actions.newScene = true;
    if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiKey_O, route)) actions.open = true;
    if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiKey_S, route)) actions.save = true;
    if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_S, route)) actions.saveAs = true;
    if (ImGui::Shortcut(ImGuiKey_F1, route)) actions.helpGuide = true;
    if (state.canReloadShaders && ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiKey_R, route)) actions.reloadShaders = true;
    // Not while a dialog or menu is open; a text field being edited takes Ctrl+Z for itself.
    if (!ImGui::IsPopupOpen("", ImGuiPopupFlags_AnyPopupId)) {
        if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiKey_Z, route)) actions.undo = true;
        if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiKey_Y, route) || ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_Z, route)) {
            actions.redo = true;
        }
    }

    if (!ImGui::BeginMainMenuBar()) return actions;
    if (ImGui::BeginMenu("File")) {
        if (ImGui::MenuItem("New", "Ctrl+N")) actions.newScene = true;
        if (ImGui::MenuItem("Open...", "Ctrl+O")) actions.open = true;
        if (ImGui::MenuItem("Save", "Ctrl+S")) actions.save = true;
        if (ImGui::MenuItem("Save As...", "Ctrl+Shift+S")) actions.saveAs = true;
        ImGui::Separator();
        if (ImGui::MenuItem("Export image (PNG)...")) actions.exportImage = true;
        ImGui::SetItemTooltip("Save the 3D view as it is shown now, without the view buttons.");
        ImGui::Separator();
        if (ImGui::MenuItem("Clear All", nullptr, false, !scene.elements.empty())) actions.clearAll = true;
        ImGui::Separator();
        if (state.canReloadShaders && ImGui::MenuItem("Reload shaders", "Ctrl+R")) actions.reloadShaders = true;
        if (ImGui::MenuItem("New 2D window")) actions.new2dWindow = true;
        ImGui::SetItemTooltip("Open the 2D mode in a second window, next to this one.");
        if (ImGui::MenuItem("Start screen")) actions.startScreen = true;
        ImGui::SetItemTooltip("Close this scene and go back to the choice between 2D and 3D.");
        if (ImGui::MenuItem("Quit", "Alt+F4")) actions.quit = true;
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Edit")) {
        if (ImGui::MenuItem("Undo", "Ctrl+Z", false, state.canUndo)) actions.undo = true;
        if (ImGui::MenuItem("Redo", "Ctrl+Y", false, state.canRedo)) actions.redo = true;
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Examples")) {
        const std::span<const Example3D> examples = examples3d();
        for (std::size_t i = 0; i < examples.size(); ++i) {
            if (ImGui::MenuItem(examples[i].title)) actions.example = i;
            ImGui::SetItemTooltip("%s", examples[i].description);
        }
        ImGui::EndMenu();
    }
    drawViewMenu(scene, state, actions);
    if (ImGui::BeginMenu("Help")) {
        if (ImGui::MenuItem("User guide", "F1")) actions.helpGuide = true;
        ImGui::SetItemTooltip("The chapter \"3D flows\" is about this mode.");
        if (ImGui::MenuItem("About Potential Flow Lab...")) actions.helpAbout = true;
        ImGui::EndMenu();
    }
    if (!state.notice.empty()) {
        const float width = ImGui::CalcTextSize(state.notice.c_str()).x + 2.0f * ImGui::GetStyle().ItemSpacing.x;
        ImGui::SetCursorPosX(ImGui::GetWindowWidth() - width);
        ImGui::TextDisabled("%s", state.notice.c_str());
    }
    ImGui::EndMainMenuBar();
    return actions;
}

std::optional<ElementKind> drawElementToolbar(ImVec2 pos, ImVec2 size) {
    std::optional<ElementKind> chosen;
    const float s = uiScale();
    const float button = size.x - 12.0f * s;
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(6.0f * s, 6.0f * s));
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(0.0f, 6.0f * s));
    ImGui::Begin("##toolbar3d", nullptr, k_fixedPanel | ImGuiWindowFlags_NoScrollbar);
    ImDrawList* dl = ImGui::GetWindowDrawList();
    for (const ElementKind kind : k_elementKinds) {
        // The 2D mode's icon of the same flow.
        const pfl::ElementKind icon = kind == ElementKind::Uniform  ? pfl::ElementKind::Uniform
                                      : kind == ElementKind::Source  ? pfl::ElementKind::SourceSink
                                      : kind == ElementKind::Doublet ? pfl::ElementKind::Doublet
                                                                     : pfl::ElementKind::Wall;
        ImGui::PushID(static_cast<int>(kind));
        if (ImGui::InvisibleButton("##add", ImVec2(button, button))) chosen = kind;
        const ImGuiCol background = ImGui::IsItemActive() ? ImGuiCol_ButtonActive : ImGui::IsItemHovered() ? ImGuiCol_ButtonHovered : ImGuiCol_Button;
        const ImVec2 min = ImGui::GetItemRectMin();
        const ImVec2 max = ImGui::GetItemRectMax();
        dl->AddRectFilled(min, max, ImGui::GetColorU32(background), 6.0f * s);
        drawToolIcon(dl, (min + max) * 0.5f, 0.78f * button, icon);
        ImGui::SetItemTooltip("Add: %s", kindName(kind));
        ImGui::PopID();
    }
    ImGui::End();
    ImGui::PopStyleVar(2);
    return chosen;
}

float elementsPanelWidth(float available) { return std::min(330.0f * uiScale(), 0.45f * available); }

ElementsPanelResult drawElementsPanel(ImVec2 pos, ImVec2 size, Scene& scene, const FlowModel& model,
                                      std::span<const BodySurface> bodies, std::optional<std::size_t> selected,
                                      std::optional<std::size_t> reveal) {
    ElementsPanelResult result;
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::Begin("##elements3d", nullptr, k_fixedPanel);
    ImGui::SeparatorText("Elements");
    if (scene.elements.empty()) note("None yet. Click an icon on the left to add one.");
    const double moveSpeed = 0.002 * scene.view.box.diagonal();
    for (std::size_t i = 0; i < scene.elements.size(); ++i) {
        SceneElement& element = scene.elements[i];
        ImGui::PushID(static_cast<int>(i));
        if (reveal == i) {
            ImGui::SetNextItemOpen(true);
            ImGui::SetScrollHereY(0.2f);
        }
        const bool highlighted = selected == i;
        if (highlighted) ImGui::PushStyleColor(ImGuiCol_Header, ImGui::GetStyleColorVec4(ImGuiCol_HeaderActive));
        bool keep = true;
        // The label may change (the kind of a slot after a delete), its identity may not.
        const std::string label = std::format("#{}  {}###header", i + 1, kindName(kindOf(element)));
        const bool open = ImGui::CollapsingHeader(label.c_str(), &keep, ImGuiTreeNodeFlags_DefaultOpen);
        if (highlighted) ImGui::PopStyleColor();
        if (ImGui::IsItemClicked()) result.selected = i;
        ImGui::SetItemTooltip("%s\nThe cross deletes it.", describe(element).c_str());
        if (!keep) result.remove = i;
        if (open) {
            ImGui::Indent(6.0f * uiScale());
            SceneElement edited = element;
            if (drawFields(edited, model, moveSpeed) && !elementError(edited)) {
                element = edited;
                result.edited = true;
                result.selected = i;
            }
            ImGui::Unindent(6.0f * uiScale());
            ImGui::Spacing();
        }
        ImGui::PopID();
    }
    if (!scene.elements.empty()) drawBodies(bodies, model);
    ImGui::End();
    return result;
}

void drawStatusLine(ImVec2 pos, ImVec2 size, const StatusLine& status) {
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(8.0f * uiScale(), 2.0f * uiScale()));
    ImGui::Begin("##status3d", nullptr, k_fixedPanel | ImGuiWindowFlags_NoScrollbar);
    ImGui::PopStyleVar();
    ImGui::AlignTextToFramePadding();
    const auto separator = [] {
        ImGui::SameLine();
        ImGui::TextDisabled("|");
        ImGui::SameLine();
    };
    ImGui::TextDisabled("Drag to turn, right-drag to move, scroll to zoom.");
    separator();
    ImGui::Text("%zu streamlines", status.streamlines);
    separator();
    ImGui::Text("%zu stagnation point%s", status.stagnationPoints, status.stagnationPoints == 1 ? "" : "s");
    if (status.wallLeakage) {
        separator();
        ImGui::Text("Walls: max |v·n| / |V| = %.1e", *status.wallLeakage);
        ImGui::SetItemTooltip("The flow through the walls, sampled across each of them: 0 for an exact wall.");
    }
    if (!status.warnings.empty()) {
        separator();
        ImGui::TextColored(k_warningText, "(!) %zu warning%s", status.warnings.size(), status.warnings.size() == 1 ? "" : "s");
        if (ImGui::BeginItemTooltip()) {
            ImGui::PushTextWrapPos(ImGui::GetFontSize() * 36.0f);
            for (const std::string& warning : status.warnings) ImGui::BulletText("%s", warning.c_str());
            ImGui::PopTextWrapPos();
            ImGui::EndTooltip();
        }
    }
    ImGui::End();
}

} // namespace pfl::flow3d
