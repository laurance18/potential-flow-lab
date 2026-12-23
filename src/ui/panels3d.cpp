#define IMGUI_DEFINE_MATH_OPERATORS
#include "ui/panels3d.hpp"

#include "io/scene3d_io.hpp"
#include "ui/style.hpp"
#include "ui/viewport3d.hpp"

#include <implot.h>

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <format>
#include <numbers>
#include <string>
#include <variant>
#include <vector>

namespace pfl::flow3d {
namespace {

constexpr double k_degrees = 180.0 / std::numbers::pi;
constexpr double k_largest = 1e6;       // of any parameter, so nothing overflows
constexpr double k_smallestSide = 1e-3; // of the region shown
constexpr float k_wingResultsShare = 0.45f; // of the height of the Elements panel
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

bool dragPoint(Vec3& p, double speed, const char* what, const std::array<const char*, 3>& labels = {"x₀", "y₀", "z₀"}) {
    bool changed = dragNumber(labels[0], p.x, speed, std::format("x coordinate of the {}", what).c_str());
    changed |= dragNumber(labels[1], p.y, speed, std::format("y coordinate of the {}", what).c_str());
    changed |= dragNumber(labels[2], p.z, speed, std::format("z coordinate of the {} (z is up)", what).c_str());
    return changed;
}

bool dragCount(const char* label, int& value, int low, int high, int step, const char* help) {
    ImGui::SetNextItemWidth(130.0f * uiScale());
    int steps = value / step;
    const bool changed = ImGui::SliderInt(label, &steps, low / step, high / step, std::to_string(value).c_str(), ImGuiSliderFlags_AlwaysClamp);
    ImGui::SetItemTooltip("%s", help);
    if (changed) value = steps * step;
    return changed;
}

void note(const std::string& text) {
    ImGui::PushTextWrapPos(0.0f);
    ImGui::TextDisabled("%s", text.c_str());
    ImGui::PopTextWrapPos();
}

bool drawWingFields(Wing& wing, const FlowModel& model, double moveSpeed) {
    bool changed = false;
    int planform = static_cast<int>(wing.planform);
    ImGui::SetNextItemWidth(130.0f * uiScale());
    if (ImGui::Combo("Planform", &planform, "Tapered\0Elliptical\0")) {
        wing.planform = static_cast<Planform>(planform);
        changed = true;
    }
    ImGui::SetItemTooltip("Tapered: the chord changes evenly from the root to the tips (equal chords: a rectangle; no tip\n"
                          "chord and sweep: a delta). Elliptical: the chord follows an ellipse, which gives the least drag.");
    const double lengthSpeed = 0.01;
    changed |= dragNumber("Span b", wing.span, lengthSpeed, "From wing tip to wing tip", 0.01, 1e4);
    changed |= dragNumber("Root chord", wing.rootChord, lengthSpeed, "Chord in the middle of the wing", 0.01, 1e4);
    if (wing.planform == Planform::Tapered) {
        changed |= dragNumber("Tip chord", wing.tipChord, lengthSpeed, "Chord at the tips; 0 makes them pointed", 0.0, 1e4);
    }
    changed |= dragDegrees("Incidence [°]", wing.incidence, -90.0, 90.0,
                           "Angle of the root chord, nose up. In a horizontal stream it is the angle of attack α");
    changed |= dragDegrees("Sweep [°]", wing.sweep, -75.0, 75.0, "Of the quarter-chord line, back towards the tips");
    changed |= dragDegrees("Dihedral [°]", wing.dihedral, -75.0, 75.0, "Raises the tips");
    changed |= dragDegrees("Twist [°]", wing.twist, -45.0, 45.0, "Of the tips against the root, nose up; negative values unload the tips (washout)");
    ImGui::SetNextItemWidth(130.0f * uiScale());
    changed |= ImGui::SliderInt("Camber m [%]", &wing.nacaCamber, -9, 9, "%d", ImGuiSliderFlags_AlwaysClamp);
    ImGui::SetItemTooltip("Height of the NACA 4-digit mean line, in %% of the chord: 2 for a NACA 2412. 0: a flat section.\n"
                          "The wing has no thickness, as in thin-airfoil theory.");
    if (wing.nacaCamber != 0) {
        ImGui::SetNextItemWidth(130.0f * uiScale());
        changed |= ImGui::SliderInt("Position p", &wing.nacaPosition, 1, 9, "%d/10 chord", ImGuiSliderFlags_AlwaysClamp);
        ImGui::SetItemTooltip("Where the mean line is highest, in tenths of the chord: 4 for a NACA 2412");
    }
    changed |= dragPoint(wing.position, moveSpeed, "root's quarter-chord point");
    if (ImGui::TreeNode("Attitude and lattice")) {
        changed |= dragDegrees("Bank [°]", wing.bank, -180.0, 180.0, "Turns the wing about the stream: right tip down. 90° makes a fin");
        changed |= dragDegrees("Heading [°]", wing.heading, -360.0, 360.0, "Turns the wing seen from above, counter-clockwise, as the azimuth of a stream");
        changed |= dragCount("Chord panels", wing.chordPanels, 1, k_maxChordPanels, 1, "Vortex rings from the leading to the trailing edge");
        changed |= dragCount("Span panels", wing.spanPanels, 2, k_maxSpanPanels, 2, "Vortex rings from tip to tip, closer together at the tips");
        ImGui::TreePop();
    }
    std::string text = std::format("Area S = {:.4g}, aspect ratio b²/S = {:.4g}.", wing.area(), wing.aspectRatio());
    if (model.freeStreamSpeed > 0.0) {
        text += std::format(" Angle of attack α = {:.4g}°.", angleOfAttack(wing, model.field.freeStream) * k_degrees + 0.0);
    } else {
        text += " A wing needs a uniform flow to lift.";
    }
    note(text);
    return changed;
}

bool drawBodyFields(Body& body, const FlowModel& model, double moveSpeed) {
    const double lengthSpeed = 0.01;
    int shape = static_cast<int>(body.shape);
    ImGui::SetNextItemWidth(130.0f * uiScale());
    bool changed = ImGui::Combo("Shape", &shape, "Ellipsoid\0Fuselage\0");
    if (changed) body.shape = static_cast<BodyShape>(shape);
    ImGui::SetItemTooltip("Ellipsoid: a sphere, cigar or disc. Fuselage: a round nose, a straight middle and a tail that\nnarrows to a point.");
    changed |= dragNumber("Length", body.length, lengthSpeed, "From nose to tail", 0.01, 1e4);
    changed |= dragNumber("Width", body.width, lengthSpeed, body.shape == BodyShape::Ellipsoid ? "From its left to its right side. Length = width = height makes a sphere" : "From its left to its right side, in the middle", 0.01, 1e4);
    changed |= dragNumber("Height", body.height, lengthSpeed, "From its lower to its upper side", 0.01, 1e4);
    if (body.shape == BodyShape::Fuselage) {
        // Together they fill the body at most.
        const auto dragShare = [&changed](const char* label, double& share, double other, const char* help) {
            double percent = 100.0 * share;
            if (!dragNumber(label, percent, 0.2, help, 100.0 * k_minBodyShare, 100.0 * (1.0 - other))) return;
            share = 0.01 * percent;
            changed = true;
        };
        dragShare("Nose [%]", body.noseShare, body.tailShare, "How much of the length the nose takes: short is blunt");
        dragShare("Tail [%]", body.tailShare, body.noseShare, "How much of the length the tail takes. What is left is the straight middle");
    }
    changed |= dragDegrees("Incidence [°]", body.incidence, -90.0, 90.0, "Angle of its length, nose up. In a horizontal stream it is the angle of attack α");
    changed |= dragPoint(body.position, moveSpeed, "centre");
    if (ImGui::TreeNode("Attitude and panels")) {
        changed |= dragDegrees("Bank [°]", body.bank, -180.0, 180.0, "Turns the body about its length: right side down");
        changed |= dragDegrees("Heading [°]", body.heading, -360.0, 360.0, "Turns the body seen from above, counter-clockwise, as the azimuth of a stream");
        changed |= dragCount("Length panels", body.lengthPanels, k_minBodyPanels, k_maxLengthPanels, 1, "Rows of source panels from the nose to the tail");
        changed |= dragCount("Round panels", body.roundPanels, k_minBodyPanels, k_maxRoundPanels, 4, "Source panels in each row");
        ImGui::TreePop();
    }
    std::string text = std::format("Volume {:.4g}, frontal area S = {:.4g}, {} panels.", body.volume(), body.frontalArea(), body.lengthPanels * body.roundPanels);
    if (model.freeStreamSpeed > 0.0) {
        const double alpha = angleOfAttack(body, model.field.freeStream) * k_degrees;
        text += std::format(" Angle of attack α = {:.4g}°.", std::abs(alpha) < 1e-9 ? 0.0 : alpha); // not a rounding error
    } else {
        text += " Cp needs a uniform flow.";
    }
    note(text);
    return changed;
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
    if (auto* line = std::get_if<VortexLine>(&element)) {
        bool changed = dragNumber("Circulation Γ", line->circulation, 0.05, "Right-handed: with the thumb along the axis, Γ > 0 turns the way the fingers curl");
        changed |= dragPoint(line->position, moveSpeed, "point on the line");
        changed |= dragDirection(line->axis, "axis");
        note("An endless straight vortex: V_θ = Γ / 2πr. Across a stream it feels the force ρV∞Γ per unit of length "
             "(Kutta-Joukowski); along one, the flow winds round it.");
        return changed;
    }
    if (auto* ring = std::get_if<VortexRing>(&element)) {
        bool changed = dragNumber("Circulation Γ", ring->circulation, 0.05, "Γ > 0: the flow through the hole runs along the axis");
        changed |= dragNumber("Radius R", ring->radius, 0.01, "Radius of the ring", 1e-3, 1e3);
        changed |= dragPoint(ring->position, moveSpeed, "centre");
        changed |= dragDirection(ring->axis, "axis");
        const double inside = 0.5 * std::abs(ring->circulation) / ring->radius;
        std::string text = std::format("The flow at its centre is |Γ|/2R = {:.4g}.", inside);
        if (stream > 0.0 && dot(ring->axis.unit(), model.field.freeStream) * ring->circulation < -(1.0 - 1e-9) * stream * std::abs(ring->circulation)) {
            text += inside > stream ? " That is faster than the stream it blows against, so the ring holds on to a body of fluid."
                                    : " That is slower than the stream it blows against, which goes through the hole.";
        }
        note(text);
        return changed;
    }
    if (auto* wing = std::get_if<Wing>(&element)) return drawWingFields(*wing, model, moveSpeed);
    if (auto* body = std::get_if<Body>(&element)) return drawBodyFields(*body, model, moveSpeed);
    auto& wall = std::get<SymmetryPlane>(element);
    bool changed = dragPoint(wall.point, moveSpeed, "point on the wall");
    changed |= dragDirection(wall.normal, "wall's normal");
    if (ImGui::Button("Swap sides")) {
        wall.normal = Direction::of(-wall.normal.unit());
        changed = true;
    }
    ImGui::SetItemTooltip("Turn the normal round: the fluid moves to the other side of the wall.");
    note("The fluid is on the side the normal points to. The other elements are mirrored behind the wall, and the "
         "uniform flow keeps only its part along it.");
    return changed;
}

void drawBodies(std::span<const BodySurface> bodies, const FlowModel& model) {
    ImGui::SeparatorText("Bodies");
    const std::vector<BodyLoads>& solid = model.bodyLoads;
    const bool stream = model.freeStreamSpeed > 0.0;
    if (bodies.empty() && (solid.empty() || !stream)) {
        note(model.freeStreamSpeed > 0.0 ? "None: no dividing stream surface was found in the region shown."
                                         : "Bodies need a uniform flow.");
        return;
    }
    // A lone doublet along the stream is a sphere, with an exact answer to compare with.
    const bool sphere = bodies.size() == 1 && bodies[0].closed && model.field.sources.empty() && model.field.lines.empty() &&
                        model.field.rings.empty() && model.field.wings.empty() && solid.empty() && model.field.doublets.size() == 1 &&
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
    for (const BodyLoads& b : solid) row(std::format("#{} (solid)", b.element + 1), b.maxSpeed / model.freeStreamSpeed);
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        row(std::format("{} ({})", i + 1, bodies[i].closed ? "closed" : "open"), bodies[i].maxSpeed / model.freeStreamSpeed);
    }
    if (sphere) row("exact sphere", 1.5);
    ImGui::EndTable();
    if (solid.empty()) return;

    if (!ImGui::BeginTable("##forces", 5, ImGuiTableFlags_SizingStretchProp | ImGuiTableFlags_RowBg)) return;
    const auto heading = [](const char* label, const char* help) {
        ImGui::TableNextColumn();
        ImGui::TableHeader(label);
        ImGui::SetItemTooltip("%s", help);
    };
    ImGui::TableNextRow(ImGuiTableRowFlags_Headers);
    heading("Solid", "The number of the element");
    heading("α", "Angle of attack of the body's length");
    heading("C_L", "Force at right angles to the stream and the body's width, over ½ρV∞²S with the frontal area S.\n0 for a body alone in the stream (d'Alembert); "
                   "walls, wings and other elements push it.");
    heading("C_D", "Force along the stream, likewise. There is no friction and no wake, so it is only the pull of the others.");
    heading("C_m", "Pitching moment about the centre, over ½ρV∞²S times the length; > 0 nose up. A long body\nat an angle is turned broadside on, even alone.");
    for (const BodyLoads& b : solid) {
        ImGui::TableNextRow();
        const auto cell = [](const std::string& text) {
            ImGui::TableNextColumn();
            ImGui::TextUnformatted(text.c_str());
        };
        // Rounding errors are 0, not -0.0000.
        const auto number = [&cell](double value) { cell(std::format("{:.4f}", std::abs(value) < 5e-5 ? 0.0 : value)); };
        cell(std::format("#{}", b.element + 1));
        cell(std::format("{:.2f}°", b.alpha * k_degrees + 0.0));
        number(b.lift);
        number(b.drag);
        number(b.moment);
    }
    ImGui::EndTable();
}

void drawWings(const FlowModel& model) {
    ImGui::SeparatorText("Wings");
    const std::vector<WingLoads>& wings = model.wingLoads;
    if (wings.empty()) {
        note("The loads need a uniform flow.");
        return;
    }
    const auto name = [](const WingLoads& w) { return std::format("#{}", w.element + 1); };
    if (ImGui::BeginTable("##wings", 5, ImGuiTableFlags_SizingStretchProp | ImGuiTableFlags_RowBg)) {
        const auto heading = [](const char* label, const char* help) {
            ImGui::TableNextColumn();
            ImGui::TableHeader(label);
            ImGui::SetItemTooltip("%s", help);
        };
        ImGui::TableNextRow(ImGuiTableRowFlags_Headers);
        heading("Wing", "The number of the element");
        heading("α", "Angle of attack of the root chord");
        heading("C_L", "Lift, at right angles to the stream and the span, over ½ρV∞²S");
        heading("C_Di", "Induced drag over ½ρV∞²S: the price of lift on a wing of finite span. Below 0, the flow of\nthe other elements pulls the wing forward.");
        heading("C_m", "Pitching moment about the quarter-chord point of the mean aerodynamic chord, over\n½ρV∞²S times that chord; > 0 nose up");
        for (const WingLoads& w : wings) {
            ImGui::TableNextRow();
            const auto cell = [](const std::string& text) {
                ImGui::TableNextColumn();
                ImGui::TextUnformatted(text.c_str());
            };
            cell(name(w));
            cell(std::format("{:.2f}°", w.alpha * k_degrees + 0.0));
            cell(std::format("{:.4f}", w.lift));
            cell(std::format("{:.5f}", w.inducedDrag));
            cell(std::format("{:.4f}", w.moment));
        }
        ImGui::EndTable();
    }
    const bool others = model.field.singular() || !model.bodies.empty();
    const bool alone = wings.size() == 1 && model.field.wings.size() == 1 && !others;
    if (alone && wings[0].inducedDrag > 0.0) {
        note(std::format("Span efficiency e = C_L² / (π AR C_Di) = {:.4f}; 1 is the best a flat wing can do, with an elliptical lift "
                         "distribution.", wings[0].spanEfficiency()));
    } else if (wings.size() > 1) {
        double sum = 0.0;
        for (const WingLoads& w : wings) sum += w.inducedDrag * w.shape.area();
        std::string text = std::format("Induced drag of all of them, D / ½ρV∞² = {:.5f}", sum);
        // Bodies pull on the wings too, and that is not in the wake.
        if (!others) text += std::format("; from their wakes alone {:.5f}", model.wakeDragArea);
        note(text + ".");
    }

    const float s = uiScale();
    constexpr ImPlotFlags flags = ImPlotFlags_NoTitle | ImPlotFlags_NoMenus | ImPlotFlags_NoBoxSelect | ImPlotFlags_NoMouseText;
    if (!ImPlot::BeginPlot("##span-load", ImVec2(-1.0f, std::max(170.0f * s, ImGui::GetContentRegionAvail().y)), flags)) return;
    ImPlot::SetupAxis(ImAxis_X1, "2y/b, left tip to right tip");
    ImPlot::SetupAxis(ImAxis_Y1, "c_l c / (S/b)", ImPlotAxisFlags_AutoFit);
    ImPlot::SetupAxisLimits(ImAxis_X1, -1.05, 1.05, ImPlotCond_Always);
    ImPlot::SetupLegend(ImPlotLocation_South, ImPlotLegendFlags_Outside | ImPlotLegendFlags_Horizontal);
    const double zero = 0.0;
    ImPlot::PlotInfLines("##zero", &zero, 1,
                         {ImPlotProp_LineColor, IM_COL32(150, 150, 150, 120), ImPlotProp_Flags,
                          static_cast<int>(ImPlotItemFlags_NoLegend) | static_cast<int>(ImPlotInfLinesFlags_Horizontal)});
    for (std::size_t i = 0; i < wings.size() && i < k_bodyColors.size(); ++i) {
        const WingLoads& w = wings[i];
        const double mean = w.shape.area() / w.shape.span;
        // The load falls to 0 at the tips.
        std::vector<double> x = {-1.0};
        std::vector<double> y = {0.0};
        for (const SpanStation& station : w.stations) {
            x.push_back(station.eta);
            y.push_back(station.lift * station.chord / mean);
        }
        x.push_back(1.0);
        y.push_back(0.0);
        if (wings.size() == 1) {
            // The ellipse with the same lift.
            constexpr int n = 81;
            std::vector<double> ex;
            std::vector<double> ey;
            for (int k = 0; k < n; ++k) {
                const double angle = std::numbers::pi * k / (n - 1);
                ex.push_back(-std::cos(angle));
                ey.push_back(4.0 / std::numbers::pi * w.lift * std::sin(angle));
            }
            ImPlot::PlotLine("Elliptical, same lift", ex.data(), ey.data(), n, {ImPlotProp_LineColor, IM_COL32(150, 150, 158, 160), ImPlotProp_LineWeight, 4.0f * s});
        }
        ImPlot::PlotLine(std::format("Wing {}", name(w)).c_str(), x.data(), y.data(), static_cast<int>(x.size()),
                         {ImPlotProp_LineColor, k_bodyColors[i], ImPlotProp_LineWeight, 2.0f * s});
    }
    if (ImPlot::IsPlotHovered()) {
        const double eta = ImPlot::GetPlotMousePos().x;
        std::string text = std::format("2y/b = {:.3f}", eta);
        for (const WingLoads& w : wings) {
            const auto nearest = std::ranges::min_element(w.stations, {}, [eta](const SpanStation& t) { return std::abs(t.eta - eta); });
            text += std::format("\nWing {}: c_l = {:.4f}, chord {:.4g}, Γ = {:.4g}", name(w), nearest->lift, nearest->chord, nearest->circulation);
        }
        ImGui::SetTooltip("%s", text.c_str());
    }
    ImPlot::EndPlot();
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

    if (ImGui::MenuItem("Performance stats", "Ctrl+Shift+F", state.status.performance.has_value())) actions.togglePerformance = true;
    ImGui::SetItemTooltip("Frame rate, frame time and GPU load at the right end of the menu bar.");
    if (ImGui::MenuItem("Parameter sweep...", nullptr, false, !scene.elements.empty())) actions.sweep = true;
    ImGui::SetItemTooltip("Move one parameter through a range: watch the flow follow, or plot the lift, drag and pressure against it.");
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
                          "easier to read. Flows without a uniform flow start at their sources, doublets and vortices.");
    ImGui::BeginDisabled(view.seeds == SeedPattern::Grid);
    changed |= dragNumber("Row offset", view.sheetOffset, 0.02, "Moves the row away from the middle of the region");
    ImGui::EndDisabled();
    changed |= ImGui::Checkbox("Direction arrows", &view.showArrows);
    ImGui::EndDisabled();
    ImGui::Separator();
    bool sliced = ImGui::Checkbox("Slice", &view.slice.show);
    ImGui::SetItemTooltip("A cut through the flow, coloured by its speed or pressure. Drag its arrows to move it. With the\n"
                          "mouse over it, the status bar shows the flow at that point.");
    ImGui::BeginDisabled(!view.slice.show);
    int axis = static_cast<int>(view.slice.axis);
    ImGui::SetNextItemWidth(180.0f * uiScale());
    if (ImGui::Combo("Cut", &axis, "Across x\0Across y\0Across z\0")) {
        view.slice.axis = static_cast<SliceAxis>(axis);
        view.slice.position = dot(view.box.center(), sliceNormal(view.slice.axis));
        sliced = true;
    }
    const Vec3 normal = sliceNormal(view.slice.axis);
    sliced |= dragNumber("Position", view.slice.position, 0.01, "Where it cuts the axis", dot(view.box.min, normal), dot(view.box.max, normal));
    int quantity = static_cast<int>(view.slice.quantity);
    ImGui::SetNextItemWidth(180.0f * uiScale());
    if (ImGui::Combo("Colours", &quantity, "Speed |V|\0Pressure coefficient Cp\0Disturbance |V - V∞|\0")) {
        view.slice.quantity = static_cast<SliceQuantity>(quantity);
        sliced = true;
    }
    ImGui::SetItemTooltip("Cp needs a uniform flow; without one the slice shows the speed. The disturbance is what the elements\n"
                          "add to the uniform flow: across x behind a wing, it shows the vortices at the tips.");
    ImGui::EndDisabled();
    if (sliced) actions.sliceChanged = true;
    ImGui::Separator();
    changed |= ImGui::Checkbox("Body surfaces, coloured by Cp", &view.showBodies);
    ImGui::SetItemTooltip("The stream surface that divides the oncoming stream from the flow inside the body,\n"
                          "traced from the stagnation point on its nose. Cp = 1 - |V|²/V∞².");
    changed |= ImGui::Checkbox("Wings, coloured by ΔCp", &view.showWings);
    ImGui::SetItemTooltip("ΔCp: the pressure below the wing minus that above it, over ½ρV∞². Each patch is a panel of\n"
                          "the vortex lattice.");
    changed |= ImGui::Checkbox("Trailing vortices", &view.showWakes);
    ImGui::SetItemTooltip("The wake of every wing, brighter where the vortices are stronger. The model keeps it straight;\n"
                          "a real one rolls up behind the tips.");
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
    if (ImGui::Shortcut(ImGuiKey_F5, route)) actions.verify = true;
    if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_F, route)) actions.togglePerformance = true;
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
        const auto data = [](const char* label, bool available, bool& action, const char* help) {
            if (ImGui::MenuItem(label, nullptr, false, available)) action = true;
            ImGui::SetItemTooltip("%s", help);
        };
        data("Export field data (CSV)...", state.hasFlow, actions.exportField, "The velocity and Cp on a grid of points across the region shown.");
        data("Export slice (CSV)...", state.hasFlow && scene.view.slice.show, actions.exportSlice, "The velocity and Cp on the slice (View → Slice).");
        data("Export streamlines (CSV)...", state.hasLines, actions.exportLines, "The points of every streamline, with the speed and Cp.");
        data("Export surfaces (CSV)...", state.hasSurfaces, actions.exportSurface, "Points on every body with their speed and Cp, and the ΔCp of every panel of the wings.");
        data("Export wing loads (CSV)...", state.hasWingLoads, actions.exportWingLoads, "The lift along the span of every wing, with its C_L, C_Di and C_m.");
        ImGui::Separator();
        if (state.status.recording) {
            if (ImGui::MenuItem("Stop recording")) actions.stopRecording = true;
        } else if (ImGui::MenuItem("Record animation (MP4, GIF)...")) {
            actions.record = true;
        }
        ImGui::SetItemTooltip("Save the moving 3D view as a video or an animated GIF.");
        ImGui::Separator();
        if (ImGui::MenuItem("Clear All", nullptr, false, !scene.elements.empty() || !scene.rakes.empty())) actions.clearAll = true;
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
    if (ImGui::BeginMenu("Verify")) {
        if (ImGui::MenuItem("Physics checks...", "F5")) actions.verify = true;
        ImGui::SetItemTooltip("Test the program against potential-flow theory, in front of you.");
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Help")) {
        if (ImGui::MenuItem("User guide", "F1")) actions.helpGuide = true;
        if (ImGui::MenuItem("Sign conventions...")) actions.helpConventions = true;
        if (ImGui::MenuItem("Keyboard shortcuts...")) actions.helpShortcuts = true;
        ImGui::Separator();
        if (ImGui::MenuItem("About Potential Flow Lab...")) actions.helpAbout = true;
        ImGui::EndMenu();
    }
    if (drawMenuStatus(state.status)) actions.stopRecording = true;
    ImGui::EndMainMenuBar();
    return actions;
}

// A ring seen at an angle, with the flow through it.
void drawRingIcon(ImDrawList* dl, ImVec2 c, float size) {
    const float s = uiScale();
    const float h = 0.5f * size;
    dl->AddEllipse(c, ImVec2(0.3f * h, 0.78f * h), k_vortexColor, 0.0f, 0, 2.6f * s);
    const ImVec2 tip = c + ImVec2(0.95f * h, 0.0f);
    dl->AddLine(c - ImVec2(0.85f * h, 0.0f), tip - ImVec2(0.2f * h, 0.0f), k_vortexColor, 1.6f * s);
    drawArrowHead(dl, tip, ImVec2(1.0f, 0.0f), 0.32f * h, k_vortexColor);
}

// A body in a stream that parts round it.
void drawBodyIcon(ImDrawList* dl, ImVec2 c, float size) {
    const float s = uiScale();
    const float h = 0.5f * size;
    dl->AddEllipseFilled(c, ImVec2(0.62f * h, 0.3f * h), fadeColor(k_solidBodyColor, 0.45f));
    dl->AddEllipse(c, ImVec2(0.62f * h, 0.3f * h), k_solidBodyColor, 0.0f, 0, 1.8f * s);
    for (const float side : {-1.0f, 1.0f}) {
        dl->AddBezierCubic(c + ImVec2(-0.95f * h, side * 0.35f * h), c + ImVec2(-0.4f * h, side * 0.75f * h), c + ImVec2(0.4f * h, side * 0.75f * h),
                           c + ImVec2(0.95f * h, side * 0.35f * h), k_uniformColor, 1.4f * s);
    }
}

ToolbarResult3D drawElementToolbar(ImVec2 pos, ImVec2 size) {
    ToolbarResult3D chosen;
    const float s = uiScale();
    const float button = size.x - 12.0f * s;
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(6.0f * s, 6.0f * s));
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(0.0f, 6.0f * s));
    ImGui::Begin("##toolbar3d", nullptr, k_fixedPanel | ImGuiWindowFlags_NoScrollbar);
    ImDrawList* dl = ImGui::GetWindowDrawList();
    // Draws the background of the last button and returns its middle.
    const auto buttonBackground = [&] {
        const ImGuiCol background = ImGui::IsItemActive() ? ImGuiCol_ButtonActive : ImGui::IsItemHovered() ? ImGuiCol_ButtonHovered : ImGuiCol_Button;
        const ImVec2 min = ImGui::GetItemRectMin();
        const ImVec2 max = ImGui::GetItemRectMax();
        dl->AddRectFilled(min, max, ImGui::GetColorU32(background), 6.0f * s);
        return (min + max) * 0.5f;
    };
    for (const ElementKind kind : k_elementKinds) {
        // The 2D mode's icon of the same flow.
        const pfl::ElementKind icon = kind == ElementKind::Uniform  ? pfl::ElementKind::Uniform
                                      : kind == ElementKind::Source  ? pfl::ElementKind::SourceSink
                                      : kind == ElementKind::Doublet ? pfl::ElementKind::Doublet
                                      : kind == ElementKind::VortexLine ? pfl::ElementKind::Vortex
                                                                        : pfl::ElementKind::Wall;
        ImGui::PushID(static_cast<int>(kind));
        if (ImGui::InvisibleButton("##add", ImVec2(button, button))) chosen.element = kind;
        const ImVec2 centre = buttonBackground();
        if (kind == ElementKind::Wing) drawWingIcon(dl, centre, 0.78f * button);
        else if (kind == ElementKind::Body) drawBodyIcon(dl, centre, 0.78f * button);
        else if (kind == ElementKind::VortexRing) drawRingIcon(dl, centre, 0.78f * button);
        else drawToolIcon(dl, centre, 0.78f * button, icon);
        ImGui::SetItemTooltip("Add: %s", kindName(kind));
        ImGui::PopID();
    }
    ImGui::Separator();
    if (ImGui::InvisibleButton("##rake", ImVec2(button, button))) chosen.rake = true;
    drawDyeRakeIcon(dl, buttonBackground(), 0.78f * button);
    ImGui::SetItemTooltip("Add: Dye rake\nA line of emitters that release dye into the flow. Drag its ends to place it.");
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
    // The loads of the wings stay in sight below the list of elements, however long that is.
    const bool wings = !model.wings.empty();
    ImGui::BeginChild("##list", ImVec2(0.0f, wings ? -k_wingResultsShare * size.y : 0.0f));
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
    for (std::size_t i = 0; i < scene.rakes.size(); ++i) {
        if (i == 0) ImGui::SeparatorText("Dye rakes");
        ImGui::PushID(static_cast<int>(i));
        ImGui::PushID("rake");
        bool keep = true;
        ImGui::PushStyleColor(ImGuiCol_Text, dyeColor(i));
        const bool open = ImGui::CollapsingHeader(std::format("Rake {}###header", i + 1).c_str(), &keep);
        ImGui::PopStyleColor();
        if (!keep) result.removeRake = i;
        if (open) {
            ImGui::Indent(6.0f * uiScale());
            DyeRake edited = scene.rakes[i];
            bool changed = dragCount("Emitters", edited.emitters, 1, k_maxRakeEmitters, 1, "Streaks of dye, evenly spaced from one end to the other");
            changed |= dragPoint(edited.start, moveSpeed, "first end", {"x₁", "y₁", "z₁"});
            changed |= dragPoint(edited.end, moveSpeed, "other end", {"x₂", "y₂", "z₂"});
            if (changed && !dyeRakeError(edited)) {
                scene.rakes[i] = edited;
                result.rakeEdited = true;
            }
            ImGui::Unindent(6.0f * uiScale());
        }
        ImGui::PopID();
        ImGui::PopID();
    }
    const bool onlyWings = wings && !model.field.singular() && model.bodies.empty();
    if (!scene.elements.empty() && !onlyWings) drawBodies(bodies, model);
    ImGui::EndChild();
    if (wings) {
        ImGui::BeginChild("##wings-results", ImVec2(0.0f, 0.0f));
        drawWings(model);
        ImGui::EndChild();
    }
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
    if (status.probe) {
        const Vec3 p = status.probe->position;
        const Vec3 v = status.probe->velocity;
        std::string text = std::format("({:.3g}, {:.3g}, {:.3g})   V = ({:.3g}, {:.3g}, {:.3g})   |V| = {:.4g}", p.x + 0.0, p.y + 0.0, p.z + 0.0,
                                       v.x + 0.0, v.y + 0.0, v.z + 0.0, length(v));
        if (status.probe->pressure) text += std::format("   Cp = {:.4g}", *status.probe->pressure + 0.0);
        ImGui::TextUnformatted(text.c_str());
    } else {
        ImGui::TextDisabled("Drag to turn, right-drag to move, scroll to zoom.");
    }
    separator();
    ImGui::Text("%zu streamlines", status.streamlines);
    separator();
    ImGui::Text("%zu stagnation point%s", status.stagnationPoints, status.stagnationPoints == 1 ? "" : "s");
    if (status.wallLeakage) {
        separator();
        ImGui::Text("Walls: max |v·n| / |V| = %.1e", *status.wallLeakage);
        ImGui::SetItemTooltip("The flow through the walls, sampled across each of them: 0 for an exact wall.");
    }
    if (status.panelLeakage) {
        separator();
        ImGui::Text("Panels: max |v·n| / V∞ = %.1e", *status.panelLeakage);
        ImGui::SetItemTooltip("The flow through the wings and solid bodies at the control points of their panels: 0 but for rounding.");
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
