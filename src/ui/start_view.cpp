#define IMGUI_DEFINE_MATH_OPERATORS
#include "ui/start_view.hpp"

#include "core/scene.hpp"
#include "core3d/scene.hpp"
#include "core3d/streamlines.hpp"
#include "ui/style.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace pfl {
namespace {

constexpr float k_bodyRadius = 0.36f; // of the cylinder and the sphere, in the picture
constexpr double k_period = 1.6;      // seconds between the particles on a line
constexpr ImU32 k_lineColor = IM_COL32(120, 175, 255, 255);
constexpr ImU32 k_titleColor = IM_COL32(240, 242, 248, 255);
constexpr ImU32 k_textColor = IM_COL32(170, 175, 190, 255);

void centredText(const char* text, float fontSize, ImU32 colour, float centre) {
    ImGui::PushFont(nullptr, fontSize);
    ImGui::SetCursorPosX(centre - 0.5f * ImGui::CalcTextSize(text).x);
    ImGui::PushStyleColor(ImGuiCol_Text, colour);
    ImGui::TextUnformatted(text);
    ImGui::PopStyleColor();
    ImGui::PopFont();
}

} // namespace

StartView::StartView() {
    // The cylinder and the sphere of radius 1 in a unit stream, from the modes' own flow models.
    const float scale = k_bodyRadius;
    const auto add = [](std::vector<Line>& lines, Line line) {
        if (line.points.size() > 1) lines.push_back(std::move(line));
    };
    Scene flat;
    flat.elements = {UniformFlow{}, Doublet{}};
    const FlowModel cylinder = buildFlowModel(flat);
    constexpr int rows = 14;
    constexpr double step = 0.02;
    for (int row = 0; row < rows; ++row) {
        // Midpoint steps from evenly spaced points far upstream.
        Vec2 p{-4.2, (row - 0.5 * (rows - 1)) * 0.36};
        Line line;
        float time = 0.0f;
        while (p.x < 4.2 && line.points.size() < 2000) {
            line.points.emplace_back(scale * static_cast<float>(p.x), -scale * static_cast<float>(p.y));
            line.times.push_back(time);
            const Vec2 v = cylinder.field.velocity(p);
            const Vec2 middle = cylinder.field.velocity(p + v * (0.5 * step / std::max(length(v), 0.02)));
            const double dt = step / std::max(length(middle), 0.02);
            p = p + middle * dt;
            time += static_cast<float>(dt);
        }
        add(m_flat, std::move(line));
    }

    flow3d::Scene solid;
    solid.elements = {flow3d::UniformFlow{}, flow3d::PointDoublet{flow3d::sphereDoubletStrength(1.0, 1.0), {}, {}}};
    const flow3d::FlowModel sphere = flow3d::buildFlowModel(solid);
    const flow3d::Camera camera{.azimuth = -1.95, .elevation = 0.42};
    const flow3d::StreamlineSettings seeds{.box = {{-3.4, -1.7, -1.7}, {3.4, 1.7, 1.7}}, .density = 6};
    for (const flow3d::Streamline& traced : flow3d::computeStreamlines(sphere.field, seeds, 1.0)) {
        Line line;
        float time = 0.0f;
        double nearness = 0.0;
        for (std::size_t i = 0; i < traced.points.size(); ++i) {
            const flow3d::Vec3 p = traced.points[i];
            if (i > 0) time += static_cast<float>(length(p - traced.points[i - 1]) / std::max(traced.speeds[i], 0.02));
            line.points.emplace_back(scale * static_cast<float>(dot(p, camera.right())), -scale * static_cast<float>(dot(p, camera.up())));
            line.times.push_back(time);
            // Level with the sphere, is the line in front of it or behind?
            if (std::abs(p.x) < 1.0) nearness += dot(p, camera.backward());
        }
        line.behind = nearness < 0.0;
        const flow3d::Vec3 start = traced.points.front();
        line.nearness = static_cast<float>(std::clamp(0.5 + dot(flow3d::Vec3{0.0, start.y, start.z}, camera.backward()) / 4.4, 0.0, 1.0));
        add(m_solid, std::move(line));
    }
    std::ranges::sort(m_solid, {}, &Line::nearness);
}

bool StartView::drawCard(const char* id, const char* title, const char* text, const char* key, ImVec2 size,
                         const std::vector<Line>& lines, bool sphere, double time) {
    const float s = uiScale();
    const bool clicked = ImGui::InvisibleButton(id, size);
    const bool active = ImGui::IsItemHovered() || ImGui::IsItemFocused();
    const ImVec2 min = ImGui::GetItemRectMin();
    const ImVec2 max = ImGui::GetItemRectMax();
    ImDrawList* dl = ImGui::GetWindowDrawList();
    dl->AddRectFilled(min, max, active ? IM_COL32(38, 45, 62, 255) : IM_COL32(27, 30, 40, 255), 12.0f * s);

    // The picture fills the card above the text.
    const float textHeight = 100.0f * s;
    const ImVec2 pictureMax(max.x, max.y - textHeight);
    const ImVec2 centre = (min + pictureMax) * 0.5f;
    const float unit = 0.5f * (pictureMax.y - min.y) * 1.15f;
    dl->PushClipRect(min + ImVec2(2.0f * s, 8.0f * s), pictureMax - ImVec2(2.0f * s, 0.0f), true);
    const auto drawLine = [&](const Line& line) {
        std::vector<ImVec2> points;
        points.reserve(line.points.size());
        for (const ImVec2 p : line.points) points.push_back(centre + p * unit);
        const float alpha = (active ? 0.75f : 0.5f) * (0.35f + 0.65f * line.nearness);
        dl->AddPolyline(points.data(), static_cast<int>(points.size()), fadeColor(k_lineColor, alpha), 0, 1.5f * s);
        // Particles at equal times apart, so they bunch up where the flow is slow.
        const double phase = std::fmod(time, k_period);
        for (double t = phase; t < line.times.back(); t += k_period) {
            const auto after = std::ranges::upper_bound(line.times, static_cast<float>(t));
            if (after == line.times.begin() || after == line.times.end()) continue;
            const auto i = static_cast<std::size_t>(after - line.times.begin());
            const float f = (static_cast<float>(t) - line.times[i - 1]) / std::max(line.times[i] - line.times[i - 1], 1e-6f);
            dl->AddCircleFilled(points[i - 1] + (points[i] - points[i - 1]) * f, (1.4f + 1.2f * line.nearness) * s, fadeColor(IM_COL32(255, 255, 255, 255), 0.3f + 0.6f * line.nearness));
        }
    };
    const float radius = k_bodyRadius * unit;
    if (sphere) {
        for (const Line& line : lines) {
            if (line.behind) drawLine(line);
        }
        // A shaded ball: ever smaller, lighter discs towards the light.
        constexpr int discs = 72;
        for (int i = 0; i < discs; ++i) {
            const float t = static_cast<float>(i) / (discs - 1);
            const float r = radius * (1.0f - 0.92f * t);
            const ImVec2 towardsLight(-0.34f * radius * t, -0.40f * radius * t);
            const auto shade = [t](float dark, float light) { return static_cast<int>(dark + (light - dark) * t * (2.0f - t)); };
            dl->AddCircleFilled(centre + towardsLight, r, IM_COL32(shade(42, 170), shade(66, 205), shade(120, 255), 255), 64);
        }
        for (const Line& line : lines) {
            if (!line.behind) drawLine(line);
        }
    } else {
        for (const Line& line : lines) drawLine(line);
        dl->AddCircleFilled(centre, radius, k_panelFillColor, 64);
        dl->AddCircle(centre, radius, k_panelColor, 64, 2.0f * s);
    }
    dl->PopClipRect();
    dl->AddRect(min, max, active ? k_lineColor : IM_COL32(60, 66, 84, 255), 12.0f * s, 0, (active ? 2.0f : 1.0f) * s);

    ImFont* font = ImGui::GetFont();
    const float base = ImGui::GetFontSize();
    dl->AddText(font, 1.55f * base, ImVec2(min.x + 20.0f * s, pictureMax.y + 8.0f * s), k_titleColor, title);
    dl->AddText(font, base, ImVec2(min.x + 20.0f * s, pictureMax.y + 42.0f * s), k_textColor, text, nullptr, size.x - 40.0f * s);
    const ImVec2 keySize = ImGui::CalcTextSize(key);
    dl->AddText(ImVec2(max.x - 20.0f * s - keySize.x, pictureMax.y + 15.0f * s), k_textColor, key);
    return clicked;
}

StartActions StartView::draw(double time) {
    StartActions actions;
    const ImGuiViewport* viewport = ImGui::GetMainViewport();
    ImGui::SetNextWindowPos(viewport->WorkPos);
    ImGui::SetNextWindowSize(viewport->WorkSize);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
    ImGui::Begin("##start", nullptr,
                 ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings |
                     ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoBringToFrontOnFocus);
    ImGui::PopStyleVar();
    const float s = uiScale();
    const ImVec2 window = viewport->WorkSize;
    const float base = ImGui::GetStyle().FontSizeBase;

    // Two cards side by side, as large as the window allows.
    const float gap = 28.0f * s;
    const float headerHeight = 120.0f * s;
    const float footerHeight = 70.0f * s;
    const float cardWidth = std::clamp(0.5f * (window.x - 3.0f * gap), 160.0f * s, 520.0f * s);
    const float cardHeight = std::clamp(window.y - headerHeight - footerHeight - gap, 220.0f * s, 0.86f * cardWidth);
    const float top = std::max(0.5f * (window.y - headerHeight - cardHeight - footerHeight), 0.0f);

    ImGui::SetCursorPosY(top + 14.0f * s);
    centredText("Potential Flow Lab", 2.3f * base, k_titleColor, 0.5f * window.x);
    centredText("Build a flow from elementary solutions. Which kind?", 1.1f * base, k_textColor, 0.5f * window.x);

    const float left = 0.5f * (window.x - 2.0f * cardWidth - gap);
    const ImVec2 card(cardWidth, cardHeight);
    ImGui::SetCursorPos(ImVec2(left, top + headerHeight));
    if (drawCard("##2d", "2D flow", "The full program: cylinders, airfoils, panel bodies, dye, forces, recordings and checks.",
                 "press 2", card, m_flat, false, time)) {
        actions.start2d = true;
    }
    ImGui::SetCursorPos(ImVec2(left + cardWidth + gap, top + headerHeight));
    if (drawCard("##3d", "3D flow", "Wings, spheres, Rankine bodies and walls in space, with a camera to look at them from any side.",
                 "press 3", card, m_solid, true, time)) {
        actions.start3d = true;
    }

    const ImVec2 button(190.0f * s, 34.0f * s);
    const float spacing = 12.0f * s;
    ImGui::SetCursorPos(ImVec2(0.5f * (window.x - 3.0f * button.x - 2.0f * spacing), top + headerHeight + cardHeight + 24.0f * s));
    if (ImGui::Button("Open a scene file...", button)) actions.openFile = true;
    ImGui::SetItemTooltip("2D or 3D: the file opens in the mode it was saved from.");
    ImGui::SameLine(0.0f, spacing);
    if (ImGui::Button("User guide", button)) actions.helpGuide = true;
    ImGui::SameLine(0.0f, spacing);
    if (ImGui::Button("Quit", button)) actions.quit = true;

    if (!ImGui::GetIO().WantTextInput) {
        if (ImGui::IsKeyPressed(ImGuiKey_2, false) || ImGui::IsKeyPressed(ImGuiKey_Keypad2, false)) actions.start2d = true;
        if (ImGui::IsKeyPressed(ImGuiKey_3, false) || ImGui::IsKeyPressed(ImGuiKey_Keypad3, false)) actions.start3d = true;
        if (ImGui::Shortcut(ImGuiMod_Ctrl | ImGuiKey_O, ImGuiInputFlags_RouteGlobal)) actions.openFile = true;
        if (ImGui::Shortcut(ImGuiKey_F1, ImGuiInputFlags_RouteGlobal)) actions.helpGuide = true;
    }
    ImGui::End();
    return actions;
}

} // namespace pfl
