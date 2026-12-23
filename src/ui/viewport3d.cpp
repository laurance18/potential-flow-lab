#define IMGUI_DEFINE_MATH_OPERATORS
#include "ui/viewport3d.hpp"

#include "core3d/mesh.hpp"
#include "ui/style.hpp"

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <string>
#include <variant>
#include <vector>

namespace pfl::flow3d {
namespace {

constexpr float k_pickRadius = 14.0f; // pixels
constexpr float k_clickSlop = 4.0f;   // a press that moves farther than this is a drag
// The arrows an element is dragged by, in pixels at 96 dpi from its centre.
constexpr double k_axisGap = 14.0;
constexpr double k_axisArrow = 62.0;
constexpr float k_shortestArrow = 14.0f;
constexpr ImU32 k_labelColor = IM_COL32(190, 194, 206, 255);
constexpr ImU32 k_selectedColor = IM_COL32(255, 210, 90, 255);
constexpr std::array<ImU32, 3> k_axisColors = {IM_COL32(240, 110, 100, 255), IM_COL32(120, 210, 120, 255),
                                               IM_COL32(110, 160, 255, 255)};

float distance(ImVec2 a, ImVec2 b) { return std::hypot(a.x - b.x, a.y - b.y); }

// Where world points are on screen.
struct Projector {
    const Camera& camera;
    ImVec2 pos;
    ImVec2 size;

    std::optional<ImVec2> operator()(Vec3 p) const {
        const std::optional<ScreenPoint> s = project(camera, p, size.x, size.y);
        if (!s) return std::nullopt;
        return ImVec2(pos.x + static_cast<float>(s->x), pos.y + static_cast<float>(s->y));
    }
};

// A spacing of 1, 2 or 5 times a power of ten that gives about five ticks over `range`.
double tickSpacing(double range) {
    const double raw = range / 5.0;
    const double power = std::pow(10.0, std::floor(std::log10(raw)));
    const double lead = raw / power;
    return power * (lead < 1.5 ? 1.0 : lead < 3.5 ? 2.0 : lead < 7.5 ? 5.0 : 10.0);
}

void drawCentredText(ImDrawList* dl, ImVec2 centre, ImU32 colour, const std::string& text) {
    const ImVec2 size = ImGui::CalcTextSize(text.c_str());
    dl->AddText(centre - size * 0.5f, colour, text.c_str());
}

// Numbers along one edge of the box per axis: the lowest edge on screen for x and y, the leftmost for z.
void drawAxisLabels(ImDrawList* dl, const Box3& box, const Projector& onScreen) {
    const std::optional<ImVec2> middle = onScreen(box.center());
    if (!middle) return;
    const double lo[3] = {box.min.x, box.min.y, box.min.z};
    const double hi[3] = {box.max.x, box.max.y, box.max.z};
    for (int axis = 0; axis < 3; ++axis) {
        const int b = (axis + 1) % 3;
        const int c = (axis + 2) % 3;
        std::array<Vec3, 2> edge;
        float best = -FLT_MAX;
        for (int corner = 0; corner < 4; ++corner) {
            double p[3];
            p[b] = (corner & 1) != 0 ? hi[b] : lo[b];
            p[c] = (corner & 2) != 0 ? hi[c] : lo[c];
            p[axis] = lo[axis];
            const Vec3 start{p[0], p[1], p[2]};
            p[axis] = hi[axis];
            const Vec3 end{p[0], p[1], p[2]};
            const std::optional<ImVec2> m = onScreen((start + end) * 0.5);
            if (!m) continue;
            const float score = axis == 2 ? -m->x : m->y;
            if (score > best) {
                best = score;
                edge = {start, end};
            }
        }
        const std::optional<ImVec2> a = onScreen(edge[0]);
        const std::optional<ImVec2> z = onScreen(edge[1]);
        if (best == -FLT_MAX || !a || !z) continue;
        const float edgeLength = distance(*a, *z);
        if (edgeLength < 60.0f * uiScale()) continue; // seen end on

        // Away from the box, at right angles to the edge.
        ImVec2 out((*a - *z).y, (*z - *a).x);
        out = out / edgeLength;
        const ImVec2 side = (*a + *z) * 0.5f - *middle;
        if (out.x * side.x + out.y * side.y < 0.0f) out = out * -1.0f;

        const double range = hi[axis] - lo[axis];
        const double step = tickSpacing(range);
        const float offset = 16.0f * uiScale();
        for (double value = std::ceil(lo[axis] / step - 1e-6) * step; value <= hi[axis] + 1e-6 * step; value += step) {
            const double t = (value - lo[axis]) / range;
            const std::optional<ImVec2> p = onScreen(edge[0] + (edge[1] - edge[0]) * t);
            if (!p) continue;
            dl->AddLine(*p, *p + out * (5.0f * uiScale()), k_labelColor, uiScale());
            drawCentredText(dl, *p + out * offset, k_labelColor, std::format("{:.4g}", std::abs(value) < 1e-9 * range ? 0.0 : value));
        }
        constexpr const char* names[3] = {"x", "y", "z"};
        drawCentredText(dl, (*a + *z) * 0.5f + out * (2.3f * offset), k_axisColors[static_cast<std::size_t>(axis)], names[axis]);
    }
}

// A small compass in the corner: which way x, y and z point.
void drawCompass(ImDrawList* dl, const Camera& camera, ImVec2 centre) {
    const float length3 = 26.0f * uiScale();
    const std::array<Vec3, 3> axes = {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}};
    std::array<std::size_t, 3> order = {0, 1, 2}; // farthest first
    std::ranges::sort(order, {}, [&](std::size_t i) { return dot(axes[i], camera.backward()); });
    constexpr const char* names[3] = {"x", "y", "z"};
    for (const std::size_t i : order) {
        const ImVec2 tip = centre + ImVec2(static_cast<float>(dot(axes[i], camera.right())), -static_cast<float>(dot(axes[i], camera.up()))) * length3;
        dl->AddLine(centre, tip, k_axisColors[i], 2.0f * uiScale());
        drawCentredText(dl, centre + (tip - centre) * 1.4f, k_axisColors[i], names[i]);
    }
}

// An arrow from a to b, if it is long enough on screen to have a direction.
void drawArrow(ImDrawList* dl, ImVec2 a, ImVec2 b, ImU32 colour) {
    const float l = distance(a, b);
    const float s = uiScale();
    if (l < 3.0f * s) return;
    dl->AddLine(a, b, colour, 2.0f * s);
    drawArrowHead(dl, b + (b - a) * (4.0f * s / l), (b - a) / l, 9.0f * s, colour);
}

ImU32 elementColor(const SceneElement& element) {
    switch (kindOf(element)) {
    case ElementKind::Source: return std::get<PointSource>(element).strength < 0.0 ? k_sinkColor : k_sourceColor;
    case ElementKind::Doublet: return k_doubletColor;
    case ElementKind::Wall: return k_wallColor;
    case ElementKind::Wing: return k_sheetColor;
    case ElementKind::Body: return k_solidBodyColor;
    case ElementKind::VortexLine:
    case ElementKind::VortexRing: return k_vortexColor;
    case ElementKind::Uniform: break;
    }
    return k_uniformColor;
}

// The marker of an element at `at`; `arrow` is the world length of a direction arrow.
void drawMarker(ImDrawList* dl, const SceneElement& element, ImVec2 at, const Projector& onScreen, double arrow, float alpha) {
    const float s = uiScale();
    const ImU32 colour = fadeColor(elementColor(element), alpha);
    const ImU32 dark = fadeColor(IM_COL32(15, 16, 20, 255), alpha);
    if (const auto* source = std::get_if<PointSource>(&element)) {
        dl->AddCircleFilled(at, 7.0f * s, dark);
        dl->AddCircleFilled(at, 5.5f * s, colour);
        dl->AddLine(at - ImVec2(3.0f * s, 0.0f), at + ImVec2(3.0f * s, 0.0f), dark, 1.6f * s);
        if (source->strength >= 0.0) dl->AddLine(at - ImVec2(0.0f, 3.0f * s), at + ImVec2(0.0f, 3.0f * s), dark, 1.6f * s);
    } else if (const auto* doublet = std::get_if<PointDoublet>(&element)) {
        if (const auto tip = onScreen(doublet->position + doublet->axis.unit() * arrow)) drawArrow(dl, at, *tip, colour);
        dl->AddCircleFilled(at, 7.0f * s, dark);
        dl->AddCircle(at, 5.5f * s, colour, 0, 2.2f * s);
    } else if (kindOf(element) == ElementKind::VortexLine || kindOf(element) == ElementKind::VortexRing) {
        const auto* line = std::get_if<VortexLine>(&element);
        const auto* ring = std::get_if<VortexRing>(&element);
        const Vec3 axis = line != nullptr ? line->axis.unit() : ring->axis.unit();
        const double circulation = line != nullptr ? line->circulation : ring->circulation;
        if (const auto tip = onScreen(*anchorPoint(element) + axis * arrow)) drawArrow(dl, at, *tip, colour);
        dl->AddCircleFilled(at, 8.0f * s, dark);
        // The way it turns, seen from here.
        drawVortexGlyph(dl, at, 5.5f * s, (circulation >= 0.0) == (dot(axis, onScreen.camera.backward()) < 0.0), colour);
    } else if (std::holds_alternative<Wing>(element)) {
        const std::array<ImVec2, 4> diamond = {at + ImVec2(0.0f, -6.5f * s), at + ImVec2(6.5f * s, 0.0f), at + ImVec2(0.0f, 6.5f * s), at + ImVec2(-6.5f * s, 0.0f)};
        dl->AddConvexPolyFilled(diamond.data(), 4, dark);
        dl->AddPolyline(diamond.data(), 4, colour, ImDrawFlags_Closed, 1.8f * s);
    } else if (std::holds_alternative<Body>(element)) {
        dl->AddEllipseFilled(at, ImVec2(9.0f * s, 5.5f * s), dark);
        dl->AddEllipse(at, ImVec2(8.0f * s, 4.5f * s), colour, 0.0f, 0, 1.8f * s);
    } else if (const auto* wall = std::get_if<SymmetryPlane>(&element)) {
        if (const auto tip = onScreen(wall->point + wall->normal.unit() * arrow)) drawArrow(dl, at, *tip, colour);
        dl->AddRectFilled(at - ImVec2(4.5f * s, 4.5f * s), at + ImVec2(4.5f * s, 4.5f * s), dark);
        dl->AddRect(at - ImVec2(4.5f * s, 4.5f * s), at + ImVec2(4.5f * s, 4.5f * s), colour, 0.0f, 0, 1.8f * s);
    }
}

// A vertical colour scale with its lower right corner at `corner`. Returns its width.
template <typename ColorFn>
float drawColorScale(ImDrawList* dl, ImVec2 corner, const char* title, double low, double high, ColorFn color) {
    const float s = uiScale();
    const ImVec2 bar(12.0f * s, 130.0f * s);
    const float width = 74.0f * s;
    const ImVec2 origin = corner - ImVec2(width, bar.y + 34.0f * s);
    dl->AddRectFilled(origin, corner, IM_COL32(14, 15, 20, 230), 5.0f * s);
    dl->AddText(origin + ImVec2(9.0f * s, 5.0f * s), k_labelColor, title);
    const ImVec2 top = origin + ImVec2(9.0f * s, 26.0f * s);
    constexpr int steps = 48;
    for (int i = 0; i < steps; ++i) {
        const double value = high + (low - high) * (i + 0.5) / steps;
        dl->AddRectFilled(top + ImVec2(0.0f, bar.y * static_cast<float>(i) / steps),
                          top + ImVec2(bar.x, bar.y * static_cast<float>(i + 1) / steps), color(value));
    }
    for (int i = 0; i <= 2; ++i) {
        const double value = high + (low - high) * 0.5 * i;
        dl->AddText(top + ImVec2(bar.x + 6.0f * s, bar.y * 0.5f * static_cast<float>(i) - 0.5f * ImGui::GetFontSize()), k_labelColor,
                    std::format("{:.3g}", value + 0.0).c_str());
    }
    return width;
}

// Something in the view to take hold of: from `a` to `b` on screen (the same point for a marker).
struct HandleShape {
    ViewportState::Drag drag;
    ImVec2 a;
    ImVec2 b;
    float reach = 0.0f; // how near the mouse has to be, in pixels
    ImU32 colour = 0;
};

float distanceToSegment(ImVec2 p, ImVec2 a, ImVec2 b) {
    const ImVec2 d = b - a;
    const float l2 = d.x * d.x + d.y * d.y;
    const float t = l2 > 0.0f ? std::clamp(((p.x - a.x) * d.x + (p.y - a.y) * d.y) / l2, 0.0f, 1.0f) : 0.0f;
    return distance(p, a + d * t);
}

// An arrow from `centre` along `axis`, about k_axisArrow pixels long. None where the axis is seen end on.
std::optional<HandleShape> axisHandle(Vec3 centre, Vec3 axis, ImU32 colour, const Projector& onScreen) {
    const float s = uiScale();
    const double unit = pixelSize(onScreen.camera, centre, onScreen.size.y) * s;
    const std::optional<ImVec2> a = onScreen(centre + axis * (k_axisGap * unit));
    const std::optional<ImVec2> b = onScreen(centre + axis * (k_axisArrow * unit));
    if (!a || !b || distance(*a, *b) < k_shortestArrow * s) return std::nullopt;
    HandleShape shape{.drag = {}, .a = *a, .b = *b, .reach = 7.0f * s, .colour = colour};
    shape.drag.axis = axis;
    shape.drag.start = centre;
    return shape;
}

// The handles in the order they are tried.
std::vector<HandleShape> collectHandles(Scene& scene, std::optional<std::size_t> selected, double arrow, const Projector& onScreen) {
    using Handle = ViewportState::Handle;
    const float s = uiScale();
    std::vector<HandleShape> handles;
    for (std::size_t i = 0; i < scene.rakes.size(); ++i) {
        for (const Handle end : {Handle::RakeStart, Handle::RakeEnd}) {
            const Vec3 p = end == Handle::RakeStart ? scene.rakes[i].start : scene.rakes[i].end;
            const std::optional<ImVec2> at = onScreen(p);
            if (!at) continue;
            HandleShape shape{.drag = {}, .a = *at, .b = *at, .reach = 9.0f * s, .colour = dyeColor(i)};
            shape.drag.handle = end;
            shape.drag.index = i;
            shape.drag.start = p;
            handles.push_back(shape);
        }
    }
    if (selected && *selected < scene.elements.size()) {
        SceneElement& element = scene.elements[*selected];
        if (const std::optional<Vec3> anchor = anchorPoint(element)) {
            if (const Direction* direction = elementDirection(element)) {
                if (const auto tip = onScreen(*anchor + direction->unit() * arrow)) {
                    HandleShape shape{.drag = {}, .a = *tip, .b = *tip, .reach = 9.0f * s, .colour = elementColor(element)};
                    shape.drag.handle = Handle::Direction;
                    shape.drag.index = *selected;
                    handles.push_back(shape);
                }
            }
            const std::array<Vec3, 3> axes = {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}};
            for (std::size_t i = 0; i < 3; ++i) {
                if (std::optional<HandleShape> shape = axisHandle(*anchor, axes[i], k_axisColors[i], onScreen)) {
                    shape->drag.index = *selected;
                    handles.push_back(*shape);
                }
            }
        }
    }
    if (scene.view.slice.show) {
        // On the edge of the slice, out of the way of what is in the middle.
        const SliceSettings& slice = scene.view.slice;
        const Vec3 size = scene.view.box.size();
        const Vec3 edge = slice.axis == SliceAxis::Z ? Vec3{0.0, -0.5 * size.y, 0.0} : Vec3{0.0, 0.0, 0.5 * size.z};
        const Vec3 centre = sliceCentre(slice, scene.view.box) + edge;
        if (std::optional<HandleShape> shape = axisHandle(centre, sliceNormal(slice.axis), k_labelColor, onScreen)) {
            shape->drag.handle = Handle::Slice;
            shape->a = *onScreen(centre) * 2.0f - shape->b; // both ways
            handles.push_back(*shape);
        }
    }
    for (std::size_t i = 0; i < scene.rakes.size(); ++i) {
        const DyeRake& rake = scene.rakes[i];
        const std::optional<ImVec2> a = onScreen(rake.start);
        const std::optional<ImVec2> b = onScreen(rake.end);
        if (!a || !b) continue;
        HandleShape shape{.drag = {}, .a = *a, .b = *b, .reach = 5.0f * s, .colour = dyeColor(i)};
        shape.drag.handle = Handle::Rake;
        shape.drag.index = i;
        shape.drag.start = rake.start;
        handles.push_back(shape);
    }
    return handles;
}

bool isRake(ViewportState::Handle handle) {
    using Handle = ViewportState::Handle;
    return handle == Handle::Rake || handle == Handle::RakeStart || handle == Handle::RakeEnd;
}

bool sameHandle(const ViewportState::Drag& a, const ViewportState::Drag& b) {
    return a.handle == b.handle && a.index == b.index && a.axis == b.axis;
}

const char* handleHint(const ViewportState::Drag& drag) {
    using Handle = ViewportState::Handle;
    switch (drag.handle) {
    case Handle::Slice: return "Drag to move the slice";
    case Handle::Direction: return "Drag to turn the axis";
    case Handle::Rake: return "Dye rake: drag to move it across the view; Delete removes it";
    case Handle::RakeStart:
    case Handle::RakeEnd: return "Dye rake: drag its end across the view; Delete removes the rake";
    case Handle::Element: break;
    }
    if (!drag.axis) return "";
    return drag.axis->x != 0.0 ? "Drag along x" : drag.axis->y != 0.0 ? "Drag along y" : "Drag along z";
}

// Applies the mouse to what it holds.
void applyDrag(const ViewportState::Drag& drag, const Ray& ray, Scene& scene, double arrow, ViewportResult& result) {
    using Handle = ViewportState::Handle;
    if (drag.handle == Handle::Direction) {
        if (drag.index >= scene.elements.size()) return;
        SceneElement& element = scene.elements[drag.index];
        Direction* direction = elementDirection(element);
        const std::optional<Vec3> anchor = anchorPoint(element);
        if (direction == nullptr || !anchor) return;
        *direction = Direction::of(onSphere(ray, *anchor, arrow, direction->unit()));
        result.edited = true;
        return;
    }
    Vec3 p = drag.start;
    if (drag.axis) {
        const std::optional<double> along = alongAxis(ray, drag.start, *drag.axis);
        if (!along) return;
        p += *drag.axis * *along - (drag.grabbed - drag.start);
    } else {
        p += onViewPlane(scene.view.camera, ray, drag.start) - drag.grabbed;
    }
    if (!isFinite(p)) return;
    if (drag.handle == Handle::Slice) {
        SliceSettings& slice = scene.view.slice;
        slice.position = dot(p, sliceNormal(slice.axis));
        slice.position = slicePosition(slice, scene.view.box);
        result.sliceMoved = true;
    } else if (isRake(drag.handle)) {
        if (drag.index >= scene.rakes.size()) return;
        DyeRake& rake = scene.rakes[drag.index];
        if (drag.handle != Handle::RakeEnd) {
            const Vec3 moved = p - rake.start;
            rake.start = p;
            if (drag.handle == Handle::Rake) rake.end += moved;
        } else {
            rake.end = p;
        }
        result.rakeEdited = true;
    } else if (drag.index < scene.elements.size()) {
        moveTo(scene.elements[drag.index], p);
        result.edited = true;
    }
}

void drawViewButtons(ImVec2 pos, Scene& scene, double aspect) {
    const float s = uiScale();
    ImGui::SetCursorScreenPos(pos + ImVec2(10.0f * s, 10.0f * s));
    ImGui::BeginGroup();
    const auto button = [&](const char* label, StandardView which, const char* help) {
        if (ImGui::Button(label)) setStandardView(scene.view, which, aspect);
        ImGui::SetItemTooltip("%s", help);
        ImGui::SameLine(0.0f, 4.0f * s);
    };
    button("3D", StandardView::Perspective, "Three-quarter view in perspective");
    button("Front", StandardView::Front, "Look along +y: x to the right, z up");
    button("Side", StandardView::Side, "Look along +x, with the default stream: y to the left, z up");
    button("Top", StandardView::Top, "Look straight down: x to the right, y up");
    if (ImGui::Button("Fit")) scene.view.camera.frame(scene.view.box, aspect);
    ImGui::SetItemTooltip("Show the whole region from the current direction");
    ImGui::SameLine(0.0f, 10.0f * s);
    bool perspective = !scene.view.camera.orthographic;
    if (ImGui::Checkbox("Perspective", &perspective)) scene.view.camera.orthographic = !perspective;
    ImGui::EndGroup();
}

} // namespace

void setStandardView(ViewSettings& view, StandardView which, double aspect) {
    constexpr double quarter = 0.5 * std::numbers::pi;
    const Camera standard;
    Camera& camera = view.camera;
    camera.orthographic = which != StandardView::Perspective;
    switch (which) {
    case StandardView::Perspective:
        camera.azimuth = standard.azimuth;
        camera.elevation = standard.elevation;
        break;
    case StandardView::Front:
        camera.azimuth = -quarter;
        camera.elevation = 0.0;
        break;
    case StandardView::Side:
        camera.azimuth = std::numbers::pi;
        camera.elevation = 0.0;
        break;
    case StandardView::Top:
        camera.azimuth = -quarter;
        camera.elevation = quarter;
        break;
    }
    camera.frame(view.box, aspect);
}

ViewportResult drawViewport(ImVec2 pos, ImVec2 size, Scene& scene, const FlowModel& model, const ViewportContent& content,
                            ViewportState& state) {
    ViewportResult result;
    result.position = pos;
    result.size = size;
    const float s = uiScale();
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
    constexpr ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings |
                                       ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoBringToFrontOnFocus |
                                       ImGuiWindowFlags_NoScrollWithMouse;
    ImGui::Begin("##viewport3d", nullptr, flags);
    ImGui::PopStyleVar(2);

    Camera& camera = scene.view.camera;
    const double aspect = static_cast<double>(size.x) / std::max(size.y, 1.0f);
    ImDrawList* dl = ImGui::GetWindowDrawList();
    if (content.picture != 0) dl->AddImage(content.picture, pos, pos + size, ImVec2(0.0f, 1.0f), ImVec2(1.0f, 0.0f));

    // The mouse. The buttons drawn later lie over this one.
    ImGui::SetNextItemAllowOverlap();
    ImGui::InvisibleButton("##canvas", size, ImGuiButtonFlags_MouseButtonLeft | ImGuiButtonFlags_MouseButtonRight | ImGuiButtonFlags_MouseButtonMiddle);
    const bool hovered = ImGui::IsItemHovered();
    const ImGuiIO& io = ImGui::GetIO();
    const double arrow = 0.075 * scene.view.box.diagonal();
    const Projector onScreen{camera, pos, size};
    const Ray ray = rayThrough(camera, {io.MousePos.x - pos.x, io.MousePos.y - pos.y}, size.x, size.y);

    // The marker, and otherwise the handle, under the mouse.
    std::optional<std::size_t> under;
    float nearest = k_pickRadius * s;
    for (std::size_t i = 0; hovered && i < scene.elements.size(); ++i) {
        const std::optional<Vec3> anchor = anchorPoint(scene.elements[i]);
        const std::optional<ImVec2> at = anchor ? onScreen(*anchor) : std::nullopt;
        if (!at || distance(*at, io.MousePos) >= nearest) continue;
        nearest = distance(*at, io.MousePos);
        under = i;
    }
    std::vector<HandleShape> handles;
    if (content.handles) handles = collectHandles(scene, content.selected, arrow, onScreen);
    std::optional<std::size_t> handle;
    if (hovered && !under) {
        const auto hit = std::ranges::find_if(handles, [&](const HandleShape& h) { return distanceToSegment(io.MousePos, h.a, h.b) <= h.reach; });
        if (hit != handles.end()) handle = static_cast<std::size_t>(hit - handles.begin());
    }

    if (ImGui::IsItemActivated() && ImGui::IsMouseClicked(ImGuiMouseButton_Left) && !io.KeyShift) {
        state.drag.reset();
        if (under) {
            const Vec3 at = *anchorPoint(scene.elements[*under]);
            state.drag = {.handle = ViewportState::Handle::Element, .index = *under, .axis = std::nullopt, .start = at,
                          .grabbed = onViewPlane(camera, ray, at)};
        } else if (handle) {
            ViewportState::Drag drag = handles[*handle].drag;
            drag.grabbed = drag.axis ? drag.start + *drag.axis * alongAxis(ray, drag.start, *drag.axis).value_or(0.0)
                                     : onViewPlane(camera, ray, drag.start);
            state.drag = drag;
        }
    }
    if (ImGui::IsItemActive() && (io.MouseDelta.x != 0.0f || io.MouseDelta.y != 0.0f)) {
        const bool far = ImGui::IsMouseDragging(ImGuiMouseButton_Left, k_clickSlop * s);
        if (state.drag) {
            state.drag->moved = state.drag->moved || far;
            if (state.drag->moved) {
                applyDrag(*state.drag, ray, scene, arrow, result);
                if (result.edited) result.element = state.drag->index;
            }
        } else {
            const bool pan = ImGui::IsMouseDown(ImGuiMouseButton_Right) || ImGui::IsMouseDown(ImGuiMouseButton_Middle) || io.KeyShift;
            if (pan) camera.pan(io.MouseDelta.x, io.MouseDelta.y, size.y);
            else if (far) camera.orbit(io.MouseDelta.x, io.MouseDelta.y, size.y);
        }
    }
    if (hovered && io.MouseWheel != 0.0f) camera.zoom(io.MouseWheel);
    const bool dragged = state.drag && state.drag->moved;
    const bool click = ImGui::IsItemDeactivated() && ImGui::IsMouseReleased(ImGuiMouseButton_Left) && !dragged &&
                       distance(io.MouseClickedPos[0], io.MousePos) <= k_clickSlop * s;
    if (!ImGui::IsItemActive()) state.drag.reset();

    if (scene.view.showAxes) drawAxisLabels(dl, scene.view.box, onScreen);

    // Markers, the one under the mouse last.
    if (scene.view.showImages) {
        for (const SceneElement& image : model.images) {
            if (const auto at = onScreen(*anchorPoint(image))) drawMarker(dl, image, *at, onScreen, arrow, 0.35f);
        }
    }
    std::vector<std::optional<ImVec2>> positions(scene.elements.size());
    for (std::size_t i = 0; i < scene.elements.size(); ++i) {
        const std::optional<Vec3> anchor = anchorPoint(scene.elements[i]);
        if (anchor) positions[i] = onScreen(*anchor);
    }
    for (std::size_t i = 0; i < scene.elements.size(); ++i) {
        if (!positions[i]) continue;
        drawMarker(dl, scene.elements[i], *positions[i], onScreen, arrow, 1.0f);
        const bool selected = content.selected == i;
        if (selected || under == i) dl->AddCircle(*positions[i], 11.0f * s, k_selectedColor, 0, 2.0f * s);
        dl->AddText(*positions[i] + ImVec2(11.0f * s, 5.0f * s), selected ? k_selectedColor : k_labelColor, std::format("#{}", i + 1).c_str());
    }

    for (std::size_t i = 0; i < scene.rakes.size(); ++i) {
        const DyeRake& rake = scene.rakes[i];
        const std::optional<ImVec2> a = onScreen(rake.start);
        const std::optional<ImVec2> b = onScreen(rake.end);
        if (a && b) dl->AddLine(*a, *b, fadeColor(dyeColor(i), 0.7f), 1.6f * s);
        for (const Vec3 e : emitterPositions(rake)) {
            if (const auto at = onScreen(e)) dl->AddCircleFilled(*at, 2.6f * s, dyeColor(i));
        }
    }

    // The handles, where they are now that the mouse has moved them.
    if (content.handles) {
        for (const HandleShape& h : collectHandles(scene, content.selected, arrow, onScreen)) {
            const bool lit = state.drag ? state.drag->moved && sameHandle(*state.drag, h.drag) : handle && sameHandle(handles[*handle].drag, h.drag);
            const ImU32 colour = lit ? k_selectedColor : fadeColor(h.colour, 0.85f);
            if (h.drag.handle == ViewportState::Handle::Rake) {
                if (lit) dl->AddLine(h.a, h.b, colour, 4.0f * s);
                continue;
            }
            if (isRake(h.drag.handle)) {
                dl->AddCircle(h.a, 6.0f * s, colour, 0, (lit ? 3.0f : 1.8f) * s);
                continue;
            }
            if (h.drag.handle == ViewportState::Handle::Direction) {
                dl->AddCircle(h.a, 7.0f * s, colour, 0, 2.0f * s);
                continue;
            }
            const float l = distance(h.a, h.b);
            const ImVec2 along = (h.b - h.a) / std::max(l, 1.0f);
            dl->AddLine(h.a, h.b, colour, (lit ? 3.5f : 2.5f) * s);
            drawArrowHead(dl, h.b + along * (4.0f * s), along, 11.0f * s, colour);
            if (h.drag.handle == ViewportState::Handle::Slice) drawArrowHead(dl, h.a - along * (4.0f * s), along * -1.0f, 11.0f * s, colour);
        }
    }

    // Uniform flows have no position: a line of text and an arrow each, below the view buttons.
    float y = pos.y + 58.0f * s;
    for (std::size_t i = 0; i < scene.elements.size(); ++i) {
        const auto* uniform = std::get_if<UniformFlow>(&scene.elements[i]);
        if (uniform == nullptr) continue;
        const Vec3 d = uniform->direction.unit();
        const ImVec2 centre(pos.x + 32.0f * s, y);
        const ImVec2 half(17.0f * s * static_cast<float>(dot(d, camera.right())), -17.0f * s * static_cast<float>(dot(d, camera.up())));
        dl->AddCircleFilled(centre, 21.0f * s, IM_COL32(14, 15, 20, 170));
        drawArrow(dl, centre - half, centre + half * 0.6f, k_uniformColor);
        const std::string text = std::format("#{}  {}", i + 1, describe(*uniform));
        dl->AddText(ImVec2(centre.x + 30.0f * s, y - 0.5f * ImGui::GetFontSize()), content.selected == i ? k_selectedColor : k_labelColor, text.c_str());
        const ImVec2 to(centre.x + 30.0f * s + ImGui::CalcTextSize(text.c_str()).x, y + 21.0f * s);
        if (hovered && ImGui::IsMouseHoveringRect(centre - ImVec2(21.0f * s, 21.0f * s), to)) under = i;
        y += 46.0f * s;
    }

    if (hovered && scene.view.slice.show) result.probe = hitSlice(ray.origin, ray.direction, scene.view.box, scene.view.slice);
    if (hovered && !ImGui::IsAnyItemActive()) {
        if (handle) {
            const ViewportState::Drag& h = handles[*handle].drag;
            ImGui::SetTooltip("%s", handleHint(h));
            if (isRake(h.handle) && !io.WantTextInput && ImGui::IsKeyPressed(ImGuiKey_Delete, false)) result.removeRake = h.index;
        } else if (under) {
            ImGui::SetTooltip("#%zu  %s\n%s", *under + 1, kindName(kindOf(scene.elements[*under])), describe(scene.elements[*under]).c_str());
        } else if (scene.view.showStagnationPoints) {
            for (const StagnationPoint& p : content.stagnationPoints) {
                const auto at = onScreen(p.position);
                if (!at || distance(*at, io.MousePos) > k_pickRadius * s) continue;
                ImGui::SetTooltip("Stagnation point (V = 0, Cp = 1)\n(%.4g, %.4g, %.4g)", p.position.x + 0.0, p.position.y + 0.0, p.position.z + 0.0);
                break;
            }
        }
    }
    if (click) {
        result.clicked = true;
        result.element = under;
    }

    drawCompass(dl, camera, ImVec2(pos.x + 46.0f * s, pos.y + size.y - 46.0f * s));
    ImVec2 corner = pos + size - ImVec2(12.0f * s, 12.0f * s);
    if (content.speedScale > 0.0) {
        const double top = content.speedScale;
        corner.x -= drawColorScale(dl, corner, "|V|", 0.0, top, [top](double v) { return speedColor(v / top); }) + 8.0f * s;
    }
    if (content.disturbanceScale > 0.0) {
        const double top = content.disturbanceScale;
        corner.x -= drawColorScale(dl, corner, "|V−V∞|", 0.0, top, [top](double v) { return speedColor(v / top); }) + 8.0f * s;
    }
    if (content.loadingScale > 0.0) {
        const double top = content.loadingScale;
        const double bottom = content.negativeLoading ? -top : 0.0;
        corner.x -= drawColorScale(dl, corner, "ΔCp", bottom, top, [top](double v) { return loadingColor(v, top); }) + 8.0f * s;
    }
    if (content.lowestCp) {
        const double lowest = *content.lowestCp;
        drawColorScale(dl, corner, "Cp", lowest, 1.0, [lowest](double cp) { return pressureColor(cp, lowest); });
    }
    if (scene.elements.empty()) {
        const float middle = pos.y + 0.5f * size.y;
        drawCentredText(dl, ImVec2(pos.x + 0.5f * size.x, middle), IM_COL32(225, 228, 236, 255), "An empty scene.");
        drawCentredText(dl, ImVec2(pos.x + 0.5f * size.x, middle + 1.5f * ImGui::GetFontSize()), k_labelColor,
                        "Add a uniform flow and a body or a wing with the toolbar on the left, or pick a scene from the Examples menu.");
    }
    if (content.viewButtons) drawViewButtons(pos, scene, aspect);
    ImGui::End();
    return result;
}

} // namespace pfl::flow3d
