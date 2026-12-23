#include "ui/sweep_window3d.hpp"

#include "ui/style.hpp"

#include <imgui.h>
#include <implot.h>

#include <algorithm>
#include <array>
#include <cfloat>
#include <chrono>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <tuple>
#include <utility>

namespace pfl::flow3d {
namespace {

constexpr double k_degrees = 180.0 / std::numbers::pi;
constexpr double k_nan = std::numeric_limits<double>::quiet_NaN();
constexpr double k_frameBudget = 0.02; // seconds of calculating per frame, so that the window stays responsive
constexpr int k_maxSteps = 501;
constexpr double k_smallestRange = 0.05; // of the vertical axis, relative to the values on it

// Angles are shown in degrees and shares in percent.
double displayScale(const ElementParameter& p) { return p.kind == ParameterKind::Angle ? k_degrees : p.kind == ParameterKind::Share ? 100.0 : 1.0; }
const char* unitOf(const ElementParameter& p) { return p.kind == ParameterKind::Angle ? "°" : p.kind == ParameterKind::Share ? "%" : ""; }
double toDisplay(const ElementParameter& p, double value) { return value * displayScale(p); }
double fromDisplay(const ElementParameter& p, double value) { return value / displayScale(p); }

std::string formatValue(const ElementParameter& p, double value) {
    return std::format("{:.4g}{}", toDisplay(p, value) + 0.0, unitOf(p));
}

// What the plot can show, of every wing or of every body.
struct Quantity {
    const char* name;
    const char* axis;
    double (*ofWing)(const WingLoads&);
    double (*ofBody)(const SweepBody&);
    bool againstLift; // instead of the parameter
};
constexpr std::array k_quantities = {
    Quantity{"Lift C_L", "C_L", [](const WingLoads& w) { return w.lift; }, nullptr, false},
    Quantity{"Induced drag C_Di", "C_Di", [](const WingLoads& w) { return w.inducedDrag; }, nullptr, false},
    Quantity{"Drag polar: C_Di against C_L", "C_Di", [](const WingLoads& w) { return w.inducedDrag; }, nullptr, true},
    Quantity{"Pitching moment C_m", "C_m", [](const WingLoads& w) { return w.moment; }, nullptr, false},
    Quantity{"Side force C_Y", "C_Y", [](const WingLoads& w) { return w.sideForce; }, nullptr, false},
    Quantity{"Span efficiency e", "e", [](const WingLoads& w) { return w.inducedDrag > 0.0 ? w.spanEfficiency() : k_nan; }, nullptr, false},
    Quantity{"Bodies: highest |V| / V∞", "max |V| / V∞", nullptr, [](const SweepBody& b) { return b.maxSpeed; }, false},
    Quantity{"Bodies: lowest Cp", "min Cp", nullptr, [](const SweepBody& b) { return b.lowestCp; }, false},
    Quantity{"Bodies: length", "Length", nullptr, [](const SweepBody& b) { return b.closed ? length(b.rear - b.front) : k_nan; }, false},
    Quantity{"Solid bodies: C_L", "C_L", nullptr, [](const SweepBody& b) { return b.element ? b.loads.lift : k_nan; }, false},
    Quantity{"Solid bodies: C_D", "C_D", nullptr, [](const SweepBody& b) { return b.element ? b.loads.drag : k_nan; }, false},
    Quantity{"Solid bodies: pitching moment C_m", "C_m", nullptr, [](const SweepBody& b) { return b.element ? b.loads.moment : k_nan; }, false},
};

// The range to start with for a parameter that is now `value`.
std::pair<double, double> firstRange(ParameterKind kind, double value) {
    switch (kind) {
    case ParameterKind::Angle: return {value - 8.0 / k_degrees, value + 8.0 / k_degrees};
    case ParameterKind::Position: return {value - 1.0, value + 1.0};
    case ParameterKind::Share: return {0.05, 0.5};
    case ParameterKind::Speed:
    case ParameterKind::Strength:
    case ParameterKind::Length: break;
    }
    if (value == 0.0) return {0.0, 1.0};
    return {0.5 * value, 1.5 * value};
}

} // namespace

void SweepWindow::reset() {
    m_setup.reset();
    m_run.reset();
    m_playing = false;
}

bool SweepWindow::valid(const Scene& scene) const {
    return m_setup && findParameter(scene, m_setup->parameter) != nullptr && kindOf(scene.elements[m_setup->parameter.element]) == m_kind;
}

void SweepWindow::choose(const Scene& scene, ParameterRef ref) {
    const ElementParameter& parameter = *findParameter(scene, ref);
    SweepSetup setup = m_setup.value_or(SweepSetup{}); // keeps the steps, the duration and back and forth
    setup.parameter = ref;
    std::tie(setup.from, setup.to) = firstRange(parameter.kind, parameter.get(scene.elements[ref.element]));
    m_setup = setup;
    m_kind = kindOf(scene.elements[ref.element]);
    m_run.reset();
    m_playing = false;
}

std::string SweepWindow::description(const Scene& scene) const {
    if (!valid(scene)) return {};
    const ElementParameter& p = *findParameter(scene, m_setup->parameter);
    return std::format("{} from {} to {}", parameterName(scene, m_setup->parameter), formatValue(p, m_setup->from), formatValue(p, m_setup->to));
}

void SweepWindow::playOnce(double seconds) {
    if (!m_setup) return;
    m_playing = true;
    m_once = true;
    m_onceSeconds = seconds;
    m_time = 0.0;
}

bool SweepWindow::advance(Scene& scene, double dt) {
    if (!m_playing) return false;
    if (!valid(scene)) {
        m_playing = false;
        return false;
    }
    double f = 1.0; // how far it is from From to To
    if (m_once) {
        if (m_onceSeconds > 0.0) f = std::min(m_time / m_onceSeconds, 1.0);
        if (f >= 1.0) m_playing = false;
    } else if (m_setup->seconds > 0.0) {
        const double passes = m_time / m_setup->seconds;
        f = m_setup->backAndForth ? 1.0 - std::abs(std::fmod(passes, 2.0) - 1.0) : std::fmod(passes, 1.0);
    }
    m_time += dt;
    const ParameterRef ref = m_setup->parameter;
    const double value = m_setup->from + f * (m_setup->to - m_setup->from);
    if (findParameter(scene, ref)->get(scene.elements[ref.element]) == value) return false;
    std::optional<SceneElement> element = withParameter(scene, ref, value);
    if (!element) return false;
    scene.elements[ref.element] = std::move(*element);
    return true;
}

void SweepWindow::drawSetup(const Scene& scene) {
    ImGui::SetNextItemWidth(-FLT_MIN);
    if (ImGui::BeginCombo("##parameter", valid(scene) ? parameterName(scene, m_setup->parameter).c_str() : "Choose a parameter...", ImGuiComboFlags_HeightLarge)) {
        for (std::size_t i = 0; i < scene.elements.size(); ++i) {
            for (std::size_t p = 0; p < elementParameters(kindOf(scene.elements[i])).size(); ++p) {
                const ParameterRef ref{i, p};
                if (ImGui::Selectable(parameterName(scene, ref).c_str(), valid(scene) && m_setup->parameter == ref)) choose(scene, ref);
            }
        }
        ImGui::EndCombo();
    }
    if (!valid(scene)) return;
    SweepSetup& s = *m_setup;
    const ElementParameter& parameter = *findParameter(scene, s.parameter);
    const float width = 90.0f * uiScale();
    const char* format = parameter.kind == ParameterKind::Angle ? "%.4g°" : parameter.kind == ParameterKind::Share ? "%.4g%%" : "%.6g";
    const auto limit = [&](const char* label, double& value) {
        double shown = toDisplay(parameter, value);
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted(label);
        ImGui::SameLine();
        ImGui::SetNextItemWidth(width);
        if (!ImGui::InputDouble(std::format("##{}", label).c_str(), &shown, 0.0, 0.0, format) || !std::isfinite(shown)) return;
        value = fromDisplay(parameter, shown);
        m_run.reset();
    };
    limit("From", s.from);
    ImGui::SameLine();
    limit("To", s.to);

    if (ImGui::Button(m_playing ? "Stop" : "Play", ImVec2(width, 0.0f))) {
        m_playing = !m_playing;
        m_once = false;
        m_time = 0.0;
    }
    ImGui::SetItemTooltip("Move the parameter in the view; the flow follows. Stopping leaves it where it is.");
    ImGui::SameLine();
    float seconds = static_cast<float>(s.seconds);
    ImGui::SetNextItemWidth(width);
    if (ImGui::SliderFloat("##duration", &seconds, 1.0f, 30.0f, "%.1f s")) s.seconds = std::max(seconds, 0.1f);
    ImGui::SetItemTooltip("Seconds from From to To while playing");
    ImGui::SameLine();
    ImGui::Checkbox("Back and forth", &s.backAndForth);
}

void SweepWindow::drawResults(const Scene& scene) const {
    const std::vector<SweepSample>& samples = m_run->samples();
    const ElementParameter& parameter = *findParameter(scene, m_run->parameter());
    const Quantity& quantity = k_quantities[static_cast<std::size_t>(m_quantity)];

    // One curve for each wing or body, by its number.
    struct Curve {
        std::string name;
        std::vector<double> x;
        std::vector<double> y;
    };
    std::vector<Curve> curves;
    const auto add = [&curves](const std::string& name, double x, double y) {
        if (!std::isfinite(x) || !std::isfinite(y)) return;
        auto curve = std::ranges::find(curves, name, &Curve::name);
        if (curve == curves.end()) curve = curves.insert(curves.end(), Curve{.name = name, .x = {}, .y = {}});
        curve->x.push_back(x);
        curve->y.push_back(y);
    };
    for (const SweepSample& sample : samples) {
        const double value = toDisplay(parameter, sample.value);
        if (quantity.ofWing != nullptr) {
            for (const WingLoads& w : sample.wings) add(std::format("Wing #{}", w.element + 1), quantity.againstLift ? w.lift : value, quantity.ofWing(w));
        } else {
            for (std::size_t b = 0; b < sample.bodies.size(); ++b) {
                const std::optional<std::size_t> element = sample.bodies[b].element;
                add(element ? std::format("Body #{}", *element + 1) : std::format("Body {}", b + 1), value, quantity.ofBody(sample.bodies[b]));
            }
        }
    }
    if (curves.empty()) {
        ImGui::TextDisabled("%s", quantity.ofWing != nullptr ? "No wing in a uniform flow in this sweep." : "No body found in this sweep.");
        return;
    }
    const float s = uiScale();
    constexpr ImPlotFlags flags = ImPlotFlags_NoTitle | ImPlotFlags_NoMenus | ImPlotFlags_NoBoxSelect;
    if (!ImPlot::BeginPlot("##sweep", ImVec2(-1.0f, std::max(160.0f * s, ImGui::GetContentRegionAvail().y)), flags)) return;
    const std::string along = quantity.againstLift ? "C_L" : parameterName(scene, m_run->parameter()) + (*unitOf(parameter) != '\0' ? std::format(" [{}]", unitOf(parameter)) : std::string());
    ImPlot::SetupAxis(ImAxis_X1, along.c_str(), ImPlotAxisFlags_AutoFit);
    // A value that stays the same is a flat line, not its last digits blown up.
    double low = std::numeric_limits<double>::infinity();
    double high = -low;
    for (const Curve& curve : curves) {
        low = std::min(low, std::ranges::min(curve.y));
        high = std::max(high, std::ranges::max(curve.y));
    }
    const double least = std::max(k_smallestRange * std::max(std::abs(low), std::abs(high)), 1e-6);
    const bool flat = high - low < least;
    ImPlot::SetupAxis(ImAxis_Y1, quantity.axis, flat ? ImPlotAxisFlags_None : ImPlotAxisFlags_AutoFit);
    if (flat) ImPlot::SetupAxisLimits(ImAxis_Y1, 0.5 * (low + high - least), 0.5 * (low + high + least), ImPlotCond_Always);
    ImPlot::SetupLegend(ImPlotLocation_South, ImPlotLegendFlags_Outside | ImPlotLegendFlags_Horizontal);
    for (std::size_t i = 0; i < curves.size(); ++i) {
        const Curve& curve = curves[i];
        ImPlot::PlotLine(curve.name.c_str(), curve.x.data(), curve.y.data(), static_cast<int>(curve.x.size()),
                         {ImPlotProp_LineColor, k_bodyColors[i % k_bodyColors.size()], ImPlotProp_LineWeight, 2.0f * s});
    }
    ImPlot::EndPlot();
}

bool SweepWindow::draw(const Scene& scene, std::optional<std::size_t> suggested) {
    if (!m_open) {
        if (!m_once) m_playing = false;
        return false;
    }
    if (!valid(scene)) {
        m_run.reset();
        // The selected element, or else the first wing, or else the first of all.
        if (!suggested || *suggested >= scene.elements.size()) {
            const auto wing = std::ranges::find(scene.elements, ElementKind::Wing, kindOf);
            suggested = wing != scene.elements.end() ? static_cast<std::size_t>(wing - scene.elements.begin()) : 0;
        }
        if (!scene.elements.empty()) choose(scene, {*suggested, 0});
        else m_setup.reset();
    }

    const float s = uiScale();
    ImGui::SetNextWindowSize(ImVec2(430.0f * s, 520.0f * s), ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowSizeConstraints(ImVec2(340.0f * s, 200.0f * s), ImVec2(FLT_MAX, FLT_MAX));
    bool exportSamples = false;
    if (ImGui::Begin("Parameter sweep", &m_open, ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoCollapse)) {
        drawSetup(scene);
        if (valid(scene)) {
            ImGui::Separator();
            SweepSetup& setup = *m_setup;
            const float width = 90.0f * s;
            if (m_run && !m_run->done()) {
                ImGui::ProgressBar(static_cast<float>(m_run->progress()), ImVec2(2.0f * width, 0.0f));
                ImGui::SameLine();
                if (ImGui::Button("Cancel")) m_run.reset();
            } else {
                ImGui::BeginDisabled(m_playing);
                if (ImGui::Button("Calculate", ImVec2(width, 0.0f))) m_run.emplace(scene, setup.parameter, sweepValues(setup.from, setup.to, setup.steps));
                ImGui::EndDisabled();
                ImGui::SetItemTooltip("Work out the flow at each step and plot what the wings and bodies do. The scene stays as it is.");
                ImGui::SameLine();
                ImGui::SetNextItemWidth(width);
                if (ImGui::InputInt("Steps", &setup.steps)) setup.steps = std::clamp(setup.steps, 2, k_maxSteps);
                ImGui::SameLine();
                ImGui::BeginDisabled(samples().empty());
                if (ImGui::Button("Export CSV...")) exportSamples = true;
                ImGui::EndDisabled();
                ImGui::SetItemTooltip("Save the loads of the wings, the bodies and the stagnation points at each step.");
            }
        } else {
            ImGui::TextDisabled("Add an element first.");
        }
        if (m_run) {
            const auto start = std::chrono::steady_clock::now();
            while (!m_run->done() && std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() < k_frameBudget) m_run->step();
            // The first thing to show is something there is.
            if (!m_run->samples().empty() && k_quantities[static_cast<std::size_t>(m_quantity)].ofWing != nullptr && m_run->samples().front().wings.empty() &&
                !m_run->samples().front().bodies.empty()) {
                m_quantity = static_cast<int>(std::ranges::find_if(k_quantities, [](const Quantity& q) { return q.ofBody != nullptr; }) - k_quantities.begin());
            }
            ImGui::SetNextItemWidth(-FLT_MIN);
            if (ImGui::BeginCombo("##quantity", k_quantities[static_cast<std::size_t>(m_quantity)].name)) {
                for (std::size_t q = 0; q < k_quantities.size(); ++q) {
                    if (ImGui::Selectable(k_quantities[q].name, static_cast<int>(q) == m_quantity)) m_quantity = static_cast<int>(q);
                }
                ImGui::EndCombo();
            }
            if (valid(scene)) drawResults(scene);
        }
    }
    ImGui::End();
    return exportSamples;
}

} // namespace pfl::flow3d
