#include "ui/motion_bar.hpp"

#include "ui/style.hpp"

namespace pfl {
namespace {

constexpr ImVec4 k_warningColor{1.0f, 0.8f, 0.35f, 1.0f};
constexpr float k_slowest = 0.1f;
constexpr float k_fastest = 5.0f;

} // namespace

float motionBarHeight() { return ImGui::GetFrameHeight() + 8.0f * uiScale(); }

MotionBarAction drawMotionBar(ImVec2 pos, ImVec2 size, MotionSettings& settings, const MotionBarState& state) {
    MotionBarAction action;
    const float s = uiScale();
    ImGui::SetNextWindowPos(pos);
    ImGui::SetNextWindowSize(size);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(8.0f * s, 4.0f * s));
    constexpr ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove |
                                       ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoDocking |
                                       ImGuiWindowFlags_NoBringToFrontOnFocus;
    ImGui::Begin("##motion", nullptr, flags);
    ImGui::PopStyleVar();

    const bool canPlay = !state.obstacle && !state.collision;
    ImGui::BeginDisabled(!canPlay);
    if (ImGui::Button(state.playing ? "Pause###play" : "Play###play", ImVec2(80.0f * s, 0.0f))) action.togglePlay = true;
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("Let the free vortices drift with the flow, or hold them where they are (Space).");
    if (canPlay && !ImGui::IsPopupOpen("", ImGuiPopupFlags_AnyPopupId) &&
        ImGui::Shortcut(ImGuiKey_Space, ImGuiInputFlags_RouteGlobal)) {
        action.togglePlay = true;
    }
    ImGui::SameLine();
    ImGui::BeginDisabled(!(state.time > 0.0));
    if (ImGui::Button("Reset", ImVec2(70.0f * s, 0.0f))) action.reset = true;
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("Put the vortices back where they started. Saving the scene saves those positions too.");

    ImGui::SameLine(0.0f, 16.0f * s);
    ImGui::AlignTextToFramePadding();
    ImGui::Text("t = %.3f", state.time);
    ImGui::SetItemTooltip("Time in the units of the flow: lengths over velocities, as Γ and the positions give them.");

    ImGui::SameLine(270.0f * s); // a fixed place, so that it does not shift with the time
    ImGui::SetNextItemWidth(130.0f * s);
    float speed = static_cast<float>(settings.speed);
    if (ImGui::SliderFloat("Speed", &speed, k_slowest, k_fastest, "%.2f x", ImGuiSliderFlags_Logarithmic)) {
        if (speed > 0.0f) {
            settings.speed = speed;
            action.settingsChanged = true;
        }
    }
    ImGui::SetItemTooltip("Speed of the animation: the vortices, the particles and the dye.");
    ImGui::SameLine(0.0f, 16.0f * s);
    if (ImGui::Checkbox("Paths", &settings.showPaths)) action.settingsChanged = true;
    ImGui::SetItemTooltip("Draw where each free vortex has been.");

    ImGui::SameLine(0.0f, 16.0f * s);
    ImGui::AlignTextToFramePadding();
    if (state.obstacle) ImGui::TextColored(k_warningColor, "%s", state.obstacle->c_str());
    else if (state.collision) ImGui::TextColored(k_warningColor, "%s", state.collision->c_str());
    else if (!state.playing && !(state.time > 0.0)) ImGui::TextDisabled("Each free vortex drifts with the flow of everything else.");
    ImGui::End();
    return action;
}

} // namespace pfl
