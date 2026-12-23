#include "ui/menu_status.hpp"

#include <imgui.h>

#include <algorithm>
#include <format>

namespace pfl {
namespace {

ImVec4 fpsColour(double fps) {
    if (fps >= 55.0) return ImVec4(0.45f, 0.85f, 0.45f, 1.0f);
    if (fps >= 30.0) return ImVec4(0.95f, 0.80f, 0.30f, 1.0f);
    return ImVec4(0.95f, 0.40f, 0.35f, 1.0f);
}

// The performance readout: the frame rate (coloured by how smooth it is), then the rest.
struct PerformanceText {
    std::string fps;
    std::string rest;
};

PerformanceText performanceText(const PerformanceStats& perf) {
    PerformanceText text{.fps = std::format("{:.0f} FPS", perf.fps), .rest = std::format("{:.1f} ms", perf.frameMs)};
    if (perf.gpuPercent) {
        text.rest += std::format("   GPU {:.0f}%", *perf.gpuPercent);
        if (perf.gpuAppPercent) text.rest += std::format(" (app {:.0f}%)", *perf.gpuAppPercent);
    }
    if (perf.gpuMemoryMB) text.rest += std::format("   VRAM {:.0f} MB", *perf.gpuMemoryMB);
    return text;
}

} // namespace

bool drawMenuStatus(const MenuStatus& state) {
    bool stop = false;
    const ImGuiStyle& style = ImGui::GetStyle();
    // The readout's width only grows, so the numbers changing do not make it (and the notice) jitter.
    static float performanceWidth = 0.0f;
    PerformanceText perfText;
    float right = ImGui::GetWindowWidth();
    if (state.performance) {
        perfText = performanceText(*state.performance);
        const float width = ImGui::CalcTextSize(perfText.fps.c_str()).x + ImGui::CalcTextSize(perfText.rest.c_str()).x +
                            3.0f * style.ItemSpacing.x;
        performanceWidth = std::max(performanceWidth, width);
        right -= performanceWidth;
    } else {
        performanceWidth = 0.0f;
    }

    if (state.recording) {
        const std::string text = std::format("Recording  {:.1f} / {:.1f} s", state.recording->seconds, state.recording->total);
        const float width = ImGui::GetFontSize() + ImGui::CalcTextSize(text.c_str()).x + ImGui::CalcTextSize("Stop").x +
                            2.0f * style.FramePadding.x + 3.0f * style.ItemSpacing.x;
        ImGui::SetCursorPosX(right - width);
        // A red dot, like a camera's.
        const ImVec2 p = ImGui::GetCursorScreenPos();
        const float r = 0.3f * ImGui::GetFontSize();
        ImGui::GetWindowDrawList()->AddCircleFilled(ImVec2(p.x + r, p.y + 0.5f * ImGui::GetFrameHeight()), r,
                                                    IM_COL32(235, 60, 60, 255));
        ImGui::Dummy(ImVec2(2.0f * r, ImGui::GetFrameHeight()));
        ImGui::TextUnformatted(text.c_str());
        if (ImGui::SmallButton("Stop")) stop = true;
        ImGui::SetItemTooltip("Stop now and keep what has been recorded.");
    } else if (!state.notice.empty()) {
        const float width = ImGui::CalcTextSize(state.notice.c_str()).x + 2.0f * style.ItemSpacing.x;
        ImGui::SetCursorPosX(right - width);
        ImGui::TextDisabled("%s", state.notice.c_str());
    }

    if (state.performance) {
        ImGui::SetCursorPosX(right);
        ImGui::BeginGroup();
        ImGui::TextColored(fpsColour(state.performance->fps), "%s", perfText.fps.c_str());
        ImGui::SameLine();
        ImGui::TextDisabled("%s", perfText.rest.c_str());
        ImGui::EndGroup();
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("Frames drawn per second (VSync caps it at the monitor's refresh rate) and the time\n"
                              "between frames. GPU: the busiest engine of the graphics card over the last second,\n"
                              "all programs together, as Task Manager shows it, with this program's share in\n"
                              "brackets. VRAM: the dedicated video memory this program uses.\n"
                              "View > Performance stats (Ctrl+Shift+F) hides this.");
        }
    }
    return stop;
}

} // namespace pfl
