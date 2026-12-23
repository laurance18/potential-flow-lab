// app_window.hpp: the window, its OpenGL context and Dear ImGui, shared by every screen of the program.
#pragma once

#include "ui/help_window.hpp"

#include <imgui.h>

#include <cstdint>
#include <string>
#include <vector>

struct GLFWwindow;

namespace pfl {

inline constexpr const char* k_appName = "Potential Flow Lab";

class AppWindow {
public:
    AppWindow() = default;
    ~AppWindow();
    AppWindow(const AppWindow&) = delete;
    AppWindow& operator=(const AppWindow&) = delete;

    // Opens the window. On failure (no OpenGL 3.3) the user has been told; returns false.
    bool init();

    GLFWwindow* handle() const { return m_window; }
    const AboutInfo& about() const { return m_about; }
    void setTitle(const std::string& title);

    // False once the user has closed the window. Otherwise handles the events, waiting while the window
    // is minimised, and sets `dt` to the time since the last frame (capped after a pause).
    bool nextFrame(double& dt);
    // Starts an ImGui frame; false if there is nothing to draw on. With `hideMouse` the UI acts as if the
    // mouse had left the window, so no highlight or tooltip gets into a picture. After ImGui::Render(),
    // renderUi() draws the frame and present() shows it.
    bool beginUi(bool hideMouse = false);
    void renderUi();
    void present();

    // Part of what has just been drawn, given in ImGui coordinates, before it is shown: 8-bit RGBA, rows
    // top to bottom. Empty, with `error` set, if no part of it is in the window.
    std::vector<std::uint8_t> readPixels(ImVec2 pos, ImVec2 size, int& width, int& height, std::string& error) const;

private:
    bool createWindow();
    bool loadOpenGl();
    void initImGui();

    bool m_glfwReady = false;
    bool m_imguiReady = false;
    GLFWwindow* m_window = nullptr;
    AboutInfo m_about;
    std::string m_title;
    double m_lastFrame = 0.0;
};

} // namespace pfl
