#include "app/app_window.hpp"

#include "app/platform_win32.hpp"
#include "render/gl.hpp"
#include "render/gl_debug.hpp"

#include <GLFW/glfw3.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>
#include <implot.h>

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <system_error>

namespace pfl {
namespace {

constexpr int k_windowWidth = 1400;
constexpr int k_windowHeight = 860;
constexpr double k_maxFrameDt = 1.0 / 20.0;
constexpr float k_fontSize = 17.0f;

constexpr const char* k_glRequiredTitle = "Potential Flow Lab - OpenGL 3.3 required";
constexpr const char* k_glRequiredText =
    "Potential Flow Lab could not create an OpenGL 3.3 window.\n\n"
    "This program needs a graphics driver that supports OpenGL 3.3 or newer. "
    "Please install the latest driver for your graphics card (NVIDIA, AMD or Intel).\n\n"
    "Virtual machines and Remote Desktop sessions often do not provide OpenGL 3.3; "
    "run the program directly on the computer instead.";

void onGlfwError(int code, const char* description) {
    logMessage("GLFW error " + std::to_string(code) + ": " + description);
}

} // namespace

AppWindow::~AppWindow() {
    if (m_imguiReady) {
        ImGui_ImplOpenGL3_Shutdown();
        ImGui_ImplGlfw_Shutdown();
        ImPlot::DestroyContext();
        ImGui::DestroyContext();
    }
    if (m_window != nullptr) glfwDestroyWindow(m_window);
    if (m_glfwReady) glfwTerminate();
}

bool AppWindow::init() {
    glfwSetErrorCallback(onGlfwError);
    if (glfwInit() != GLFW_TRUE) {
        showFatalError(k_glRequiredTitle, std::string("GLFW could not initialise.\n\n") + k_glRequiredText);
        return false;
    }
    m_glfwReady = true;
    if (!createWindow() || !loadOpenGl()) return false;
    initImGui();
    m_lastFrame = glfwGetTime();
    return true;
}

bool AppWindow::createWindow() {
    int major = 3;
    int minor = 3;
#ifdef _DEBUG
    // Lets you test the "no OpenGL 3.3" message box without a VM: set PFL_FORCE_GL_FAIL=1.
    if (const char* force = std::getenv("PFL_FORCE_GL_FAIL"); force != nullptr && force[0] == '1') {
        major = 9;
        minor = 9;
    }
#endif
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, major);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, minor);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
#ifdef _DEBUG
    glfwWindowHint(GLFW_OPENGL_DEBUG_CONTEXT, GLFW_TRUE);
#endif

    // Fit the default size on small screens.
    int width = k_windowWidth;
    int height = k_windowHeight;
    int workX = 0, workY = 0, workW = 0, workH = 0;
    if (GLFWmonitor* monitor = glfwGetPrimaryMonitor()) {
        glfwGetMonitorWorkarea(monitor, &workX, &workY, &workW, &workH);
        if (workW > 0 && workH > 0) {
            width = std::min(width, workW * 9 / 10);
            height = std::min(height, workH * 9 / 10);
        }
    }

    glfwWindowHint(GLFW_VISIBLE, GLFW_FALSE); // shown once centred
    m_window = glfwCreateWindow(width, height, k_appName, nullptr, nullptr);
    if (m_window == nullptr) {
        const char* reason = nullptr;
        glfwGetError(&reason);
        std::string details = k_glRequiredText;
        if (reason != nullptr) details += std::string("\n\nDetails: ") + reason;
        showFatalError(k_glRequiredTitle, details);
        return false;
    }
    if (workW > 0 && workH > 0) {
        // Centre the whole window, title bar included, in the work area (above the taskbar).
        int left = 0, top = 0, right = 0, bottom = 0;
        glfwGetWindowFrameSize(m_window, &left, &top, &right, &bottom);
        glfwSetWindowPos(m_window, workX + (workW - width - left - right) / 2 + left,
                         workY + std::max((workH - height - top - bottom) / 2, 0) + top);
    }
    glfwShowWindow(m_window);
    glfwMakeContextCurrent(m_window);
    glfwSwapInterval(1); // VSync
    return true;
}

bool AppWindow::loadOpenGl() {
    const int version = gladLoadGL(glfwGetProcAddress);
    if (version == 0 || GLAD_VERSION_MAJOR(version) * 10 + GLAD_VERSION_MINOR(version) < 33) {
        showFatalError(k_glRequiredTitle, k_glRequiredText);
        return false;
    }
    const std::string glVersion = reinterpret_cast<const char*>(glGetString(GL_VERSION));
    const std::string glRenderer = reinterpret_cast<const char*>(glGetString(GL_RENDERER));
    logMessage("OpenGL " + glVersion + " on " + glRenderer);
    if (installGlDebugOutput()) logMessage("OpenGL debug output enabled");

    // Help → About.
#ifdef NDEBUG
    constexpr const char* k_config = "Release";
#else
    constexpr const char* k_config = "Debug";
#endif
    m_about = AboutInfo{.version = PFL_VERSION,
                        .system = {{"GLFW", glfwGetVersionString()},
                                   {"nlohmann/json", PFL_JSON_VERSION},
                                   {"glad", "2.0.8 (OpenGL 4.6 core loader)"},
                                   {"OpenGL", glVersion},
                                   {"Graphics card", glRenderer},
                                   {"Build", std::format("{} build of {}, MSVC {}", k_config, __DATE__, _MSC_VER)}}};
    return true;
}

void AppWindow::initImGui() {
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImPlot::CreateContext();

    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr; // write nothing next to the exe
    io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard | ImGuiConfigFlags_DockingEnable;

    // Segoe UI ships with every Windows 10/11 and has the Greek letters and symbols the labels use
    // (Λ, Γ, μ, θ, °, ...). Without it ImGui's built-in font shows them as '?'.
    const char* windows = std::getenv("WINDIR");
    const std::filesystem::path font = std::filesystem::path(windows != nullptr ? windows : "C:\\Windows") / "Fonts" / "segoeui.ttf";
    std::error_code ec;
    if (std::filesystem::exists(font, ec)) {
        io.Fonts->AddFontFromFileTTF(font.string().c_str(), k_fontSize);
    } else {
        logMessage("Segoe UI not found; using ImGui's default font (Greek letters will not display).");
    }

    ImGui::StyleColorsDark();
    const float scale = ImGui_ImplGlfw_GetContentScaleForMonitor(glfwGetPrimaryMonitor());
    ImGuiStyle& style = ImGui::GetStyle();
    style.ScaleAllSizes(scale);
    style.FontScaleDpi = scale;

    // Double-click on the plot edits elements, so ImPlot's "fit on double-click" moves to the middle button.
    ImPlot::GetInputMap().Fit = ImGuiMouseButton_Middle;

    ImGui_ImplGlfw_InitForOpenGL(m_window, true);
    ImGui_ImplOpenGL3_Init("#version 330 core");
    m_imguiReady = true;
}

void AppWindow::setTitle(const std::string& title) {
    if (title == m_title) return;
    m_title = title;
    glfwSetWindowTitle(m_window, m_title.c_str());
}

bool AppWindow::nextFrame(double& dt) {
    glfwPollEvents();
    while (glfwGetWindowAttrib(m_window, GLFW_ICONIFIED) == GLFW_TRUE && glfwWindowShouldClose(m_window) == GLFW_FALSE) {
        glfwWaitEventsTimeout(0.1); // minimised: don't spin
        m_lastFrame = glfwGetTime();
    }
    const double now = glfwGetTime();
    dt = std::min(now - m_lastFrame, k_maxFrameDt);
    m_lastFrame = now;
    return glfwWindowShouldClose(m_window) == GLFW_FALSE;
}

bool AppWindow::beginUi(bool hideMouse) {
    int width = 0;
    int height = 0;
    glfwGetFramebufferSize(m_window, &width, &height);
    if (width <= 0 || height <= 0) return false;
    ImGui_ImplOpenGL3_NewFrame();
    ImGui_ImplGlfw_NewFrame();
    if (hideMouse) ImGui::GetIO().AddMousePosEvent(-FLT_MAX, -FLT_MAX);
    ImGui::NewFrame();
    return true;
}

void AppWindow::renderUi() {
    int width = 0;
    int height = 0;
    glfwGetFramebufferSize(m_window, &width, &height);
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
    glViewport(0, 0, width, height);
    glClearColor(0.05f, 0.06f, 0.09f, 1.0f);
    glClear(GL_COLOR_BUFFER_BIT);
    ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
}

void AppWindow::present() { glfwSwapBuffers(m_window); }

std::vector<std::uint8_t> AppWindow::readPixels(ImVec2 pos, ImVec2 size, int& width, int& height, std::string& error) const {
    int fbWidth = 0;
    int fbHeight = 0;
    glfwGetFramebufferSize(m_window, &fbWidth, &fbHeight);
    const ImVec2 scale = ImGui::GetIO().DisplayFramebufferScale;
    const ImVec2 origin = ImGui::GetMainViewport()->Pos;
    const int left = std::clamp(static_cast<int>(std::lround((pos.x - origin.x) * scale.x)), 0, fbWidth);
    const int top = std::clamp(static_cast<int>(std::lround((pos.y - origin.y) * scale.y)), 0, fbHeight);
    width = std::min(static_cast<int>(std::lround(size.x * scale.x)), fbWidth - left);
    height = std::min(static_cast<int>(std::lround(size.y * scale.y)), fbHeight - top);
    if (width <= 0 || height <= 0) {
        error = "The plot is not visible.";
        return {};
    }

    // GL rows start at the bottom; PNG rows at the top.
    const std::size_t rowBytes = 4 * static_cast<std::size_t>(width);
    std::vector<std::uint8_t> pixels(rowBytes * static_cast<std::size_t>(height));
    glPixelStorei(GL_PACK_ALIGNMENT, 1);
    glReadBuffer(GL_BACK);
    glReadPixels(left, fbHeight - top - height, width, height, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());
    std::vector<std::uint8_t> flipped(pixels.size());
    for (int row = 0; row < height; ++row) {
        std::copy_n(pixels.begin() + static_cast<std::ptrdiff_t>(rowBytes * static_cast<std::size_t>(height - 1 - row)),
                    rowBytes, flipped.begin() + static_cast<std::ptrdiff_t>(rowBytes * static_cast<std::size_t>(row)));
    }
    return flipped;
}

} // namespace pfl
