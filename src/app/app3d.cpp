// app3d.cpp: the 3D mode: its scene, and what it works out and draws every frame. The counterpart of
// app2d.cpp; the two share the window, the file dialogs and the Help windows.
#include "app/app_mode.hpp"
#include "app/app_window.hpp"
#include "app/performance_meter.hpp"
#include "app/platform_win32.hpp"
#include "app/recording.hpp"
#include "core/history.hpp"
#include "core3d/dye.hpp"
#include "core3d/mesh.hpp"
#include "core3d/particles.hpp"
#include "core3d/scene.hpp"
#include "core3d/streamlines.hpp"
#include "io/data_export.hpp"
#include "io/data_export3d.hpp"
#include "io/scene3d_io.hpp"
#include "io/verification_checks3d.hpp"
#include "render/scene3d_renderer.hpp"
#include "render/shader_sources.hpp"
#include "ui/main_menu.hpp"
#include "ui/panels3d.hpp"
#include "ui/status_bar.hpp"
#include "ui/style.hpp"
#include "ui/record_dialog.hpp"
#include "ui/sweep_window3d.hpp"
#include "ui/toolbar.hpp"
#include "ui/verification_window.hpp"
#include "ui/viewport3d.hpp"

#include <GLFW/glfw3.h>
#include <imgui.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace pfl::flow3d {
namespace {

constexpr double k_speedScaleFactor = 2.0; // top of the |V| scale, in typical speeds (as in 2D)

// Tracer particles.
constexpr std::size_t k_particleCount = 3'000;
constexpr double k_crossingSeconds = 6.0; // at the typical speed a particle crosses the box this fast
constexpr double k_particleLifetime = 6.0; // seconds before a particle starts again
constexpr float k_particleSize = 3.0f;    // pixels at 96 dpi

// Dye, in seconds on screen as the particles.
constexpr double k_dyeReleaseInterval = 1.0 / 30.0;
constexpr double k_dyeLifetime = 12.0;
constexpr unsigned k_dyePulse = 15; // releases

// Sizes of what is drawn, in box diagonals.
constexpr double k_dyeRadius = 0.0022;
constexpr double k_dyeGap = 0.05;
constexpr double k_tubeRadius = 0.0016;
constexpr double k_arrowSize = 0.016;
constexpr double k_arrowSpacing = 0.22;
constexpr double k_pointRadius = 0.0075;

constexpr Color k_boxColor = rgba(74, 80, 98);
constexpr Color k_wallFill = rgba(150, 165, 200, 46);
constexpr Color k_wallEdge = rgba(190, 200, 225);
constexpr Color k_pointColor = rgba(255, 255, 255);
constexpr Color k_wingEdge = rgba(255, 225, 180);
constexpr Color k_wingGrid = rgba(20, 20, 26, 130);
constexpr Color k_wingImage = rgba(255, 205, 140, 80);
constexpr Color k_bodyGrid = rgba(20, 20, 26, 70);
constexpr Color k_solidColor = rgba(150, 156, 170); // of a body without Cp
constexpr std::size_t k_imageStride = 2;  // every second line of the panels of a body's image is drawn
constexpr Color k_wakeColor = rgba(255, 176, 70);
constexpr double k_wakeRadius = 0.0014;     // of the strongest trailing vortex, in box diagonals
constexpr double k_wingLineOffset = 0.0004; // box diagonals
constexpr double k_negativeShare = 0.02;    // of that area with ΔCp < 0 before the scale goes below 0
constexpr double k_vortexRadius = 1.0 / 300.0; // of the tubes that show vortices, relative to the box's diagonal
constexpr int k_sliceNodes = 161;           // along the longer side of the slice
constexpr unsigned k_sliceAlpha = 215;      // so that what is behind it shows faintly
constexpr double k_sliceFastShare = 0.005;  // of the slice that may be faster than the end of its Cp scale
constexpr double k_loadingShare = 0.95;     // of the wings' area whose ΔCp fits on the colour scale

constexpr int k_exportNodes = 61; // of the field export, along the longest side of the box
constexpr int k_captureDelayFrames = 3; // so no menu or dialog is in a saved picture
constexpr int k_batchWarmupFrames = 6;  // so the layout has settled
constexpr double k_noticeSeconds = 6.0;

// Half as bright.
Color dimmed(Color color) { return ((color >> 1) & 0x007f7f7fu) | (color & 0xff000000u); }

// Actions that throw away the current scene, so they may need confirmation first.
enum class DiscardingAction { None, New, Open, Example, Verification, StartScreen, Quit };

// What undo and redo bring back.
struct Snapshot {
    std::vector<SceneElement> elements;
    std::vector<DyeRake> rakes;

    friend bool operator==(const Snapshot&, const Snapshot&) = default;
};

class App3D {
public:
    App3D(AppWindow& window, CommandLine commandLine);
    ~App3D();
    App3D(const App3D&) = delete;
    App3D& operator=(const App3D&) = delete;

    bool init();
    ModeResult run();

private:
    void frame(double dt);

    // Scene management.
    void handleMenu(const MenuActions& actions);
    void request(DiscardingAction action);
    void perform(DiscardingAction action);
    void openScene();
    void openExample(const Example3D& example);
    void saveScene(bool askForPath);
    void setScene(Scene scene, std::filesystem::path path, const Example3D* example = nullptr);
    void addElement(ElementKind kind);
    void removeElement(std::size_t index);
    void addRake();
    void removeRake(std::size_t index);
    void rakesEdited();
    void sceneEdited();
    void sliceEdited();
    void commitEdit();
    void undo();
    void redo();
    Snapshot snapshot() const { return {m_scene.elements, m_scene.rakes}; }
    void show(Snapshot snapshot);
    void updateTitle();
    void onCloseRequested();

    // Exports.
    void exportImage();
    bool writeImage(const std::filesystem::path& path, std::string& error) const;
    void captureIfDue();
    std::filesystem::path suggestedExportPath(const char* suffix) const;
    // Asks for a file and writes what `text` returns to it.
    template <typename Text>
    void exportCsv(const char* suffix, const Text& text);
    void notify(std::string notice);
    void requestRecording(const RecordSettings& settings);
    // Sets `dt` to the animation's while recording. Returns whether this frame goes into the video.
    bool advanceRecording(double& dt);
    void captureVideoFrame();
    void finishRecording();
    void runBatchStep();

    // Per-frame work.
    void updateFlow();
    void buildMeshes();
    void updateSlice();
    void updateDye(double dt);
    void renderScene(double dt);
    StatusLine statusLine() const;
    double animationTimeScale() const;
    ParticleSettings particleSettings() const;

    AppWindow& m_appWindow;
    GLFWwindow* m_window;
    CommandLine m_commandLine;
    ModeResult m_next; // where to go when this mode ends
    Scene3DRenderer m_renderer;

    // The scene and what is derived from it.
    Scene m_scene;
    FlowModel m_model;
    double m_referenceSpeed = 0.0;
    std::vector<StagnationPoint> m_stagnationPoints;
    std::vector<Streamline> m_streamlines;
    std::vector<BodySurface> m_bodies;
    std::optional<double> m_lowestCp; // on the bodies
    double m_loadingScale = 0.0;      // the ΔCp at the top of the wings' colours
    bool m_negativeLoading = false;
    SliceGrid m_slice;
    double m_disturbanceScale = 0.0;       // top of the slice's |V - V_inf| scale, if it shows that
    std::optional<double> m_sliceLowestCp; // bottom of the slice's Cp scale, if it shows Cp
    bool m_sliceDirty = false;
    std::optional<double> m_wallLeakage;
    std::vector<std::string> m_warnings;
    bool m_flowDirty = true;
    ParticleSystem m_particles{k_particleCount};
    bool m_respawnParticles = true;
    DyeSystem m_dye;
    std::vector<int> m_dyeEmitters; // of each rake that feeds m_dye

    std::filesystem::path m_path;
    const Example3D* m_example = nullptr; // the built-in example shown, until the scene is saved
    bool m_dirty = false;
    SnapshotHistory<Snapshot> m_history;
    bool m_uncommitted = false; // an edit since the last commit to m_history

    // UI state.
    std::optional<std::size_t> m_selected; // element
    std::optional<std::size_t> m_reveal;   // open this one in the Elements panel
    ViewportState m_viewport;
    std::optional<Vec3> m_probe; // the point of the slice under the mouse
    ImVec2 m_viewSize{0.0f, 0.0f};
    ImVec2 m_viewPos{0.0f, 0.0f};
    bool m_fitCamera = false; // show the whole region once the size of the view is known
    HelpWindow m_help{true};
    VerificationWindow m_verification{allVerificationChecks(), "Show in the view"};
    std::size_t m_pendingCheck = 0; // for DiscardingAction::Verification
    SweepWindow m_sweep;
    RecordDialog m_recordDialog{true};
    std::optional<Recording> m_recording; // of the 3D view
    bool m_showPerformance = true;        // View > Performance stats
    PerformanceMeter m_performance;
    std::string m_notice;
    double m_noticeUntil = 0.0;
    DiscardingAction m_pendingAction = DiscardingAction::None;
    std::size_t m_pendingExample = 0;
    bool m_confirmDiscard = false;
    bool m_quitConfirmed = false;

    std::optional<std::filesystem::path> m_imagePath; // a pending File > Export image
    int m_captureDelay = 0;
    int m_batchFrames = 0;
    int m_exitCode = 0;
};

App3D::App3D(AppWindow& window, CommandLine commandLine)
    : m_appWindow(window), m_window(window.handle()), m_commandLine(std::move(commandLine)) {
    glfwSetWindowUserPointer(m_window, this);
    glfwSetWindowCloseCallback(m_window, [](GLFWwindow* handle) {
        static_cast<App3D*>(glfwGetWindowUserPointer(handle))->onCloseRequested();
    });
}

App3D::~App3D() {
    glfwSetWindowCloseCallback(m_window, nullptr);
    glfwSetWindowUserPointer(m_window, nullptr);
}

bool App3D::init() {
    std::string error;
    if (!m_renderer.init(error)) {
        showFatalError("Potential Flow Lab - shader error", error);
        return false;
    }
    m_help.setAboutInfo(m_appWindow.about());
    if (m_commandLine.scene) {
        Scene3DLoadResult result = loadScene3dFile(*m_commandLine.scene);
        if (result.scene) {
            setScene(std::move(*result.scene), *m_commandLine.scene);
            return true;
        }
        showErrorMessage(m_window, "Could not open scene", result.error);
        if (m_commandLine.batch()) return false;
    }
    if (m_commandLine.batch()) setScene(Scene{}, {});
    else openExample(examples3d().front()); // something to look at rather than an empty box
    return true;
}

ModeResult App3D::run() {
    double dt = 0.0;
    while (!m_next.next && m_appWindow.nextFrame(dt)) {
        frame(dt);
        m_appWindow.present();
    }
    m_next.exitCode = m_exitCode;
    return m_next;
}

void App3D::frame(double dt) {
    // The picture must have its size before the UI records a draw command with its texture (resizing makes
    // a new one). The size is last frame's; a change shows a frame later.
    const ImVec2 fbScale = ImGui::GetIO().DisplayFramebufferScale;
    const bool visible = m_renderer.resize(static_cast<int>(m_viewSize.x * fbScale.x), static_cast<int>(m_viewSize.y * fbScale.y));
    const bool capturing = m_imagePath || m_commandLine.batch();
    if (!m_appWindow.beginUi(capturing)) return;
    const bool videoFrame = m_recording && advanceRecording(dt);

    // A playing sweep moves its parameter before anything is drawn.
    if (m_sweep.advance(m_scene, dt)) sceneEdited();

    // --- UI -------------------------------------------------------------------------------
    const double aspect = m_viewSize.y > 0.0f ? static_cast<double>(m_viewSize.x) / m_viewSize.y : 1.4;
    // Not in command-line exports: nothing is watching, and the counters take a moment to start.
    m_performance.update(m_showPerformance && !m_commandLine.batch());
    const MenuState menuState{.canUndo = m_history.canUndo() || m_uncommitted,
                              .canRedo = m_history.canRedo() && !m_uncommitted,
                              .canReloadShaders = shaderHotReloadAvailable(),
                              .hasFlow = m_referenceSpeed > 0.0,
                              .hasLines = !m_streamlines.empty(),
                              .hasSurfaces = !m_bodies.empty() || !m_model.wingLoads.empty() || !m_model.bodyLoads.empty(),
                              .hasWingLoads = !m_model.wingLoads.empty(),
                              .aspect = aspect,
                              .status = {.performance = m_performance.stats(),
                                         .recording = m_recording ? std::optional(m_recording->progress()) : std::nullopt,
                                         .notice = glfwGetTime() < m_noticeUntil ? m_notice : std::string()}};
    const MenuActions actions = drawMenuBar(m_scene, menuState);

    const ImGuiViewport* viewport = ImGui::GetMainViewport();
    const ImVec2 workPos = viewport->WorkPos;
    const ImVec2 workSize = viewport->WorkSize;
    const float statusHeight = statusBarHeight();
    const float toolWidth = toolbarWidth();
    const float bodyHeight = std::max(workSize.y - statusHeight, 1.0f);
    const float panelWidth = elementsPanelWidth(workSize.x - toolWidth);
    const ToolbarResult3D tool = drawElementToolbar(workPos, ImVec2(toolWidth, bodyHeight));
    if (tool.element) addElement(*tool.element);
    if (tool.rake) addRake();

    m_viewPos = ImVec2(workPos.x + toolWidth, workPos.y);
    m_viewSize = ImVec2(std::max(workSize.x - toolWidth - panelWidth, 1.0f), bodyHeight);
    if (m_fitCamera) {
        m_scene.view.camera.frame(m_scene.view.box, static_cast<double>(m_viewSize.x) / m_viewSize.y);
        m_fitCamera = false;
    }
    const ViewportContent content{.picture = visible ? static_cast<ImTextureID>(m_renderer.texture()) : ImTextureID{},
                                  .stagnationPoints = m_stagnationPoints,
                                  .speedScale = m_scene.view.showStreamlines || m_scene.view.showParticles || (m_scene.view.slice.show && !m_sliceLowestCp && !(m_disturbanceScale > 0.0))
                                                    ? k_speedScaleFactor * m_referenceSpeed
                                                    : 0.0,
                                  .lowestCp = m_scene.view.showBodies && m_lowestCp ? m_lowestCp : m_sliceLowestCp,
                                  .disturbanceScale = m_disturbanceScale,
                                  .loadingScale = m_scene.view.showWings ? m_loadingScale : 0.0,
                                  .negativeLoading = m_negativeLoading,
                                  .selected = capturing ? std::nullopt : m_selected,
                                  .handles = !capturing,
                                  .viewButtons = !capturing && !m_recording};
    const ViewportResult view = drawViewport(m_viewPos, m_viewSize, m_scene, m_model, content, m_viewport);
    m_probe = view.probe;
    if (view.clicked) {
        m_selected = view.element;
        m_reveal = view.element;
    }
    if (view.edited) {
        if (m_selected != view.element) m_reveal = view.element;
        m_selected = view.element;
        sceneEdited();
    }
    if (view.sliceMoved) sliceEdited();
    if (view.rakeEdited) rakesEdited();

    const std::optional<std::size_t> reveal = std::exchange(m_reveal, std::nullopt);
    const ElementsPanelResult panel = drawElementsPanel(ImVec2(m_viewPos.x + m_viewSize.x, workPos.y), ImVec2(panelWidth, bodyHeight),
                                                        m_scene, m_model, m_bodies, m_selected, reveal);
    if (panel.selected) m_selected = panel.selected;
    if (panel.edited) sceneEdited();
    if (panel.remove) removeElement(*panel.remove);
    if (panel.rakeEdited) rakesEdited();
    if (panel.removeRake) removeRake(*panel.removeRake);
    if (view.removeRake) {
        removeRake(*view.removeRake);
    } else if (m_selected && !ImGui::GetIO().WantTextInput && !ImGui::IsPopupOpen("", ImGuiPopupFlags_AnyPopupId) &&
        !ImGui::IsAnyItemActive() && ImGui::IsKeyPressed(ImGuiKey_Delete, false)) {
        removeElement(*m_selected);
    }

    handleMenu(actions);
    const ImVec2 recordedPixels(m_viewSize.x * fbScale.x, m_viewSize.y * fbScale.y);
    if (const std::optional<RecordSettings> settings = m_recordDialog.draw(recordedPixels)) requestRecording(*settings);
    // The sweep window floats over the view, so a video goes on without it.
    if (!m_recording && m_sweep.draw(m_scene, m_selected)) exportCsv("_sweep.csv", [this] { return sweepCsv(m_sweep.samples()); });
    if (const std::optional<std::size_t> show = m_verification.draw()) {
        m_pendingCheck = *show;
        request(DiscardingAction::Verification);
    }
    m_help.draw();
    if (m_confirmDiscard) {
        openDiscardChangesDialog();
        m_confirmDiscard = false;
    }
    if (const std::optional<bool> discard = drawDiscardChangesDialog()) {
        if (*discard) perform(m_pendingAction);
        m_pendingAction = DiscardingAction::None;
    }
    drawStatusLine(ImVec2(workPos.x, workPos.y + bodyHeight), ImVec2(workSize.x, statusHeight), statusLine());
    commitEdit();
    ImGui::Render();

    // --- Flow and screen ------------------------------------------------------------------
    if (m_flowDirty) updateFlow();
    if (std::exchange(m_sliceDirty, false)) updateSlice();
    if (visible) renderScene(dt);
    m_appWindow.renderUi();

    // The back buffer now holds this frame; exports read it before it is swapped.
    captureIfDue();
    if (videoFrame) captureVideoFrame();
    runBatchStep();
}

void App3D::handleMenu(const MenuActions& actions) {
    if (actions.quit) request(DiscardingAction::Quit);
    if (actions.startScreen) request(DiscardingAction::StartScreen);
    if (actions.new2dWindow && !openAnotherWindow(AppMode::Flow2D)) {
        showErrorMessage(m_window, k_appName, "Could not open another window.");
    }
    if (actions.newScene) request(DiscardingAction::New);
    if (actions.open) request(DiscardingAction::Open);
    if (actions.example) {
        m_pendingExample = *actions.example;
        request(DiscardingAction::Example);
    }
    if (actions.save || actions.saveAs) saveScene(actions.saveAs);
    if (actions.exportImage) exportImage();
    if (actions.exportField) exportCsv("_field.csv", [this] { return fieldCsv(m_model, m_scene.view.box, k_exportNodes); });
    if (actions.exportSlice) exportCsv("_slice.csv", [this] { return sliceCsv(m_model, sampleSlice(m_model.field, m_scene.view.box, m_scene.view.slice, k_sliceNodes, true)); });
    if (actions.exportLines) exportCsv("_lines.csv", [this] { return linesCsv(m_model, m_streamlines); });
    if (actions.exportSurface) exportCsv("_surface.csv", [this] { return surfaceCsv(m_model, m_bodies); });
    if (actions.exportWingLoads) exportCsv("_wing_loads.csv", [this] { return wingLoadsCsv(m_model.wingLoads); });
    if (actions.undo) undo();
    if (actions.redo) redo();
    if (actions.clearAll) {
        m_scene.elements.clear();
        m_scene.rakes.clear();
        m_selected.reset();
        sceneEdited();
    }
    if (actions.viewChanged) {
        m_dirty = true;
        m_flowDirty = true;
        m_respawnParticles = true;
        updateTitle();
    }
    if (actions.sliceChanged) sliceEdited();
    if (actions.sweep) m_sweep.open();
    if (actions.record) m_recordDialog.open(m_sweep.description(m_scene));
    if (actions.stopRecording) finishRecording();
    if (actions.togglePerformance) m_showPerformance = !m_showPerformance;
    if (actions.verify) m_verification.open();
    if (actions.helpGuide) m_help.openGuide("3D flows");
    if (actions.helpConventions) m_help.openConventions();
    if (actions.helpShortcuts) m_help.openShortcuts();
    if (actions.helpAbout) m_help.openAbout();
    if (actions.reloadShaders) {
        std::string error;
        logMessage(m_renderer.reloadShaders(error) ? "Shaders reloaded"
                                                   : "Shader reload failed; keeping the previous programs.\n" + error);
    }
}

void App3D::request(DiscardingAction action) {
    if (m_dirty) {
        m_pendingAction = action;
        m_confirmDiscard = true;
    } else {
        perform(action);
    }
}

void App3D::perform(DiscardingAction action) {
    switch (action) {
    case DiscardingAction::New: setScene(Scene{}, {}); break;
    case DiscardingAction::Open: openScene(); break;
    case DiscardingAction::Example: openExample(examples3d()[m_pendingExample]); break;
    case DiscardingAction::Verification:
        setScene(allVerificationChecks()[m_pendingCheck].scene(), {});
        m_fitCamera = true;
        break;
    case DiscardingAction::StartScreen: m_next.next = AppMode::StartScreen; break;
    case DiscardingAction::Quit:
        m_quitConfirmed = true;
        glfwSetWindowShouldClose(m_window, GLFW_TRUE);
        break;
    case DiscardingAction::None: break;
    }
}

void App3D::openScene() {
    const std::optional<std::filesystem::path> path = showOpenSceneDialog(m_window);
    if (!path) return;
    if (sceneFileKind(*path) == SceneFileKind::Flow2D) { // the 2D mode opens it
        m_next = {.next = AppMode::Flow2D, .scene = *path};
        return;
    }
    Scene3DLoadResult result = loadScene3dFile(*path);
    if (!result.scene) {
        showErrorMessage(m_window, "Could not open scene", result.error);
        return;
    }
    setScene(std::move(*result.scene), *path);
}

// Loaded as an untitled scene, so that Save asks where to put it rather than overwriting anything.
void App3D::openExample(const Example3D& example) {
    Scene3DLoadResult result = loadExample3d(example);
    if (!result.scene) {
        showErrorMessage(m_window, "Could not open example", result.error);
        return;
    }
    setScene(std::move(*result.scene), {}, &example);
    m_fitCamera = true;
}

void App3D::saveScene(bool askForPath) {
    std::filesystem::path path = m_path;
    if (askForPath || path.empty()) {
        const std::filesystem::path suggested = !path.empty()          ? path
                                                : m_example != nullptr ? std::filesystem::path(m_example->file)
                                                                       : std::filesystem::path("scene3d.json");
        const std::optional<std::filesystem::path> chosen = showSaveSceneDialog(m_window, suggested);
        if (!chosen) return;
        path = *chosen;
    }
    std::string error;
    if (!saveScene3dFile(m_scene, path, error)) {
        showErrorMessage(m_window, "Could not save scene", error);
        return;
    }
    m_path = path;
    m_example = nullptr;
    m_dirty = false;
    updateTitle();
}

void App3D::setScene(Scene scene, std::filesystem::path path, const Example3D* example) {
    m_scene = std::move(scene);
    m_path = std::move(path);
    m_example = example;
    m_dirty = false;
    m_selected.reset();
    m_reveal.reset();
    m_dye.clear();
    m_sweep.reset();
    m_history.reset(snapshot());
    m_uncommitted = false;
    m_flowDirty = true;
    m_respawnParticles = true;
    updateTitle();
}

// Ready to be moved in the Elements panel: a wall is the floor of the region, a source or doublet is in the
// middle or, if that is taken, beside what is there, or behind it for a wing. The free stream has no place.
void App3D::addElement(ElementKind kind) {
    const Box3& box = m_scene.view.box;
    Vec3 position = box.center();
    if (kind != ElementKind::Wall) {
        const bool wing = kind == ElementKind::Wing;
        const double spacing = 0.2 * (wing ? box.size().x : box.size().y);
        const auto taken = [&] {
            return std::ranges::any_of(m_scene.elements, [&](const SceneElement& element) {
                const std::optional<Vec3> anchor = anchorPoint(element);
                return kindOf(element) != ElementKind::Wall && anchor && length(*anchor - position) < 0.5 * spacing;
            });
        };
        double& along = wing ? position.x : position.y;
        const double last = wing ? box.max.x : box.max.y;
        while (taken() && along + spacing < last) along += spacing;
    }
    SceneElement element = defaultElement(kind, position);
    if (auto* wall = std::get_if<SymmetryPlane>(&element)) wall->point = {position.x, position.y, box.min.z};
    m_scene.elements.push_back(std::move(element));
    m_selected = m_scene.elements.size() - 1;
    m_reveal = m_selected;
    sceneEdited();
}

void App3D::removeElement(std::size_t index) {
    if (index >= m_scene.elements.size()) return;
    m_scene.elements.erase(m_scene.elements.begin() + static_cast<std::ptrdiff_t>(index));
    m_selected.reset();
    sceneEdited();
}

// Across the stream, or upright without one, where the stream enters the region.
void App3D::addRake() {
    const Box3& box = m_scene.view.box;
    const Vec3 along = m_model.freeStreamSpeed > 0.0 ? normalized(m_model.field.freeStream) : Vec3{1.0, 0.0, 0.0};
    const auto [side, up] = frameAround(along);
    // The next ones beside the first, alternately to the left and to the right.
    const auto n = static_cast<int>(m_scene.rakes.size());
    const double offset = (n % 2 == 0 ? 1.0 : -1.0) * ((n + 1) / 2) * 0.12 * box.halfExtent(side);
    const Vec3 middle = box.center() - along * (0.8 * box.halfExtent(along)) + side * offset;
    m_scene.rakes.push_back({.start = middle - up * (0.45 * box.halfExtent(up)), .end = middle + up * (0.45 * box.halfExtent(up))});
    rakesEdited();
}

void App3D::removeRake(std::size_t index) {
    if (index >= m_scene.rakes.size()) return;
    m_scene.rakes.erase(m_scene.rakes.begin() + static_cast<std::ptrdiff_t>(index));
    m_dye.detach();
    rakesEdited();
}

// Rakes are saved with the scene but do not change the flow.
void App3D::rakesEdited() {
    m_dirty = true;
    m_uncommitted = true;
    updateTitle();
}

void App3D::sliceEdited() {
    m_dirty = true;
    m_sliceDirty = true;
    updateTitle();
}

void App3D::sceneEdited() {
    m_dirty = true;
    m_uncommitted = true;
    m_flowDirty = true;
    updateTitle();
}

// Edits go into the undo history once they are finished, so a whole drag is one step.
void App3D::commitEdit() {
    if (!m_uncommitted || m_sweep.playing() || ImGui::IsAnyItemActive() || ImGui::IsMouseDown(ImGuiMouseButton_Left)) return;
    m_history.commit(snapshot());
    m_uncommitted = false;
}

void App3D::undo() {
    if (ImGui::IsAnyItemActive()) return; // let go of the drag first
    m_sweep.stop(); // it would set its parameter again
    if (std::optional<Snapshot> previous = m_history.undo(snapshot())) show(std::move(*previous));
    m_uncommitted = false;
}

void App3D::redo() {
    if (ImGui::IsAnyItemActive()) return;
    m_sweep.stop();
    if (std::optional<Snapshot> next = m_history.redo(snapshot())) show(std::move(*next));
    m_uncommitted = false;
}

void App3D::show(Snapshot snapshot) {
    m_scene.elements = std::move(snapshot.elements);
    m_scene.rakes = std::move(snapshot.rakes);
    if (m_selected && *m_selected >= m_scene.elements.size()) m_selected.reset();
    m_dirty = true;
    m_flowDirty = true;
    updateTitle();
}

void App3D::updateTitle() {
    const std::string name = !m_path.empty()        ? m_path.filename().string()
                             : m_example != nullptr ? std::string(m_example->title) + " (example)"
                                                    : std::string("Untitled");
    m_appWindow.setTitle(name + (m_dirty ? "*" : "") + " - " + k_appName + " 3D");
}

void App3D::onCloseRequested() {
    if (m_quitConfirmed || !m_dirty) return;
    glfwSetWindowShouldClose(m_window, GLFW_FALSE);
    request(DiscardingAction::Quit);
}

std::filesystem::path App3D::suggestedExportPath(const char* suffix) const {
    const std::filesystem::path name = !m_path.empty() ? m_path : m_example != nullptr ? std::filesystem::path(m_example->file) : std::filesystem::path("flow3d");
    return name.parent_path() / std::filesystem::path(name.stem()).concat(suffix);
}

template <typename Text>
void App3D::exportCsv(const char* suffix, const Text& text) {
    const std::optional<std::filesystem::path> path = showSaveCsvDialog(m_window, suggestedExportPath(suffix));
    if (!path) return;
    std::string error;
    if (writeTextFile(*path, text(), error)) notify("Saved " + path->filename().string());
    else showErrorMessage(m_window, "Could not export the data", error);
}

void App3D::notify(std::string notice) {
    m_notice = std::move(notice);
    m_noticeUntil = glfwGetTime() + k_noticeSeconds;
}

void App3D::requestRecording(const RecordSettings& settings) {
    const bool gif = settings.format == VideoFormat::Gif;
    const std::optional<std::filesystem::path> path = showSaveVideoDialog(m_window, suggestedExportPath(gif ? ".gif" : ".mp4"), gif);
    if (path) m_recording.emplace(settings, *path, k_captureDelayFrames, false);
}

bool App3D::advanceRecording(double& dt) {
    const Recording::Tick tick = m_recording->tick(dt);
    const RecordSettings& settings = m_recording->settings();
    if (tick.first && settings.restart) {
        m_respawnParticles = true;
        m_dye.clear();
    }
    if (tick.first && settings.sweep) m_sweep.playOnce(m_recording->length());
    if (tick.capture && settings.turn && !tick.first) m_scene.view.camera.azimuth += 2.0 * std::numbers::pi / frameCount(settings);
    return tick.capture;
}

void App3D::captureVideoFrame() {
    int width = 0;
    int height = 0;
    std::string error;
    std::vector<std::uint8_t> pixels = m_appWindow.readPixels(m_viewPos, m_viewSize, width, height, error);
    if (m_recording->add(std::move(pixels), width, height, error)) finishRecording();
}

// Ends the recording (finished, stopped, or failed) and closes the file.
void App3D::finishRecording() {
    if (!m_recording) return;
    const RecordingResult result = m_recording->finish();
    m_recording.reset();
    if (result.settings.sweep) m_sweep.stop();
    if (!result.problem.empty()) {
        if (m_commandLine.batch()) {
            logMessage("Could not record the video " + result.path.string() + ": " + result.problem);
            m_exitCode = 1;
        } else {
            showErrorMessage(m_window, "Recording", result.problem);
        }
    } else if (result.saved && !m_commandLine.batch()) {
        notify(std::format("Saved {} ({:.1f} s)", result.path.filename().string(), result.seconds));
    }
}

void App3D::exportImage() {
    m_imagePath = showSavePngDialog(m_window, suggestedExportPath(".png"));
    m_captureDelay = k_captureDelayFrames;
}

bool App3D::writeImage(const std::filesystem::path& path, std::string& error) const {
    int width = 0;
    int height = 0;
    const std::vector<std::uint8_t> pixels = m_appWindow.readPixels(m_viewPos, m_viewSize, width, height, error);
    return !pixels.empty() && writePng(path, width, height, pixels.data(), error);
}

void App3D::captureIfDue() {
    if (!m_imagePath || --m_captureDelay > 0) return;
    std::string error;
    if (writeImage(*m_imagePath, error)) {
        notify("Saved " + m_imagePath->filename().string());
    } else {
        showErrorMessage(m_window, "Could not export image", error);
    }
    m_imagePath.reset();
}

void App3D::runBatchStep() {
    if (!m_commandLine.batch() || m_recording) return;
    if (m_batchFrames >= k_batchWarmupFrames) { // all is exported, and the video, if any, recorded
        m_quitConfirmed = true;
        glfwSetWindowShouldClose(m_window, GLFW_TRUE);
        return;
    }
    if (++m_batchFrames < k_batchWarmupFrames) return;
    const auto run = [this](const std::optional<std::filesystem::path>& path, const char* what, const auto& write) {
        std::string error;
        if (!path || write(*path, error)) return;
        logMessage(std::string("Could not export ") + what + " to " + path->string() + ": " + error);
        m_exitCode = 1;
    };
    const auto text = [](const auto& csv) {
        return [&csv](const std::filesystem::path& path, std::string& error) { return writeTextFile(path, csv(), error); };
    };
    run(m_commandLine.exportImage, "the image", [this](const std::filesystem::path& path, std::string& error) { return writeImage(path, error); });
    run(m_commandLine.exportField, "field data", text([this] { return fieldCsv(m_model, m_scene.view.box, k_exportNodes); }));
    run(m_commandLine.exportLines, "lines", text([this] { return linesCsv(m_model, m_streamlines); }));
    run(m_commandLine.exportSurface, "surfaces", text([this] { return surfaceCsv(m_model, m_bodies); }));
    if (m_commandLine.exportVideo) m_recording.emplace(exportVideoSettings(m_commandLine), *m_commandLine.exportVideo, 0, true);
}

// Flow time per second on screen: at the typical speed a particle crosses the box in k_crossingSeconds.
double App3D::animationTimeScale() const { return m_scene.view.box.size().x / (k_crossingSeconds * m_referenceSpeed); }

ParticleSettings App3D::particleSettings() const {
    const double diagonal = m_scene.view.box.diagonal();
    return {.box = m_scene.view.box, .maxAge = k_particleLifetime * animationTimeScale(), .maxStepLength = diagonal / 300.0, .guard = diagonal / 200.0};
}

void App3D::updateFlow() {
    m_flowDirty = false;
    const ViewSettings& view = m_scene.view;
    m_model = buildFlowModel(m_scene);
    m_warnings = sceneWarnings(m_scene, m_model);
    m_wallLeakage = wallLeakage(m_model.field, view.box);
    m_referenceSpeed = typicalSpeed(m_model.field, view.box);
    m_stagnationPoints = stagnationPoints(m_model, view.box, m_referenceSpeed);
    m_streamlines.clear();
    if (view.showStreamlines) {
        m_streamlines = computeStreamlines(
            m_model.field, {.box = view.box, .pattern = view.seeds, .density = view.density, .sheetOffset = view.sheetOffset},
            m_referenceSpeed);
    }
    m_bodies = findBodies(m_model.field, m_stagnationPoints, view.box);
    m_lowestCp.reset();
    const auto include = [this](double fastest) {
        if (m_model.freeStreamSpeed > 0.0) m_lowestCp = std::min(m_lowestCp.value_or(-0.25), pressureCoefficient(fastest, m_model.freeStreamSpeed));
    };
    for (const BodySurface& body : m_bodies) include(body.maxSpeed);
    for (const BodyLoads& body : m_model.bodyLoads) include(body.maxSpeed);
    // The pressure difference is endless at a sharp leading edge, so the first panels of the tips may be far
    // above the rest: the colours leave out the most loaded part of the wings.
    std::vector<std::pair<double, double>> loading; // ΔCp and area of every panel
    double area = 0.0;
    for (std::size_t w = 0; w < m_model.wingLoads.size(); ++w) {
        const VortexLattice& l = m_model.field.wings[w];
        for (std::size_t k = 0; k < l.controlPoints.size(); ++k) {
            const std::size_t corner = l.node(k / l.columns, k % l.columns);
            const double size = length(cross(l.corners[corner + l.columns + 2] - l.corners[corner], l.corners[corner + 1] - l.corners[corner + l.columns + 1]));
            loading.emplace_back(m_model.wingLoads[w].deltaCp[k], size);
            area += size;
        }
    }
    std::ranges::sort(loading, {}, [](const auto& panel) { return std::abs(panel.first); });
    m_loadingScale = 0.0;
    double covered = 0.0;
    for (const auto& [value, size] : loading) {
        m_loadingScale = std::abs(value);
        covered += size;
        if (covered >= k_loadingShare * area) break;
    }
    double negative = 0.0;
    for (const auto& [value, size] : loading) {
        if (std::signbit(value) && -value > 0.02 * m_loadingScale) negative += size;
    }
    m_negativeLoading = negative > k_negativeShare * area;
    buildMeshes();
}

// Samples the slice again and draws everything see-through: it and the walls.
void App3D::updateSlice() {
    const ViewSettings& view = m_scene.view;
    Mesh translucent;
    m_sliceLowestCp.reset();
    m_disturbanceScale = 0.0;
    if (view.slice.show && m_referenceSpeed > 0.0) {
        m_slice = sampleSlice(m_model.field, view.box, view.slice, k_sliceNodes);
        const SliceGrid drawn = view.showBodies ? closedAtBodies(m_slice, m_model.field) : m_slice;
        const auto seeThrough = [](Color color) { return (color & 0x00ffffffu) | (k_sliceAlpha << 24); };
        if (view.slice.quantity == SliceQuantity::Pressure && m_model.freeStreamSpeed > 0.0) {
            // The scale of the bodies, so that a colour means one thing.
            const double lowest = view.showBodies && m_lowestCp
                                      ? *m_lowestCp
                                      : std::min(-0.25, pressureCoefficient(highSpeed(m_slice, k_sliceFastShare), m_model.freeStreamSpeed));
            m_sliceLowestCp = lowest;
            addSlice(translucent, drawn, [&](Vec3 v) {
                return seeThrough(static_cast<Color>(pressureColor(pressureCoefficient(length(v), m_model.freeStreamSpeed), lowest)));
            });
        } else if (view.slice.quantity == SliceQuantity::Disturbance && m_model.freeStreamSpeed > 0.0) {
            const Vec3 stream = m_model.field.freeStream;
            // Not a scale made of rounding errors where there is nothing but the stream.
            m_disturbanceScale = std::max(highSpeed(m_slice, k_sliceFastShare, stream), 1e-3 * m_model.freeStreamSpeed);
            addSlice(translucent, drawn, [&](Vec3 v) { return seeThrough(speedColor(length(v - stream) / m_disturbanceScale)); });
        } else {
            const double top = k_speedScaleFactor * m_referenceSpeed;
            addSlice(translucent, drawn, [&](Vec3 v) { return seeThrough(speedColor(length(v) / top)); });
        }
    }
    for (const SymmetryPlane& wall : m_model.field.walls) {
        const std::vector<Vec3> outline = wallOutline(wall, view.box);
        if (outline.size() >= 3) addPolygon(translucent, outline, wall.normal.unit(), k_wallFill);
    }
    m_renderer.setTranslucent(translucent);
}

void App3D::buildMeshes() {
    const ViewSettings& view = m_scene.view;
    const double diagonal = view.box.diagonal();
    const double top = std::max(k_speedScaleFactor * m_referenceSpeed, 1e-12);
    const auto lineColor = [top](double speed) { return speedColor(speed / top); };

    Mesh opaque;
    for (const Streamline& line : m_streamlines) {
        addTube(opaque, line, k_tubeRadius * diagonal, lineColor);
        if (view.showArrows) addArrows(opaque, line, k_arrowSpacing * diagonal, k_arrowSize * diagonal, lineColor);
    }
    if (view.showBodies && m_lowestCp) {
        const auto bodyColor = [this](double speed) {
            return static_cast<Color>(pressureColor(pressureCoefficient(speed, m_model.freeStreamSpeed), *m_lowestCp));
        };
        for (const BodySurface& body : m_bodies) addBody(opaque, body, m_model.field, bodyColor);
        for (std::size_t b = 0; b < m_model.bodyLoads.size(); ++b) addBody(opaque, m_model.field.bodies[b], m_model.bodyLoads[b].velocities, m_model.field, bodyColor);
    } else if (view.showBodies) { // no stream, no Cp
        for (std::size_t b = 0; b < m_model.bodyLoads.size(); ++b) {
            addBody(opaque, m_model.field.bodies[b], m_model.bodyLoads[b].velocities, m_model.field, [](double) { return k_solidColor; });
        }
    }
    if (view.showStagnationPoints) {
        for (const StagnationPoint& p : m_stagnationPoints) addBall(opaque, p.position, k_pointRadius * diagonal, k_pointColor);
    }

    // The scene's own vortices come before their images. (Those of sources and doublets are only marked.)
    const auto addVortices = [&](const auto& vortices) {
        for (const auto& vortex : vortices) {
            const auto own = [&vortex](const SceneElement& e) {
                const auto* v = std::get_if<std::decay_t<decltype(vortex)>>(&e);
                return v != nullptr && *v == vortex;
            };
            if (std::ranges::any_of(m_scene.elements, own)) {
                addVortex(opaque, vortex, m_model.field, view.box, k_vortexRadius * diagonal, static_cast<Color>(k_vortexColor));
            }
        }
    };
    addVortices(m_model.field.lines);
    addVortices(m_model.field.rings);

    std::vector<LineVertex> lines;
    if (view.showAxes) {
        // The 12 edges of the region: corner i has x, y and z at the maximum where bits 0, 1 and 2 are set.
        const auto corners = view.box.corners();
        for (unsigned i = 0; i < 8; ++i) {
            for (unsigned bit = 1; bit < 8; bit <<= 1) {
                if ((i & bit) == 0) addLine(lines, corners[i], corners[i | bit], k_boxColor);
            }
        }
    }
    for (const SymmetryPlane& wall : m_model.field.walls) {
        const std::vector<Vec3> outline = wallOutline(wall, view.box);
        if (outline.size() < 3) continue;
        for (std::size_t i = 0; i < outline.size(); ++i) addLine(lines, outline[i], outline[(i + 1) % outline.size()], k_wallEdge);
    }
    for (std::size_t i = 0; view.showBodies && i < m_model.field.bodies.size(); ++i) {
        const SourcePanels& body = m_model.field.bodies[i];
        const double offset = k_wingLineOffset * diagonal;
        if (body.body == i) addBodyLines(lines, body, m_model.field, k_bodyGrid, offset);
        else if (view.showImages) addBodyLines(lines, body, FlowField{}, k_wingImage, offset, k_imageStride);
    }
    for (std::size_t i = 0; i < m_model.field.wings.size(); ++i) {
        const VortexLattice& lattice = m_model.field.wings[i];
        const double offset = k_wingLineOffset * diagonal;
        if (lattice.wing != i) { // an image: only its outline, behind the wall
            if (view.showWings && view.showImages) {
                FlowField everywhere;
                addWingLines(lines, lattice, everywhere, k_wingImage, 0, offset);
            }
            continue;
        }
        if (view.showWings) {
            const std::span<const double> deltaCp = i < m_model.wingLoads.size() ? std::span<const double>(m_model.wingLoads[i].deltaCp) : std::span<const double>();
            addWing(opaque, lattice, deltaCp, m_model.field, [this](double v) { return static_cast<Color>(loadingColor(v, m_loadingScale)); });
            addWingLines(lines, lattice, m_model.field, k_wingEdge, k_wingGrid, offset);
        }
        if (view.showWakes) addWake(opaque, lattice, m_model.field, view.box, k_wakeRadius * diagonal, k_wakeColor);
    }
    m_renderer.setOpaque(opaque);
    m_renderer.setLines(lines);
    m_sliceDirty = true;
}

// Moves the dye on and draws it anew.
void App3D::updateDye(double dt) {
    if (m_scene.rakes.empty() && m_dye.streaks().empty()) return;
    const FlowField& field = m_model.field;
    if (!(m_referenceSpeed > 0.0)) m_dye.clear();
    Mesh mesh;
    if (m_referenceSpeed > 0.0) {
        const double diagonal = m_scene.view.box.diagonal();
        const double timeScale = animationTimeScale();
        // A moved rake keeps feeding its streaks; another number of emitters starts new ones.
        std::vector<int> counts;
        std::vector<DyeEmitter> emitters;
        for (std::size_t i = 0; i < m_scene.rakes.size(); ++i) {
            for (const Vec3 p : emitterPositions(m_scene.rakes[i])) emitters.push_back({p, i});
            counts.push_back(m_scene.rakes[i].emitters);
        }
        if (counts != m_dyeEmitters) m_dye.detach();
        m_dyeEmitters = std::move(counts);

        m_dye.settings() = {.bounds = m_scene.view.box, .maxAge = k_dyeLifetime, .releaseInterval = k_dyeReleaseInterval, .maxStepLength = diagonal / 300.0, .maxSubsteps = 48};
        const double guard = diagonal / 400.0;
        const double longest = diagonal / 300.0;
        m_dye.step(
            dt, emitters, [&field, timeScale](Vec3 p) { return field.guidedVelocity(p) * timeScale; },
            [&field, guard](Vec3 p) { return field.follows(p) && field.singularDistance(p) >= guard; },
            [&field, longest](Vec3 p) { return std::min({longest, field.surfaceStep(p), 0.1 * field.singularDistance(p)}); });
        const DyeLook look{.radius = k_dyeRadius * diagonal, .pulse = k_dyePulse, .maxAge = k_dyeLifetime, .widestGap = k_dyeGap * diagonal};
        for (const DyeStreak& streak : m_dye.streaks()) {
            const auto colour = static_cast<Color>(dyeColor(streak.colour));
            addDye(mesh, streak, look, colour, dimmed(colour));
        }
    }
    m_renderer.setDye(mesh);
}

void App3D::renderScene(double dt) {
    const ViewSettings& view = m_scene.view;
    const bool particles = view.showParticles && m_referenceSpeed > 0.0;
    if (particles) {
        const ParticleSettings settings = particleSettings();
        if (std::exchange(m_respawnParticles, false)) m_particles.respawnAll(m_model.field, settings);
        m_particles.step(m_model.field, dt * animationTimeScale(), settings);
        m_renderer.setParticles(m_particles.particles());
    }
    updateDye(dt);
    const ImVec2 fbScale = ImGui::GetIO().DisplayFramebufferScale;
    m_renderer.render({.camera = view.camera,
                       .sceneRadius = length(view.camera.target - view.box.center()) + 0.75 * view.box.diagonal(),
                       .particles = particles,
                       .particleSpeedScale = static_cast<float>(1.0 / std::max(k_speedScaleFactor * m_referenceSpeed, 1e-12)),
                       .particleSize = k_particleSize * uiScale() * fbScale.x});
}

StatusLine App3D::statusLine() const {
    std::optional<Probe> probe;
    if (m_probe && m_referenceSpeed > 0.0 && m_model.field.inDomain(*m_probe)) {
        const Vec3 v = m_model.field.velocity(*m_probe);
        probe = Probe{.position = *m_probe, .velocity = v, .pressure = std::nullopt};
        if (m_model.freeStreamSpeed > 0.0) probe->pressure = pressureCoefficient(length(v), m_model.freeStreamSpeed);
    }
    return {.streamlines = m_streamlines.size(),
            .stagnationPoints = m_stagnationPoints.size(),
            .wallLeakage = m_wallLeakage,
            .panelLeakage = m_model.wings.empty() && m_model.bodies.empty() ? std::nullopt : std::optional(m_model.panelLeakage),
            .probe = probe,
            .warnings = m_warnings};
}

} // namespace
} // namespace pfl::flow3d

namespace pfl {

ModeResult runFlow3D(AppWindow& window, const CommandLine& commandLine) {
    flow3d::App3D app(window, commandLine);
    if (!app.init()) return {.next = std::nullopt, .scene = std::nullopt, .exitCode = 1};
    return app.run();
}

} // namespace pfl
