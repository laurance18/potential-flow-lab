// app2d.cpp: the 2D mode: its scene, its menus and panels, and what it works out and draws every frame.
#include "app/app_mode.hpp"
#include "app/app_window.hpp"
#include "app/performance_meter.hpp"
#include "app/platform_win32.hpp"
#include "app/recording.hpp"
#include "core/dye.hpp"
#include "core/history.hpp"
#include "core/parameters.hpp"
#include "core/particles.hpp"
#include "core/scene.hpp"
#include "core/streamline.hpp"
#include "core/surface_pressure.hpp"
#include "core/sweep.hpp"
#include "core/vortex_motion.hpp"
#include "io/airfoil_io.hpp"
#include "io/data_export.hpp"
#include "io/examples.hpp"
#include "io/scene3d_io.hpp"
#include "io/scene_io.hpp"
#include "io/verification_checks.hpp"
#include "render/gl.hpp"
#include "render/particle_renderer.hpp"
#include "render/shader_sources.hpp"
#include "render/trail_renderer.hpp"
#include "ui/help_window.hpp"
#include "ui/main_menu.hpp"
#include "ui/motion_bar.hpp"
#include "ui/parameter_dialog.hpp"
#include "ui/parameter_panel.hpp"
#include "ui/plot_view.hpp"
#include "ui/record_dialog.hpp"
#include "ui/status_bar.hpp"
#include "ui/surface_panel.hpp"
#include "ui/style.hpp"
#include "ui/toolbar.hpp"
#include "ui/verification_window.hpp"

#include <GLFW/glfw3.h>
#include <imgui.h>

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <iterator>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace pfl {
namespace {

// Streamlines: traced a little beyond the view so panning shows lines at the edges.
constexpr double k_streamlineMargin = 0.05;
constexpr double k_singularRadiusPx = 3.0; // lines stop this many pixels from a singular point
// A stagnation point showing its dividing streamlines may move this fraction of the view at one
// update. Farther away it has gone, and whatever Newton's method found is a different point.
constexpr double k_dividingReach = 0.25;

// Contours: |V| (and Cp from it) is sampled on cells this many pixels wide; the |V| scale tops out
// at this multiple of the typical speed in the view, in this many bands.
constexpr float k_speedCellPx = 4.0f;
constexpr double k_speedScaleFactor = 2.0;
constexpr int k_speedBands = 10;

// Field CSV export: grid nodes across the view (rows follow from the aspect ratio).
constexpr int k_exportColumns = 201;

// Image export: frames drawn after the menu or file dialog closes, so neither is in the picture.
constexpr int k_captureDelayFrames = 3;
// Command-line exports: frames drawn first, so the plot layout and streamlines have settled.
constexpr int k_batchWarmupFrames = 6;

// Sweep export: steps computed in each frame for at most this long, so the window stays responsive.
constexpr double k_sweepFrameBudget = 0.03;
// A notice at the right end of the menu bar (a file saved) shows this long.
constexpr double k_noticeSeconds = 6.0;

// Tracer particles.
constexpr std::size_t k_particleCount = 4'000;
constexpr double k_crossingSeconds = 6.0;  // at the typical speed a particle crosses the view this fast
constexpr double k_particleLifetime = 6.0; // seconds before a particle respawns
constexpr float k_trailFade = 0.08f;       // fraction of the trail removed per frame
constexpr float k_pointSize = 2.0f;        // pixels

// Dye: released this often from every emitter, drawn in pulses of this length, kept this long
// (seconds of animation; at the typical speed dye crosses the view in k_crossingSeconds).
constexpr double k_dyeReleaseInterval = 1.0 / 30.0;
constexpr double k_dyePulseSeconds = 0.5;
constexpr double k_dyeLifetime = 15.0;

// The particle layer holds premultiplied colour; ImGui's default blending would darken it.
void premultipliedBlend(const ImDrawList*, const ImDrawCmd*) {
    glBlendFuncSeparate(GL_ONE, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
}

// Where new elements are placed: the view centre, rounded so the dialog shows tidy numbers.
Vec2 newElementPosition(const Rect& view) {
    const Vec2 c = view.center();
    const double step = std::pow(10.0, std::floor(std::log10(std::max(view.size().y, 1e-12))) - 1.0);
    return {std::round(c.x / step) * step + 0.0, std::round(c.y / step) * step + 0.0};
}

// A source-panel body with an outline drawn on the plot, where it was drawn: centred on its bounding
// box, which a and b span, so the outline is not stretched.
PanelBody drawnBody(std::vector<Vec2> outline) {
    Vec2 lo = outline.front();
    Vec2 hi = outline.front();
    for (const Vec2 p : outline) {
        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y)};
        hi = {std::max(hi.x, p.x), std::max(hi.y, p.y)};
    }
    PanelBody body{.shape = PanelShape::Custom, .position = (lo + hi) * 0.5, .semiAxisA = 0.5 * (hi.x - lo.x),
                   .semiAxisB = 0.5 * (hi.y - lo.y), .panels = 80};
    body.outline = std::move(outline);
    body.smooth = true;
    body.name = "drawn";
    return body;
}

// The Cp colour scale: from 1 (stagnation) down to the Cp of twice the typical speed in the view,
// rounded down to a band edge, so that it matches the |V| scale. At least -1, at most 24 bands.
struct PressureScale {
    double lowest = -3.0;
    int bands = 16;
};

PressureScale pressureScale(double typicalSpeed, double freeStreamSpeed) {
    const double raw = std::clamp(pressureCoefficient(k_speedScaleFactor * typicalSpeed, freeStreamSpeed), -23.0, -1.0);
    const double step = raw >= -5.0 ? 0.25 : raw >= -11.0 ? 0.5 : 1.0;
    const double lowest = std::floor(raw / step) * step;
    return {lowest, static_cast<int>(std::lround((1.0 - lowest) / step))};
}

// Actions that throw away the current scene, so they may need confirmation first.
enum class DiscardingAction { None, New, Open, Example, Verification, StartScreen, Quit };

class App {
public:
    App(AppWindow& window, CommandLine commandLine);
    ~App();
    App(const App&) = delete;
    App& operator=(const App&) = delete;

    bool init();
    ModeResult run();

private:
    bool initGraphics();
    void reloadShaders();
    void frame(double dt);

    // Scene management.
    void handleMenu(const MainMenuActions& actions);
    void request(DiscardingAction action);
    void perform(DiscardingAction action);
    void openScene();
    void openExample(const ExampleScene& example);
    void saveScene(bool askForPath);
    void importAirfoil();
    // `name`: the title of an untitled scene that is neither an example nor a file (a verification flow).
    void setScene(Scene scene, std::filesystem::path path, const ExampleScene* example = nullptr, std::string name = {});
    // `live`: one step of a drag; the particles keep flowing instead of starting over.
    void sceneEdited(bool live = false);
    void rebuildModel(bool live = false);
    void applyRakeChange(const RakeChange& change);
    void removeRake(std::size_t index);
    void rakesEdited();
    bool gestureActive() const;
    bool editInProgress() const;
    void commitEdit();
    void undo();
    void redo();
    void showSnapshot(SceneSnapshot snapshot);
    void updateTitle();
    void onCloseRequested();

    // Free vortices.
    void advanceVortices(double dt);
    void resetVortices();
    void toggleFreeVortices();
    void handleMotionBar(const MotionBarAction& action);
    MotionBarState motionBarState() const;
    // Paused on the way: the vortices, the particles and the dye all hold still.
    bool motionPaused() const { return vorticesMove(m_scene) && m_motion.started() && !m_motionPlaying; }

    // Exports.
    std::filesystem::path suggestedExportPath(const char* suffix) const;
    void exportImage();
    void exportField();
    void exportLines();
    void exportSurface();
    void exportSweep();
    void stepSweepExport();
    std::optional<float> sweepExportProgress() const;
    std::vector<std::uint8_t> readPlotPixels(int& width, int& height, std::string& error) const;
    bool writePlotImage(const std::filesystem::path& path, std::string& error) const;
    bool writeFieldCsv(const std::filesystem::path& path, std::string& error) const;
    bool writeLinesCsv(const std::filesystem::path& path, std::string& error) const;
    bool writeSurfaceCsv(const std::filesystem::path& path, std::string& error) const;
    void captureIfDue();
    void runBatchStep();
    void showNotice(std::string text);

    // Recording.
    void requestRecording(const RecordSettings& settings);
    bool advanceRecordingClock(double& dt);
    void captureVideoFrame();
    void finishRecording();

    // Per-frame work after the UI.
    void updateStreamlines();
    void traceDividingStreamlines();
    void renderParticles(double dt);
    void updateDye(double dt);
    double animationTimeScale(const Rect& view) const;
    bool particlesVisible() const;
    StatusInfo statusInfo() const;

    AppWindow& m_appWindow;
    GLFWwindow* m_window;
    ModeResult m_next; // where to go when this mode ends

    // GL resources; the window and its context outlive this object.
    std::unique_ptr<ParticleRenderer> m_particleRenderer;
    std::unique_ptr<TrailRenderer> m_trailRenderer;

    // The scene and what is derived from it. While vortices move, m_scene has them where they are now;
    // m_motion knows where they started, which is what is saved and what undo compares.
    Scene m_scene;
    VortexMotion m_motion;
    bool m_motionPlaying = false;
    FlowModel m_model;
    std::optional<FlowField> m_sampledField; // m_model.field with its vortex patches sampled over the view
    const FlowField& drawField() const { return m_sampledField ? *m_sampledField : m_model.field; }
    std::vector<std::string> m_warnings;
    std::filesystem::path m_path;
    const ExampleScene* m_example = nullptr; // the built-in example shown, until the scene is saved
    std::string m_sceneName;                 // a verification flow shown, until the scene is saved
    bool m_dirty = false;
    EditHistory m_history;
    bool m_uncommitted = false; // an edit since the last commit to m_history

    // UI state.
    PlotView m_plotView;
    bool m_clickToPlace = false; // toolbar switch: new elements are placed by clicking on the plot
    SurfacePanel m_surfacePanel;
    std::optional<Vec2> m_surfaceMarker; // surface point picked in the Cp panel (last frame)
    ParameterDialog m_dialog;
    ParameterPanel m_parameterPanel;
    bool m_showParameters = false;
    RecordDialog m_recordDialog;
    VerificationWindow m_verification{allVerificationChecks(), "Show in plot"};
    std::size_t m_pendingCheck = 0; // for DiscardingAction::Verification
    HelpWindow m_help;
    std::string m_notice;
    double m_noticeUntil = 0.0; // glfwGetTime() when the notice goes away
    bool m_showPerformance = true; // View > Performance stats
    PerformanceMeter m_performance;
    PlotViewResult m_plot; // plot geometry from the latest frame
    ImVec2 m_plotWindowPos{0.0f, 0.0f};  // the plot window (axes included), for image export
    ImVec2 m_plotWindowSize{0.0f, 0.0f};
    DiscardingAction m_pendingAction = DiscardingAction::None;
    std::size_t m_pendingExample = 0; // for DiscardingAction::Example
    bool m_confirmDiscard = false;
    bool m_quitConfirmed = false;

    // Streamlines, equipotentials, contours and body surfaces, recomputed when the flow, the view or
    // the plot settings change.
    StreamlineSet m_streamlines;
    StreamlineSet m_equipotentials;
    ContourMap m_contours;
    std::vector<BodySurface> m_surfaces;
    std::vector<AirfoilLoading> m_airfoils; // the thin airfoils' loading, with the surfaces
    double m_lowestCp = -3.0; // bottom of the Cp colour scale
    std::vector<Vec2> m_stagnationPoints;
    // Stagnation points clicked to show their dividing streamlines: not saved with the scene.
    std::vector<Vec2> m_dividingPoints;
    StreamlineSet m_dividingLines;
    bool m_dividingDirty = false; // a point was clicked; the flow and view are unchanged
    std::optional<Rect> m_streamlineView;
    bool m_streamlinesDirty = true;
    // Live changes and pans start from the lines shown (core/streamline.hpp); a new scene, a finished
    // edit or a new separation (zoom, density) seeds them afresh.
    bool m_freshStreamlines = true;
    double m_streamlineSeparation = 0.0;

    // Tracer particles.
    ParticleSystem m_particles{k_particleCount};
    double m_referenceSpeed = 0.0;
    double m_animationSpeed = 0.0; // the reference speed that sets the pace, see animationTimeScale()
    std::optional<Rect> m_particleView;
    bool m_respawnParticles = true;

    // Dye released by the scene's rakes.
    DyeSystem m_dye;

    // A pending File > Export image: written once the frame no longer shows the menu or dialog.
    struct ImageCapture {
        std::filesystem::path path;
        int framesLeft = k_captureDelayFrames;
    };
    std::optional<ImageCapture> m_imageCapture;

    std::optional<Recording> m_recording; // of the plot

    // A sweep CSV export in progress, computed a few steps per frame.
    struct SweepExport {
        std::filesystem::path path;
        Scene scene; // as it was when the export started
        ParameterRef parameter;
        Rect view;
        std::vector<double> values;
        std::size_t next = 0;
        std::vector<SweepSample> samples;
    };
    std::optional<SweepExport> m_sweepExport;

    // Command-line exports (then quit), if any were requested.
    CommandLine m_commandLine;
    int m_batchFrames = 0;
    bool m_batchExported = false; // the files are written; a video may still be recording
    int m_exitCode = 0;
};

App::App(AppWindow& window, CommandLine commandLine)
    : m_appWindow(window), m_window(window.handle()), m_commandLine(std::move(commandLine)) {
    glfwSetWindowUserPointer(m_window, this);
    glfwSetWindowCloseCallback(m_window, [](GLFWwindow* handle) {
        static_cast<App*>(glfwGetWindowUserPointer(handle))->onCloseRequested();
    });
}

App::~App() {
    glfwSetWindowCloseCallback(m_window, nullptr);
    glfwSetWindowUserPointer(m_window, nullptr);
}

bool App::init() {
    if (!initGraphics()) return false;
    m_help.setAboutInfo(m_appWindow.about());
    setScene(Scene{}, {});
    if (m_commandLine.scene) {
        SceneLoadResult result = loadSceneFile(*m_commandLine.scene);
        if (result.scene) {
            setScene(std::move(*result.scene), *m_commandLine.scene);
        } else {
            showErrorMessage(m_window, "Could not open scene", result.error);
            if (m_commandLine.batch()) return false;
        }
    }
    return true;
}

bool App::initGraphics() {
    m_particleRenderer = std::make_unique<ParticleRenderer>();
    m_trailRenderer = std::make_unique<TrailRenderer>();
    std::string error;
    if (!m_particleRenderer->init(error) || !m_trailRenderer->init(error)) {
        showFatalError("Potential Flow Lab - shader error", error);
        return false;
    }
    return true;
}

void App::reloadShaders() {
    std::string error;
    const bool particlesOk = m_particleRenderer->reloadShaders(error);
    const bool trailsOk = m_trailRenderer->reloadShaders(error);
    if (particlesOk && trailsOk) {
        logMessage("Shaders reloaded");
    } else {
        logMessage("Shader reload failed; keeping the previous programs.\n" + error);
    }
}

ModeResult App::run() {
    double dt = 0.0;
    while (!m_next.next && m_appWindow.nextFrame(dt)) {
        frame(dt);
        m_appWindow.present();
    }
    m_next.exitCode = m_exitCode;
    return m_next;
}

void App::frame(double dt) {
    int fbWidth = 0;
    int fbHeight = 0;
    glfwGetFramebufferSize(m_window, &fbWidth, &fbHeight);
    if (fbWidth <= 0 || fbHeight <= 0) return;
    const bool videoFrame = m_recording && advanceRecordingClock(dt);

    // Size the particle layer to the plot before the UI records draw commands that use its texture
    // (resizing recreates the texture). The plot size is last frame's; a change shows a frame later.
    const ImVec2 fbScale = ImGui::GetIO().DisplayFramebufferScale;
    const int layerWidth = static_cast<int>(m_plot.pixelSize.x * fbScale.x);
    const int layerHeight = static_cast<int>(m_plot.pixelSize.y * fbScale.y);
    if (particlesVisible() && layerWidth > 0 && layerHeight > 0) m_trailRenderer->resize(layerWidth, layerHeight);

    // --- UI -------------------------------------------------------------------------------
    m_appWindow.beginUi(m_imageCapture || m_commandLine.batch());

    // Free vortices, and then a playing sweep's parameter, move before anything is drawn.
    advanceVortices(dt);
    if (std::optional<ElementEdit> swept = m_parameterPanel.advance(m_scene, dt)) {
        m_scene = applyEdit(std::move(m_scene), *swept);
        sceneEdited(true);
    }

    // Not in command-line exports: nothing is watching, and the counters take a moment to start.
    m_performance.update(m_showPerformance && !m_commandLine.batch());
    const MainMenuState menuState{.canReloadShaders = shaderHotReloadAvailable(),
                                  .parameterPanel = m_showParameters,
                                  .performance = m_performance.stats(),
                                  .canUndo = m_history.canUndo() || m_uncommitted,
                                  .canRedo = m_history.canRedo() && !m_uncommitted,
                                  .recording = m_recording ? std::optional(m_recording->progress()) : std::nullopt,
                                  .notice = glfwGetTime() < m_noticeUntil ? m_notice : std::string()};
    const MainMenuActions actions = drawMainMenu(m_scene, m_scene.plot, menuState);

    const ImGuiViewport* viewport = ImGui::GetMainViewport();
    const ImVec2 workPos = viewport->WorkPos;
    const ImVec2 workSize = viewport->WorkSize;
    const float statusHeight = statusBarHeight();
    const float toolWidth = toolbarWidth();
    const float motionHeight = m_scene.motion.freeVortices ? motionBarHeight() : 0.0f;
    const float bodyHeight = std::max(workSize.y - statusHeight - motionHeight, 1.0f);

    const ToolbarAction tool = drawToolbar(workPos, ImVec2(toolWidth, bodyHeight),
                                           {.clickToPlace = m_clickToPlace,
                                            .placing = m_plotView.placing(),
                                            .placingRake = m_plotView.placingRake(),
                                            .drawingBody = m_plotView.drawingBody()});
    if (tool.toggleClickToPlace) {
        m_clickToPlace = !m_clickToPlace;
        if (!m_clickToPlace) m_plotView.cancelPlacement();
    }
    if (tool.element) {
        // A uniform flow has no position to click.
        if (m_clickToPlace && *tool.element != ElementKind::Uniform) m_plotView.togglePlacement(*tool.element);
        else m_dialog.openNew(defaultElement(*tool.element, newElementPosition(m_scene.plot.view)));
    }
    if (tool.placeRake) m_plotView.toggleRakePlacement();
    if (tool.drawBody) m_plotView.toggleBodyDrawing();

    PlotLayers layers{.streamlines = m_streamlines,
                      .equipotentials = m_equipotentials,
                      .contours = m_contours,
                      .surfaces = {.bodies = m_surfaces, .lowestCp = m_lowestCp, .marker = m_surfaceMarker},
                      .particles = {},
                      .stagnationPoints = m_stagnationPoints,
                      .dividingPoints = m_dividingPoints,
                      .dividingLines = m_dividingLines,
                      .dye = {.streaks = m_dye.streaks(),
                              .maxAge = k_dyeLifetime,
                              .pulseLength = static_cast<int>(std::lround(k_dyePulseSeconds / k_dyeReleaseInterval))},
                      .vortexPaths = {}};
    if (m_scene.motion.freeVortices && m_scene.motion.showPaths) layers.vortexPaths = m_motion.paths();
    if (particlesVisible() && m_trailRenderer->texture() != 0) {
        layers.particles.texture = static_cast<ImTextureID>(m_trailRenderer->texture());
        layers.particles.beginBlend = premultipliedBlend;
    }
    // Side panels on the right: the parameters above the Cp panel when both are open.
    const bool surfacePanel = m_scene.plot.showSurfacePressure;
    const float available = workSize.x - toolWidth;
    const float panelWidth = surfacePanel      ? surfacePanelWidth(available)
                             : m_showParameters ? parameterPanelWidth(available)
                                                : 0.0f;
    m_plotWindowPos = ImVec2(workPos.x + toolWidth, workPos.y);
    m_plotWindowSize = ImVec2(std::max(workSize.x - toolWidth - panelWidth, 1.0f), bodyHeight);
    m_plot = m_plotView.draw(m_plotWindowPos, m_plotWindowSize, m_scene, m_model, layers);
    const ImVec2 panelPos(m_plotWindowPos.x + m_plotWindowSize.x, workPos.y);
    float parametersHeight = 0.0f;
    ParameterPanelResult parameters;
    if (m_showParameters) {
        parametersHeight = surfacePanel ? std::floor(0.45f * bodyHeight) : bodyHeight;
        parameters = m_parameterPanel.draw(panelPos, ImVec2(panelWidth, parametersHeight), m_scene, m_plot.limits,
                                           sweepExportProgress());
    }
    m_surfaceMarker.reset();
    if (surfacePanel) {
        m_surfaceMarker = m_surfacePanel.draw(ImVec2(panelPos.x, panelPos.y + parametersHeight),
                                              ImVec2(panelWidth, bodyHeight - parametersHeight), m_surfaces, m_airfoils,
                                              m_model);
    }
    m_scene.plot.view = m_plot.limits; // panning and zooming are saved with the scene, but are not "edits"
    if (m_plot.editRequest) m_dialog.openEdit(*m_plot.editRequest, m_scene.elements[*m_plot.editRequest]);
    if (m_plot.move && m_plot.move->index < m_scene.elements.size()) {
        SceneElement& element = m_scene.elements[m_plot.move->index];
        element = movedTo(std::move(element), m_plot.move->position);
        sceneEdited(true);
    }
    if (m_plot.drawnOutline) m_dialog.openNew(drawnBody(std::move(*m_plot.drawnOutline)));
    if (m_plot.placed) m_dialog.openNew(defaultElement(m_plot.placed->kind, m_plot.placed->position));
    if (m_plot.rakeChange) applyRakeChange(*m_plot.rakeChange);
    if (m_plot.rakeRemove) removeRake(*m_plot.rakeRemove);
    if (m_plot.dividingAdd) {
        m_dividingPoints.push_back(*m_plot.dividingAdd);
        m_dividingDirty = true;
    }
    if (m_plot.dividingRemove) {
        m_dividingPoints.erase(m_dividingPoints.begin() + static_cast<std::ptrdiff_t>(*m_plot.dividingRemove));
        m_dividingDirty = true;
    }
    if (!parameters.edits.empty()) {
        for (const ElementEdit& edit : parameters.edits) m_scene = applyEdit(std::move(m_scene), edit);
        sceneEdited(true);
    }
    if (parameters.exportSweep) exportSweep();
    if (parameters.cancelExport) m_sweepExport.reset();

    handleMenu(actions);

    if (const std::optional<ElementEdit> edit = m_dialog.draw(m_scene)) {
        m_scene = applyEdit(std::move(m_scene), *edit);
        sceneEdited();
    }
    const ImVec2 fbPerPoint = ImGui::GetIO().DisplayFramebufferScale;
    const ImVec2 recordedPixels(m_plotWindowSize.x * fbPerPoint.x, m_plotWindowSize.y * fbPerPoint.y);
    if (const std::optional<RecordSettings> settings = m_recordDialog.draw(recordedPixels)) requestRecording(*settings);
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

    if (motionHeight > 0.0f) {
        handleMotionBar(drawMotionBar(ImVec2(workPos.x, workPos.y + bodyHeight), ImVec2(workSize.x, motionHeight),
                                      m_scene.motion, motionBarState()));
    }
    drawStatusBar(ImVec2(workPos.x, workPos.y + bodyHeight + motionHeight), ImVec2(workSize.x, statusHeight), statusInfo());
    commitEdit();
    ImGui::Render();

    // --- Flow -----------------------------------------------------------------------------
    updateStreamlines();
    renderParticles(dt);
    updateDye(dt);
    stepSweepExport();

    // --- Screen ---------------------------------------------------------------------------
    m_appWindow.renderUi();

    // The back buffer now holds this frame; exports read it before it is swapped.
    captureIfDue();
    if (videoFrame) captureVideoFrame();
    runBatchStep();
}

void App::handleMenu(const MainMenuActions& actions) {
    if (actions.quit) request(DiscardingAction::Quit);
    if (actions.startScreen) request(DiscardingAction::StartScreen);
    if (actions.new3dWindow && !openAnotherWindow(AppMode::Flow3D)) {
        showErrorMessage(m_window, k_appName, "Could not open another window.");
    }
    if (actions.newScene) request(DiscardingAction::New);
    if (actions.open) request(DiscardingAction::Open);
    if (actions.example) {
        m_pendingExample = *actions.example;
        request(DiscardingAction::Example);
    }
    if (actions.save || actions.saveAs) saveScene(actions.saveAs);
    if (actions.importAirfoil) importAirfoil();
    if (actions.undo) undo();
    if (actions.redo) redo();
    if (actions.exportImage) exportImage();
    if (actions.exportField) exportField();
    if (actions.exportLines) exportLines();
    if (actions.exportSurface) exportSurface();
    if (actions.record) m_recordDialog.open(m_parameterPanel.sweepDescription(m_scene));
    if (actions.stopRecording) finishRecording();
    if (actions.toggleParameterPanel) {
        m_showParameters = !m_showParameters;
        if (!m_showParameters && !m_recording) m_parameterPanel.stop();
    }
    if (actions.toggleFreeVortices) toggleFreeVortices();
    if (actions.togglePerformance) m_showPerformance = !m_showPerformance;
    if (actions.verify) m_verification.open();
    if (actions.helpGuide) m_help.openGuide();
    if (actions.helpConventions) m_help.openConventions();
    if (actions.helpShortcuts) m_help.openShortcuts();
    if (actions.helpAbout) m_help.openAbout();
    if (actions.reloadShaders) reloadShaders();
    if (actions.resetView) m_plotView.setView(PlotSettings{}.view);
    if (actions.plotChanged) {
        m_dirty = true;
        m_streamlinesDirty = true;
        updateTitle();
    }

    const ElementsMenuAction& elements = actions.elements;
    if (elements.edit) m_dialog.openEdit(*elements.edit, m_scene.elements[*elements.edit]);
    if (elements.remove) {
        m_scene.elements.erase(m_scene.elements.begin() + static_cast<std::ptrdiff_t>(*elements.remove));
        m_motion.erased(*elements.remove);
        sceneEdited();
    }
    if ((actions.clearAll || elements.removeAll) && !m_scene.elements.empty()) {
        m_scene.elements.clear();
        sceneEdited();
    }
    if ((actions.clearAll || elements.removeAllRakes) && !m_scene.rakes.empty()) {
        m_scene.rakes.clear();
        m_dye.detach();
        rakesEdited();
    }
}

void App::request(DiscardingAction action) {
    if (m_dirty) {
        m_pendingAction = action;
        m_confirmDiscard = true;
    } else {
        perform(action);
    }
}

void App::perform(DiscardingAction action) {
    switch (action) {
    case DiscardingAction::New: setScene(Scene{}, {}); break;
    case DiscardingAction::Open: openScene(); break;
    case DiscardingAction::Example: openExample(exampleScenes()[m_pendingExample]); break;
    case DiscardingAction::Verification:
        setScene(allVerificationChecks()[m_pendingCheck].scene(), {}, nullptr, std::string("Verification: ") + allVerificationChecks()[m_pendingCheck].title);
        break;
    case DiscardingAction::StartScreen: m_next.next = AppMode::StartScreen; break;
    case DiscardingAction::Quit:
        m_quitConfirmed = true;
        glfwSetWindowShouldClose(m_window, GLFW_TRUE);
        break;
    case DiscardingAction::None: break;
    }
}

void App::openScene() {
    const std::optional<std::filesystem::path> path = showOpenSceneDialog(m_window);
    if (!path) return;
    if (sceneFileKind(*path) == SceneFileKind::Flow3D) { // the 3D mode opens it
        m_next = {.next = AppMode::Flow3D, .scene = *path};
        return;
    }
    SceneLoadResult result = loadSceneFile(*path);
    if (!result.scene) {
        showErrorMessage(m_window, "Could not open scene", result.error);
        return;
    }
    setScene(std::move(*result.scene), *path);
}

// Loaded as an untitled scene, so that Save asks where to put it rather than overwriting anything.
void App::openExample(const ExampleScene& example) {
    SceneLoadResult result = loadExampleScene(example);
    if (!result.scene) {
        showErrorMessage(m_window, "Could not open example", result.error);
        return;
    }
    setScene(std::move(*result.scene), {}, &example);
}

void App::saveScene(bool askForPath) {
    std::filesystem::path path = m_path;
    if (askForPath || path.empty()) {
        const std::optional<std::filesystem::path> chosen =
            showSaveSceneDialog(m_window, !path.empty() ? path
                                          : m_example != nullptr ? std::filesystem::path(m_example->file)
                                                                 : std::filesystem::path("scene.json"));
        if (!chosen) return;
        path = *chosen;
    }
    std::string error;
    if (!saveSceneFile(m_motion.startOf(m_scene), path, error)) {
        showErrorMessage(m_window, "Could not save scene", error);
        return;
    }
    m_path = path;
    m_example = nullptr;
    m_sceneName.clear();
    m_dirty = false;
    updateTitle();
}

// A new source-panel body from an airfoil file, placed at the view centre and opened in the dialog.
void App::importAirfoil() {
    const std::optional<std::filesystem::path> path = showOpenAirfoilDialog(m_window);
    if (!path) return;
    AirfoilLoadResult result = loadAirfoilFile(*path);
    if (!result.body) {
        showErrorMessage(m_window, "Could not import the airfoil", result.error);
        return;
    }
    result.body->position = newElementPosition(m_scene.plot.view);
    m_dialog.openNew(std::move(*result.body));
}

void App::setScene(Scene scene, std::filesystem::path path, const ExampleScene* example, std::string name) {
    m_scene = std::move(scene);
    m_path = std::move(path);
    m_example = example;
    m_sceneName = std::move(name);
    m_dirty = false;
    m_motion.begin(m_scene);
    m_motionPlaying = false;
    m_plotView.setView(m_scene.plot.view);
    m_dye.clear();
    m_dividingPoints.clear();
    m_parameterPanel.reset();
    m_history.reset(snapshotOf(m_scene));
    m_uncommitted = false;
    rebuildModel();
    updateTitle();
}

void App::sceneEdited(bool live) {
    m_dirty = true;
    m_uncommitted = true;
    m_motion.edited(m_scene);
    m_animationSpeed = 0.0; // measured again in the new flow
    rebuildModel(live);
    updateTitle();
}

void App::rebuildModel(bool live) {
    m_model = buildFlowModel(m_scene);
    m_sampledField.reset();
    m_warnings = sceneWarnings(m_scene, m_model);
    m_streamlinesDirty = true;
    if (live) return;
    m_freshStreamlines = true;
    m_respawnParticles = true;
    m_trailRenderer->clear();
}

void App::applyRakeChange(const RakeChange& change) {
    if (change.index && *change.index < m_scene.rakes.size()) {
        DyeRake& rake = m_scene.rakes[*change.index];
        // A moved rake keeps feeding its streaks; a different number of emitters starts new ones.
        if (rake.emitters != change.rake.emitters) m_dye.detach();
        rake = change.rake;
    } else {
        m_scene.rakes.push_back(change.rake);
        m_dye.detach();
    }
    rakesEdited();
}

void App::removeRake(std::size_t index) {
    if (index >= m_scene.rakes.size()) return;
    m_scene.rakes.erase(m_scene.rakes.begin() + static_cast<std::ptrdiff_t>(index));
    m_dye.detach();
    rakesEdited();
}

// Rakes are saved with the scene but do not change the flow.
void App::rakesEdited() {
    m_dirty = true;
    m_uncommitted = true;
    updateTitle();
}

// A drag on the plot, or a slider held or being typed into.
bool App::gestureActive() const {
    return ImGui::IsAnyItemActive() || ImGui::IsMouseDown(ImGuiMouseButton_Left) ||
           ImGui::IsMouseDown(ImGuiMouseButton_Right);
}

// A gesture or a playing sweep: the edit is not finished yet.
bool App::editInProgress() const { return gestureActive() || m_parameterPanel.playing(); }

// Edits go into the undo history once they are finished, so a whole gesture is one step.
void App::commitEdit() {
    if (!m_uncommitted || editInProgress()) return;
    m_history.commit(snapshotOf(m_motion.startOf(m_scene)));
    m_uncommitted = false;
}

void App::undo() {
    if (gestureActive()) return; // let go of the drag first
    m_parameterPanel.stop(); // a playing sweep would set its parameter again
    if (std::optional<SceneSnapshot> previous = m_history.undo(snapshotOf(m_motion.startOf(m_scene)))) showSnapshot(std::move(*previous));
    m_uncommitted = false;
}

void App::redo() {
    if (gestureActive()) return;
    m_parameterPanel.stop();
    if (std::optional<SceneSnapshot> next = m_history.redo(snapshotOf(m_motion.startOf(m_scene)))) showSnapshot(std::move(*next));
    m_uncommitted = false;
}

void App::showSnapshot(SceneSnapshot snapshot) {
    // Dye keeps flowing from rakes that are still there; added or removed rakes start new streaks.
    if (snapshot.rakes.size() != m_scene.rakes.size()) {
        m_dye.detach();
    } else {
        for (std::size_t i = 0; i < snapshot.rakes.size(); ++i) {
            if (snapshot.rakes[i].emitters != m_scene.rakes[i].emitters) m_dye.detach();
        }
    }
    // Undoing a change to the rakes leaves moving vortices on their way.
    const bool sameElements = snapshot.elements == m_motion.startOf(m_scene).elements;
    if (sameElements) snapshot.elements = m_scene.elements;
    restore(m_scene, std::move(snapshot));
    if (!sameElements) {
        m_motion.begin(m_scene);
        m_animationSpeed = 0.0;
    }
    m_dirty = true;
    rebuildModel();
    updateTitle();
}

// Moves the free vortices on by one frame. They wait while one of the elements is held or edited in the
// dialog, which would otherwise put it back to where it was when that began.
void App::advanceVortices(double dt) {
    if (!vorticesMove(m_scene)) m_motionPlaying = false;
    if (!m_motionPlaying || dt <= 0.0 || m_plot.elementHeld || m_dialog.isOpen()) return;
    m_motion.advance(m_scene, dt * animationTimeScale(m_plot.limits));
    if (m_motion.collision()) m_motionPlaying = false;
    rebuildModel(true);
    updateStreamlines(); // now rather than after the UI, so that the lines are drawn around the vortices, not behind them
}

void App::resetVortices() {
    m_motion.reset(m_scene);
    m_motionPlaying = false;
    m_animationSpeed = 0.0;
    m_dye.clear();
    rebuildModel();
}

void App::toggleFreeVortices() {
    m_scene.motion.freeVortices = !m_scene.motion.freeVortices;
    resetVortices();
    m_dirty = true;
    updateTitle();
}

void App::handleMotionBar(const MotionBarAction& action) {
    if (action.togglePlay) m_motionPlaying = !m_motionPlaying;
    if (action.reset) resetVortices();
    if (action.settingsChanged) {
        m_dirty = true;
        updateTitle();
    }
}

MotionBarState App::motionBarState() const {
    MotionBarState state{.playing = m_motionPlaying,
                         .time = m_motion.time(),
                         .obstacle = motionObstacle(m_scene),
                         .collision = std::nullopt};
    if (const std::optional<VortexCollision>& collision = m_motion.collision()) {
        std::string who;
        for (std::size_t i = 0; i < collision->elements.size(); ++i) {
            if (i > 0) who += i + 1 == collision->elements.size() ? " and " : ", ";
            who += std::format("#{}", collision->elements[i] + 1);
        }
        // Rounded first, so that a point next to an axis does not read -0 or 1e-7.
        const auto tidy = [](double x) { return std::round(x * 1e3) / 1e3 + 0.0; };
        state.collision = std::format("{} met at ({:.4g}, {:.4g}).", who, tidy(collision->position.x), tidy(collision->position.y));
    }
    return state;
}

void App::updateTitle() {
    const std::string name = !m_path.empty()        ? m_path.filename().string()
                             : m_example != nullptr ? std::string(m_example->title) + " (example)"
                             : !m_sceneName.empty() ? m_sceneName
                                                    : std::string("Untitled");
    m_appWindow.setTitle(name + (m_dirty ? "*" : "") + " - " + k_appName);
}

void App::onCloseRequested() {
    if (m_quitConfirmed || !m_dirty) return;
    glfwSetWindowShouldClose(m_window, GLFW_FALSE);
    request(DiscardingAction::Quit);
}

void App::updateStreamlines() {
    const Rect view = m_plot.limits;
    if (m_plot.pixelSize.x <= 0.0f || m_plot.pixelSize.y <= 0.0f) return;
    if (!m_streamlinesDirty && m_streamlineView == view) {
        if (m_dividingDirty) traceDividingStreamlines();
        return;
    }

    if (m_model.field.patches) m_sampledField = m_model.field.sampled(view.expanded(k_streamlineMargin));
    const FlowField& field = drawField();
    m_referenceSpeed = typicalSpeed(field, view);
    if (!m_motion.started() || !(m_animationSpeed > 0.0)) {
        m_animationSpeed = m_referenceSpeed;
        if (vorticesMove(m_scene)) {
            for (const SceneElement& e : m_scene.elements) {
                if (isFreeVortex(e)) m_animationSpeed = std::max(m_animationSpeed, length(m_model.field.velocity(*anchorPoint(e))));
            }
        }
    }
    const double separation = view.size().y / std::max(m_scene.plot.streamlineDensity, 1);
    const bool keepLines = !m_freshStreamlines && std::abs(separation - m_streamlineSeparation) <= 1e-9 * separation;
    const std::vector<StreamlineSeed> lineSeeds = keepLines ? std::move(m_streamlines.seeds) : std::vector<StreamlineSeed>{};
    const std::vector<StreamlineSeed> equipotentialSeeds =
        keepLines ? std::move(m_equipotentials.seeds) : std::vector<StreamlineSeed>{};
    m_freshStreamlines = false;
    m_streamlineSeparation = separation;
    m_streamlines = {};
    m_equipotentials = {};
    m_contours = {};
    m_surfaces.clear();
    m_airfoils.clear();
    m_stagnationPoints.clear();
    if (!m_model.field.empty()) {
        const double worldPerPixel = view.size().x / m_plot.pixelSize.x;
        StreamlineSettings settings;
        settings.bounds = view.expanded(k_streamlineMargin);
        settings.separation = separation;
        settings.singularRadius = k_singularRadiusPx * worldPerPixel;
        settings.arrowSpacing = m_scene.plot.arrowSpacingPx * uiScale() * worldPerPixel;
        m_streamlines = computeStreamlines(field, settings, lineSeeds);

        if (m_scene.plot.showEquipotentials) {
            // Same spacing as the streamlines, so where the speed is typical the two families form
            // roughly square cells (a flow net).
            settings.orthogonal = true;
            settings.arrowSpacing = 0.0;
            m_equipotentials = computeStreamlines(field, settings, equipotentialSeeds);
        }
        const double freeStream = m_model.pressureReference();
        const PressureScale pressure = freeStream > 0.0 ? pressureScale(m_referenceSpeed, freeStream) : PressureScale{};
        m_lowestCp = pressure.lowest;
        m_contours.quantity = m_scene.plot.background;
        const bool speed = m_contours.quantity == Background::Speed;
        const bool cp = m_contours.quantity == Background::PressureCoefficient && freeStream > 0.0;
        if ((speed || cp) && m_referenceSpeed > 0.0) {
            const float cell = k_speedCellPx * uiScale();
            const int columns = static_cast<int>(std::ceil(m_plot.pixelSize.x / cell));
            const int rows = static_cast<int>(std::ceil(m_plot.pixelSize.y / cell));
            m_contours.values = sampleSpeed(field, view, columns, rows, settings.singularRadius);
            if (speed) {
                m_contours.high = k_speedScaleFactor * m_referenceSpeed;
                m_contours.bands = k_speedBands;
            } else {
                // Bernoulli: NaN outside the domain stays NaN, infinite speed gives Cp = -infinity.
                for (double& value : m_contours.values.values) value = pressureCoefficient(value, freeStream);
                m_contours.low = pressure.lowest;
                m_contours.high = 1.0;
                m_contours.bands = pressure.bands;
            }
        }
        if (m_scene.plot.showSurfacePressure) {
            m_surfaces = findBodySurfaces(m_model, view);
            for (std::size_t i = 0; i < m_model.field.vortexSheets.size(); ++i) {
                if (auto loading = airfoilLoading(m_model.field, i, m_model.freeStream)) m_airfoils.push_back(std::move(*loading));
            }
        }
        if (m_scene.plot.showStagnationPoints && m_referenceSpeed > 0.0) {
            m_stagnationPoints = findStagnationPoints(field, view, m_referenceSpeed);
        }
    }
    traceDividingStreamlines();
    m_streamlineView = view;
    m_streamlinesDirty = false;
}

void App::traceDividingStreamlines() {
    m_dividingDirty = false;
    m_dividingLines = {};
    if (!m_scene.plot.showStagnationPoints) return; // back with the markers, which are what is clicked

    // The points move with the flow. One that has gone is dropped; two that merged become one.
    const Rect view = m_plot.limits;
    const double reach = k_dividingReach * std::max(view.size().x, view.size().y);
    const double pixel = view.size().x / m_plot.pixelSize.x;
    std::vector<Vec2> followed;
    for (const Vec2 point : m_dividingPoints) {
        const std::optional<Vec2> moved = followStagnationPoint(drawField(), point, reach, m_referenceSpeed);
        if (!moved) continue;
        const bool known = std::ranges::any_of(followed, [&](Vec2 q) { return length(q - *moved) < pixel; });
        if (!known) followed.push_back(*moved);
    }
    m_dividingPoints = std::move(followed);

    const Rect bounds = view.expanded(k_streamlineMargin);
    for (const Vec2 point : m_dividingPoints) {
        StreamlineSet set = dividingStreamlines(drawField(), point, m_stagnationPoints, bounds);
        std::ranges::move(set.lines, std::back_inserter(m_dividingLines.lines));
        m_dividingLines.arrows.insert(m_dividingLines.arrows.end(), set.arrows.begin(), set.arrows.end());
    }
}

bool App::particlesVisible() const { return m_scene.plot.showParticles && !m_model.field.empty(); }

void App::renderParticles(double dt) {
    if (!particlesVisible() || m_trailRenderer->width() == 0) return;
    const Rect view = m_plot.limits;
    if (m_particleView != view) {
        m_particleView = view;
        m_trailRenderer->clear(); // old trails would be in the wrong place
    }

    const double timeScale = animationTimeScale(view);
    ParticleSettings& settings = m_particles.settings();
    settings.bounds = view;
    settings.maxStepLength = view.size().x / 300.0;
    settings.maxAge = k_particleLifetime * timeScale;

    const FlowField& field = drawField();
    const double guard = view.size().x / 150.0;
    const auto valid = [&field, guard](Vec2 p) { return field.inDomain(p) && !field.nearSingularity(p, guard); };
    if (m_respawnParticles) {
        m_particles.respawnAll(valid);
        m_respawnParticles = false;
    }
    const bool paused = motionPaused();
    if (timeScale > 0.0 && !paused) {
        m_particles.step(dt * timeScale, [&field](Vec2 p) { return field.velocity(p); }, valid);
    }

    m_particleRenderer->upload(m_particles.particles());
    ParticleView particleView;
    particleView.center = view.center();
    particleView.halfExtent = view.size() * 0.5;
    particleView.speedScale = static_cast<float>(1.0 / std::max(2.0 * m_referenceSpeed, 1e-12));
    particleView.pointSize = k_pointSize * uiScale();

    m_trailRenderer->begin(!m_scene.plot.particleTrails ? 1.0f : paused ? 0.0f : k_trailFade);
    m_particleRenderer->draw(particleView);
    m_trailRenderer->end();
}

void App::updateDye(double dt) {
    if (m_scene.rakes.empty() && m_dye.streaks().empty()) return;
    const FlowField& field = drawField();
    if (field.empty()) {
        m_dye.clear();
        return;
    }
    if (motionPaused()) return;
    const Rect view = m_plot.limits;
    const double timeScale = animationTimeScale(view);
    if (!(timeScale > 0.0)) return;

    DyeSettings& settings = m_dye.settings();
    settings.bounds = view.expanded(0.25);
    settings.maxAge = k_dyeLifetime;
    settings.releaseInterval = k_dyeReleaseInterval;
    settings.maxStepLength = view.size().x / 300.0;

    std::vector<DyeEmitter> emitters;
    for (std::size_t i = 0; i < m_scene.rakes.size(); ++i) {
        for (const Vec2 p : emitterPositions(m_scene.rakes[i])) emitters.push_back({p, i});
    }
    // Dye is advected in animation time, so its lifetime and release interval are in seconds.
    const double guard = view.size().x / 300.0;
    m_dye.step(
        dt, emitters, [&field, timeScale](Vec2 p) { return field.velocity(p) * timeScale; },
        [&field, guard](Vec2 p) { return field.inDomain(p) && !field.nearSingularity(p, guard); });
}

// Animation time runs so that a particle at the typical speed crosses the view in k_crossingSeconds.
// While vortices move, that speed is the one at the start, so that time runs evenly, or the fastest
// vortex's if it is higher.
double App::animationTimeScale(const Rect& view) const {
    if (!(m_animationSpeed > 0.0)) return 0.0;
    const double speed = vorticesMove(m_scene) ? m_scene.motion.speed : 1.0;
    return speed * view.size().x / (k_crossingSeconds * m_animationSpeed);
}

std::filesystem::path App::suggestedExportPath(const char* suffix) const {
    if (m_path.empty()) {
        const std::filesystem::path name = m_example != nullptr ? std::filesystem::path(m_example->file).stem() : "flow";
        return std::filesystem::path(name).concat(suffix);
    }
    return m_path.parent_path() / std::filesystem::path(m_path.stem()).concat(suffix);
}

void App::exportImage() {
    const std::optional<std::filesystem::path> path = showSavePngDialog(m_window, suggestedExportPath(".png"));
    if (path) m_imageCapture = ImageCapture{.path = *path};
}

void App::exportField() {
    const std::optional<std::filesystem::path> path = showSaveCsvDialog(m_window, suggestedExportPath("_field.csv"));
    std::string error;
    if (path && !writeFieldCsv(*path, error)) showErrorMessage(m_window, "Could not export field data", error);
}

void App::exportLines() {
    const std::optional<std::filesystem::path> path = showSaveCsvDialog(m_window, suggestedExportPath("_lines.csv"));
    std::string error;
    if (path && !writeLinesCsv(*path, error)) showErrorMessage(m_window, "Could not export lines", error);
}

void App::exportSurface() {
    const std::optional<std::filesystem::path> path = showSaveCsvDialog(m_window, suggestedExportPath("_surface.csv"));
    std::string error;
    if (path && !writeSurfaceCsv(*path, error)) showErrorMessage(m_window, "Could not export surface Cp", error);
}

// The plot window, axes included.
std::vector<std::uint8_t> App::readPlotPixels(int& width, int& height, std::string& error) const {
    return m_appWindow.readPixels(m_plotWindowPos, m_plotWindowSize, width, height, error);
}

bool App::writePlotImage(const std::filesystem::path& path, std::string& error) const {
    int width = 0;
    int height = 0;
    const std::vector<std::uint8_t> pixels = readPlotPixels(width, height, error);
    return !pixels.empty() && writePng(path, width, height, pixels.data(), error);
}

bool App::writeFieldCsv(const std::filesystem::path& path, std::string& error) const {
    const Rect view = m_plot.limits;
    const int rows = std::max(2, static_cast<int>(std::lround((k_exportColumns - 1) * view.size().y / view.size().x)) + 1);
    return writeTextFile(path, fieldCsv(m_model, view, k_exportColumns, rows), error);
}

bool App::writeLinesCsv(const std::filesystem::path& path, std::string& error) const {
    return writeTextFile(path, linesCsv(m_streamlines, m_equipotentials), error);
}

bool App::writeSurfaceCsv(const std::filesystem::path& path, std::string& error) const {
    if (const char* reason = m_model.noPressureReason(); reason != nullptr && m_model.freeStreamSpeed > 0.0) {
        error = reason;
        return false;
    }
    if (!(m_model.freeStreamSpeed > 0.0)) {
        error = "Surface Cp needs a free stream: add a uniform flow.";
        return false;
    }
    const std::vector<BodySurface> bodies = findBodySurfaces(m_model, m_plot.limits);
    if (bodies.empty()) {
        error = "No body surface was found in the flow.";
        return false;
    }
    return writeTextFile(path, surfaceCsv(bodies, m_model), error);
}

void App::captureIfDue() {
    if (!m_imageCapture || --m_imageCapture->framesLeft > 0) return;
    std::string error;
    if (!writePlotImage(m_imageCapture->path, error)) showErrorMessage(m_window, "Could not export image", error);
    m_imageCapture.reset();
}

void App::exportSweep() {
    const std::optional<SweepSetup> setup = m_parameterPanel.sweep(m_scene);
    if (!setup || m_sweepExport) return;
    const std::optional<std::filesystem::path> path = showSaveCsvDialog(m_window, suggestedExportPath("_sweep.csv"));
    if (!path) return;
    m_sweepExport = SweepExport{.path = *path,
                                .scene = m_scene,
                                .parameter = setup->parameter,
                                .view = m_plot.limits,
                                .values = sweepValues(setup->from, setup->to, setup->steps)};
}

// Finding the bodies takes a while, so the sweep runs a few steps per frame and the window stays
// responsive (the panel shows the progress).
void App::stepSweepExport() {
    if (!m_sweepExport) return;
    SweepExport& job = *m_sweepExport;
    const double start = glfwGetTime();
    while (job.next < job.values.size() && glfwGetTime() - start < k_sweepFrameBudget) {
        if (std::optional<SweepSample> sample = sampleSweep(job.scene, job.parameter, job.values[job.next], job.view)) {
            job.samples.push_back(std::move(*sample));
        }
        ++job.next;
    }
    if (job.next < job.values.size()) return;

    std::string error;
    if (writeTextFile(job.path, sweepCsv(job.samples), error)) {
        showNotice(std::format("Saved {} ({} steps)", job.path.filename().string(), job.samples.size()));
    } else {
        showErrorMessage(m_window, "Could not export the sweep", error);
    }
    m_sweepExport.reset();
}

std::optional<float> App::sweepExportProgress() const {
    if (!m_sweepExport) return std::nullopt;
    return static_cast<float>(m_sweepExport->next) / static_cast<float>(std::max<std::size_t>(m_sweepExport->values.size(), 1));
}

void App::showNotice(std::string text) {
    m_notice = std::move(text);
    m_noticeUntil = glfwGetTime() + k_noticeSeconds;
}

void App::requestRecording(const RecordSettings& settings) {
    const bool gif = settings.format == VideoFormat::Gif;
    const std::optional<std::filesystem::path> path =
        showSaveVideoDialog(m_window, suggestedExportPath(gif ? ".gif" : ".mp4"), gif);
    if (path) m_recording.emplace(settings, *path, k_captureDelayFrames, false);
}

// Sets `dt` to the animation's while recording. Returns whether this frame goes into the video.
bool App::advanceRecordingClock(double& dt) {
    const Recording::Tick tick = m_recording->tick(dt);
    if (tick.first && m_recording->settings().restart) {
        if (vorticesMove(m_scene)) {
            resetVortices();
            m_motionPlaying = true;
        }
        m_respawnParticles = true;
        m_trailRenderer->clear();
        m_dye.clear();
    }
    if (tick.first && m_recording->settings().sweep) m_parameterPanel.playOnce(m_recording->length());
    return tick.capture;
}

void App::captureVideoFrame() {
    int width = 0;
    int height = 0;
    std::string error;
    std::vector<std::uint8_t> pixels = readPlotPixels(width, height, error);
    if (m_recording->add(std::move(pixels), width, height, error)) finishRecording();
}

// Ends the recording (finished, stopped, or failed) and closes the file.
void App::finishRecording() {
    if (!m_recording) return;
    const RecordingResult result = m_recording->finish();
    m_recording.reset();
    if (result.settings.sweep) m_parameterPanel.stop();
    if (!result.problem.empty()) {
        if (m_commandLine.batch()) {
            logMessage("Could not record the video " + result.path.string() + ": " + result.problem);
            m_exitCode = 1;
        } else {
            showErrorMessage(m_window, "Recording", result.problem);
        }
    } else if (result.saved && !m_commandLine.batch()) {
        showNotice(std::format("Saved {} ({:.1f} s)", result.path.filename().string(), result.seconds));
    }
}

void App::runBatchStep() {
    if (!m_commandLine.batch() || m_recording) return;
    if (m_batchExported) { // and the video, if any, is recorded
        m_quitConfirmed = true;
        glfwSetWindowShouldClose(m_window, GLFW_TRUE);
        return;
    }
    if (++m_batchFrames < k_batchWarmupFrames || m_streamlinesDirty) return;
    const auto run = [this](const std::optional<std::filesystem::path>& path, const char* what, auto write) {
        std::string error;
        if (!path || (this->*write)(*path, error)) return;
        logMessage(std::string("Could not export ") + what + " to " + path->string() + ": " + error);
        m_exitCode = 1;
    };
    run(m_commandLine.exportImage, "the image", &App::writePlotImage);
    run(m_commandLine.exportField, "field data", &App::writeFieldCsv);
    run(m_commandLine.exportLines, "lines", &App::writeLinesCsv);
    run(m_commandLine.exportSurface, "surface Cp", &App::writeSurfaceCsv);
    m_batchExported = true;
    if (m_commandLine.exportVideo) {
        m_motionPlaying = vorticesMove(m_scene);
        m_recording.emplace(exportVideoSettings(m_commandLine), *m_commandLine.exportVideo, 0, true);
    }
}

StatusInfo App::statusInfo() const {
    StatusInfo info;
    info.streamlineCount = m_streamlines.lines.size();
    info.warnings = m_warnings;

    const FlowField& field = m_model.field;
    if (m_plot.mouse) {
        ProbeInfo probe;
        probe.position = *m_plot.mouse;
        probe.inDomain = field.inDomain(probe.position);
        if (const SourcePanels* body = field.panelBodyAt(probe.position)) probe.insideBody = body->element + 1;
        if (probe.inDomain) {
            probe.velocity = field.velocity(probe.position);
            if (const double reference = m_model.pressureReference(); reference > 0.0) {
                probe.pressureCoefficient = pressureCoefficient(length(probe.velocity), reference);
            }
        }
        info.probe = probe;
    }

    for (std::size_t i = 0; i < m_scene.elements.size(); ++i) {
        const auto* wall = std::get_if<SymmetryWall>(&m_scene.elements[i]);
        if (wall == nullptr) continue;
        const WallCheck check = checkWall(field, *wall, m_plot.limits);
        if (check.samples == 0 || check.maxSpeed <= 0.0) continue;
        info.walls.push_back({i + 1, check.maxNormalSpeed / check.maxSpeed, check.samples});
    }
    for (const SourcePanels& body : field.panelBodies) {
        const double scale = std::max(m_model.freeStreamSpeed, 1e-300) * body.perimeter();
        info.panelBodies.push_back({.number = body.element + 1,
                                    .panels = static_cast<int>(body.size()),
                                    .relativeNormalSpeed = normalFlowResidual(body, field),
                                    .relativeNetSource = std::abs(body.netSource) / scale});
    }
    for (const VortexSheet& sheet : field.vortexSheets) {
        info.panelBodies.push_back({.number = sheet.element + 1,
                                    .panels = static_cast<int>(sheet.size()),
                                    .relativeNormalSpeed = sheetNormalFlowResidual(sheet, field),
                                    .airfoil = true,
                                    .circulation = sheet.circulation});
    }
    std::ranges::sort(info.panelBodies, {}, &PanelStatus::number);
    return info;
}

} // namespace

ModeResult runFlow2D(AppWindow& window, const CommandLine& commandLine) {
    App app(window, commandLine);
    if (!app.init()) return {.next = std::nullopt, .scene = std::nullopt, .exitCode = 1};
    return app.run();
}

} // namespace pfl
