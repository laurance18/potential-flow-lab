// panels3d.hpp: everything round the 3D view: menu bar, toolbar, the Elements panel and the status bar.
//
// The Elements panel takes the place of the 2D mode's dialogs: every element's parameters are live, so
// the flow follows as they are dragged or typed.
#pragma once

#include "core3d/scene.hpp"
#include "core3d/streamlines.hpp"
#include "ui/menu_status.hpp"

#include <imgui.h>

#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace pfl::flow3d {

struct MenuState {
    bool canUndo = false;
    bool canRedo = false;
    bool canReloadShaders = false;
    bool hasFlow = false;  // something to export ...
    bool hasLines = false;
    bool hasSurfaces = false;
    bool hasWingLoads = false;
    double aspect = 1.4; // of the view, for the standard views
    MenuStatus status;   // the right end of the bar
};

struct MenuActions {
    bool newScene = false;
    bool open = false;
    bool save = false;
    bool saveAs = false;
    bool exportImage = false;
    bool exportField = false;
    bool exportSlice = false;
    bool exportLines = false;
    bool exportSurface = false;
    bool exportWingLoads = false;
    bool new2dWindow = false;
    bool startScreen = false;
    bool quit = false;
    bool undo = false;
    bool redo = false;
    bool clearAll = false;
    bool viewChanged = false; // a setting in scene.view was edited (not the camera or the slice)
    bool sliceChanged = false;
    bool sweep = false; // open the parameter sweep
    bool record = false;
    bool stopRecording = false;
    bool togglePerformance = false;
    bool verify = false; // open the physics checks
    bool helpGuide = false;
    bool helpConventions = false;
    bool helpShortcuts = false;
    bool helpAbout = false;
    bool reloadShaders = false;
    std::optional<std::size_t> example; // index into examples3d()
};

// Draws the menu bar and handles its shortcuts. The View menu edits `scene.view` in place.
MenuActions drawMenuBar(Scene& scene, const MenuState& state);

// The element type whose icon was clicked.
struct ToolbarResult3D {
    std::optional<ElementKind> element;
    bool rake = false;
};
ToolbarResult3D drawElementToolbar(ImVec2 pos, ImVec2 size);

struct ElementsPanelResult {
    bool edited = false; // a parameter changed (already applied to the scene)
    std::optional<std::size_t> remove;
    std::optional<std::size_t> selected; // an element was opened or used
    bool rakeEdited = false;             // a dye rake changed (likewise)
    std::optional<std::size_t> removeRake;
};

float elementsPanelWidth(float available);

// `reveal`: open this element and scroll to it (it was just added, or its marker was clicked).
ElementsPanelResult drawElementsPanel(ImVec2 pos, ImVec2 size, Scene& scene, const FlowModel& model,
                                      std::span<const BodySurface> bodies, std::optional<std::size_t> selected,
                                      std::optional<std::size_t> reveal);

// The flow at the point of the slice under the mouse.
struct Probe {
    Vec3 position;
    Vec3 velocity;
    std::optional<double> pressure; // Cp, with a free stream
};

struct StatusLine {
    std::size_t streamlines = 0;
    std::size_t stagnationPoints = 0;
    std::optional<double> wallLeakage; // largest |v . n| / |V| on the walls
    std::optional<double> panelLeakage; // ... and on the wings and solid bodies
    std::optional<Probe> probe;
    std::vector<std::string> warnings;
};
void drawStatusLine(ImVec2 pos, ImVec2 size, const StatusLine& status);

} // namespace pfl::flow3d
