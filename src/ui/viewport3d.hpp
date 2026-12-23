// viewport3d.hpp: the 3D view in the middle of the window: the rendered picture, what is drawn over it
// (axis labels, element markers, colour scales, view buttons) and the mouse.
//
// Left drag turns the view, right or middle drag (or Shift + left) moves it, the wheel zooms. A click on
// a marker selects its element.
#pragma once

#include "core3d/scene.hpp"

#include <imgui.h>

#include <cstddef>
#include <optional>
#include <span>

namespace pfl::flow3d {

struct ViewportContent {
    ImTextureID picture = 0; // bottom row first, as OpenGL has it; 0 before the first frame
    std::span<const StagnationPoint> stagnationPoints;
    double speedScale = 0.0;           // the speed at the top of the colour scale; 0 hides the scale
    std::optional<double> lowestCp;    // bottom of the Cp scale, if a body is coloured by Cp
    double loadingScale = 0.0;         // the ΔCp at the top of the wings' colour scale; 0 hides it
    bool negativeLoading = false;      // some ΔCp is below 0, so the scale goes down to -loadingScale
    std::optional<std::size_t> selected;
    bool controls = true; // the view buttons; off while an image is saved
};

struct ViewportResult {
    ImVec2 position;
    ImVec2 size;
    bool clicked = false;               // on a marker, or on nothing, which clears the selection
    std::optional<std::size_t> element; // the marker clicked
};

// Draws the view at `pos`. Gestures and the view buttons change `scene.view.camera`.
ViewportResult drawViewport(ImVec2 pos, ImVec2 size, Scene& scene, const FlowModel& model, const ViewportContent& content);

// Standard directions to look from: along an axis, or the default three-quarter view.
enum class StandardView { Perspective, Front, Side, Top };
void setStandardView(ViewSettings& view, StandardView which, double aspect);

} // namespace pfl::flow3d
