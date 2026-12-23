// viewport3d.hpp: the 3D view in the middle of the window: the rendered picture, what is drawn over it
// (axis labels, element markers, colour scales, view buttons) and the mouse.
//
// Left drag turns the view, right or middle drag (or Shift + left) moves it, the wheel zooms. A click on
// a marker selects its element. Dragging a marker moves the element across the view; the selected one also
// has an arrow along each axis to drag it by, and the arrow of a direction can be turned by its tip. A slice
// has a handle that moves it along its axis. Dye rakes are dragged by their ends or as a whole; Delete removes the
// one under the mouse.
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
    double disturbanceScale = 0.0;     // likewise for |V - V_inf| on a slice
    double loadingScale = 0.0;         // the ΔCp at the top of the wings' colour scale; 0 hides it
    bool negativeLoading = false;      // some ΔCp is below 0, so the scale goes down to -loadingScale
    std::optional<std::size_t> selected;
    bool handles = true;     // those to drag; off, like the buttons, while an image is saved
    bool viewButtons = true; // off while a video is recorded, too
};

// What the mouse holds from one frame to the next.
struct ViewportState {
    enum class Handle { Element, Direction, Slice, Rake, RakeStart, RakeEnd };
    struct Drag {
        Handle handle = Handle::Element;
        std::size_t index = 0;    // of the element or rake
        std::optional<Vec3> axis; // moves along it; without one, across the view
        Vec3 start;               // where the thing dragged was ...
        Vec3 grabbed;             // ... and the point of the plane or axis that the mouse took hold of
        bool moved = false;       // farther than a click allows
    };
    std::optional<Drag> drag;
};

struct ViewportResult {
    ImVec2 position;
    ImVec2 size;
    bool clicked = false;               // on a marker, or on nothing, which clears the selection
    std::optional<std::size_t> element; // the marker clicked or dragged
    bool edited = false;                // an element was moved or turned (already applied to the scene)
    bool sliceMoved = false;            // likewise scene.view.slice
    bool rakeEdited = false;            // likewise a rake
    std::optional<std::size_t> removeRake;
    std::optional<Vec3> probe;          // the point of the slice under the mouse
};

// Draws the view at `pos`. Gestures and the view buttons change `scene.view.camera`, handles the elements and the slice.
ViewportResult drawViewport(ImVec2 pos, ImVec2 size, Scene& scene, const FlowModel& model, const ViewportContent& content,
                            ViewportState& state);

// Standard directions to look from: along an axis, or the default three-quarter view.
enum class StandardView { Perspective, Front, Side, Top };
void setStandardView(ViewSettings& view, StandardView which, double aspect);

} // namespace pfl::flow3d
