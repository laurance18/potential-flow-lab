// scene.hpp: what the user builds, edits and saves: the element list (flows and symmetry walls),
// the dye rakes and the plot settings, and the flow model derived from it.
//
// buildFlowModel() turns a scene into the field that is actually evaluated: every flow element,
// the wall images of its sources, vortices (patches of them too) and doublets, and its uniform flows reduced to what the
// walls allow (see image_system.hpp). The UI shows warnings for configurations that are legal but
// easy to misread (coincident singularities, elements on a wall, truncated images, ...).
#pragma once

#include "core/dye.hpp"
#include "core/flow_element.hpp"
#include "core/flow_field.hpp"
#include "core/image_system.hpp"
#include "core/panel_method.hpp"
#include "core/vec2.hpp"
#include "core/vortex_patch.hpp"
#include "core/vortex_sheet.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <variant>
#include <vector>

namespace pfl {

using SceneElement =
    std::variant<UniformFlow, SourceSink, Vortex, VortexPatch, Doublet, SectorFlow, SymmetryWall, PanelBody, ThinAirfoil>;

// One per SceneElement alternative, in the same order.
enum class ElementKind { Uniform, SourceSink, Vortex, VortexPatch, Doublet, Sector, Wall, PanelBody, ThinAirfoil };
inline constexpr std::array<ElementKind, 9> k_elementKinds = {ElementKind::Uniform, ElementKind::SourceSink,
                                                               ElementKind::Vortex,  ElementKind::VortexPatch,
                                                               ElementKind::Doublet,
                                                               ElementKind::Sector,  ElementKind::Wall,
                                                               ElementKind::PanelBody, ElementKind::ThinAirfoil};

// Elements solved numerically (panel methods) rather than given in closed form.
inline bool isPanelKind(ElementKind kind) { return kind == ElementKind::PanelBody || kind == ElementKind::ThinAirfoil; }

inline ElementKind kindOf(const SceneElement& element) { return static_cast<ElementKind>(element.index()); }
const char* kindName(ElementKind kind);

// A new element with sensible default parameters, placed at `position` where that applies.
SceneElement defaultElement(ElementKind kind, Vec2 position);

// One-line parameter summary in UTF-8, e.g. "Λ = 6.283 at (1, 0)". Angles in degrees.
std::string describe(const SceneElement& element);

// Why the parameters are invalid, or nullopt if they are fine.
std::optional<std::string> sceneElementError(const SceneElement& element);

// The point an element is drawn at and dragged by: the position of a source, vortex, patch or doublet, the
// vertex of a sector, the reference point of a wall, the centre of a panel body, the middle of a
// thin airfoil's chord. nullopt for a uniform flow, which has none.
std::optional<Vec2> anchorPoint(const SceneElement& element);

// `element` translated so that its anchor point is at `position` (a uniform flow is unchanged).
SceneElement movedTo(SceneElement element, Vec2 position);

// Filled contour bands drawn under the streamlines.
enum class Background { None, Speed, PressureCoefficient };

struct PlotSettings {
    Rect view{{-4.0, -2.5}, {4.0, 2.5}};
    int streamlineDensity = 24; // streamlines across the view height
    bool showArrows = true;
    double arrowSpacingPx = 110.0; // screen distance between direction arrows along a streamline
    bool showImages = true;        // draw the wall images of elements
    bool showEquipotentials = false;
    Background background = Background::None;
    bool showSurfacePressure = false; // body surfaces coloured by Cp, pressure arrows and the Cp panel
    bool showStagnationPoints = true;
    bool showPanelStrengths = false; // the strength of every panel: lambda on the bodies, gamma on the airfoils
    bool showParticles = true;
    bool particleTrails = true;
};

// Free vortices (core/vortex_motion.hpp): when on, the 2D mode lets them drift with the flow.
struct MotionSettings {
    bool freeVortices = false;
    bool showPaths = true; // draw where they have been
    double speed = 1.0;    // of the animation, relative to the pace the program chooses

    friend bool operator==(const MotionSettings&, const MotionSettings&) = default;
};

struct Scene {
    std::vector<SceneElement> elements;
    std::vector<DyeRake> rakes; // flow visualization only; they do not change the flow
    PlotSettings plot;
    MotionSettings motion;
};

// A vortex or vortex patch that is not pinned.
bool isFreeVortex(const SceneElement& element);

// Why the vortices of this scene cannot move, or nullopt if they can. They move among uniform flows,
// sources, sinks, walls and other vortices.
std::optional<std::string> motionObstacle(const Scene& scene);

// The scene's vortices are free and nothing keeps them from moving, so the flow is unsteady.
bool vorticesMove(const Scene& scene);

struct FlowModel {
    FlowField field;                  // what is evaluated: flows (uniform ones constrained) + images
                                      // + the solved panel bodies
    std::vector<FlowElement> images;  // the wall images on their own, for drawing (a channel has
                                      // none: its images are in field.rows, see rowCopies())
    std::vector<SymmetryWall> walls;
    bool imagesExact = true;
    Vec2 freeStream;                  // sum of the constrained uniform flows
    double freeStreamSpeed = 0.0;     // |freeStream|
    bool steady = true;               // false while vortices move (vorticesMove())
    bool rotational = false;          // there is a vortex patch, whose fluid turns

    // The reference speed of Cp = 1 - |V|^2 / V_inf^2, or 0 if there is no Cp: without a free stream,
    // in an unsteady flow, where Bernoulli's equation has a d(phi)/dt term that this leaves out, and with
    // a vortex patch, inside which its constant changes from streamline to streamline.
    double pressureReference() const { return steady && !rotational ? freeStreamSpeed : 0.0; }
    // Why there is no Cp, or nullptr if there is.
    const char* noPressureReason() const;
};

// Panel bodies and thin airfoils are solved against the rest of the flow (images included) unless
// `solvePanels` is false, which leaves them out (for callers that only need the warnings).
FlowModel buildFlowModel(const Scene& scene, bool solvePanels = true);

// Human-readable notes about the scene (element numbers are 1-based, as in the Elements menu).
std::vector<std::string> sceneWarnings(const Scene& scene, const FlowModel& model);

// Numerical check that a wall is a streamline: velocity sampled along the part of the wall inside
// `region`, skipping points near singularities and outside the flow domain.
struct WallCheck {
    double maxNormalSpeed = 0.0; // largest |v . n|
    double maxSpeed = 0.0;       // largest |v|, for scale
    int samples = 0;
};
WallCheck checkWall(const FlowField& field, const SymmetryWall& wall, const Rect& region, int samples = 64);

} // namespace pfl
