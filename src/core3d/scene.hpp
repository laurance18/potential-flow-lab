// scene.hpp: what the user builds, edits and saves in the 3D mode, and the flow model derived from it.
//
// Walls use the method of images, as in 2D: a mirrored source keeps its strength, a mirrored doublet
// or vortex ring has its axis mirrored, a mirrored vortex line turns the other way, and a uniform flow keeps only its part along every wall. One wall, or walls
// meeting at pi/k, close exactly; between parallel walls the images go on for ever, so they are cut
// off and FlowModel::imagesExact is false. A mirrored wing has the same circulation the other way round, and
// the wings are solved with their images there, as are the solid bodies.
#pragma once

#include "core3d/camera.hpp"
#include "core3d/dye.hpp"
#include "core3d/elements.hpp"
#include "core3d/flow_field.hpp"
#include "core3d/slice.hpp"

#include <optional>
#include <string>
#include <vector>

namespace pfl::flow3d {

// Where the streamlines of the free stream start: on a square grid across it, or on a single row.
enum class SeedPattern { Grid, HorizontalSheet, VerticalSheet };

struct ViewSettings {
    Box3 box{{-4.0, -2.5, -2.5}, {4.0, 2.5, 2.5}}; // the region shown
    Camera camera;
    SeedPattern seeds = SeedPattern::Grid;
    int density = 9;          // streamlines across the box
    double sheetOffset = 0.0; // of a sheet, from the middle of the box
    bool showStreamlines = true;
    bool showArrows = true;
    bool showBodies = true;
    bool showParticles = true;
    bool showStagnationPoints = true;
    bool showWings = true; // coloured by the pressure difference
    bool showWakes = true; // ... with their trailing vortices
    SliceSettings slice;
    bool showImages = true;
    bool showAxes = true;
};

struct Scene {
    std::vector<SceneElement> elements;
    std::vector<DyeRake> rakes;
    ViewSettings view;
};

struct FlowModel {
    FlowField field;                  // what is evaluated
    std::vector<SceneElement> images; // the wall images on their own, for drawing
    bool imagesExact = true;
    double freeStreamSpeed = 0.0; // the Cp reference
    // One of each per wing, in the order of the scene and of FlowField::wings. No loads without a stream.
    std::vector<Wing> wings;
    std::vector<WingLoads> wingLoads;
    double wakeDragArea = 0.0; // of all the wings together (vortex_lattice.hpp)
    // One of each per solid body, likewise.
    std::vector<Body> bodies;
    std::vector<BodyLoads> bodyLoads;
    double panelLeakage = 0.0; // the largest flow through the wings (wingLeakage()) and bodies
};

FlowModel buildFlowModel(const Scene& scene);

// The stagnation points in `box`: those in the flow (findStagnationPoints()) and those on the solid bodies.
std::vector<StagnationPoint> stagnationPoints(const FlowModel& model, const Box3& box, double referenceSpeed);

// `p` mirrored in the wall.
Vec3 reflect(Vec3 p, const SymmetryPlane& wall);

// Human-readable notes about the scene (element numbers are 1-based, as in the Elements panel).
std::vector<std::string> sceneWarnings(const Scene& scene, const FlowModel& model);

// Numerical check that the walls are stream surfaces: the largest |v . n| over points spread across
// every wall inside `box`, relative to the largest |v| there. nullopt if no wall is in the box.
std::optional<double> wallLeakage(const FlowField& field, const Box3& box, int samples = 24);

// The part of a wall inside `box`: the corners of a convex polygon in order, empty if it misses.
std::vector<Vec3> wallOutline(const SymmetryPlane& wall, const Box3& box);

} // namespace pfl::flow3d
