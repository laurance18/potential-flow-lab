// scene3d_io.hpp: save/load 3D scenes as versioned JSON, and tell 2D and 3D scene files apart.
//
// The same idea as scene_io.hpp with its own format name, so neither mode misreads the other's files:
//     {"format": "pfl-scene-3d", "version": 1,
//      "elements": [{"type": "uniform", "speed": 1, "azimuth_deg": 0, "elevation_deg": 0},
//                   {"type": "source", "strength": 12.6, "x": 0, "y": 0, "z": 0},
//                   {"type": "doublet", "strength": 6.28, "x": 0, "y": 0, "z": 0,
//                    "azimuth_deg": 0, "elevation_deg": 0},
//                   {"type": "wall", "x": 0, "y": 0, "z": -1.5, "azimuth_deg": 0, "elevation_deg": 90},
//                   {"type": "wing", "x": 0, "y": 0, "z": 0, "span": 4, "root_chord": 1, "tip_chord": 0.6,
//                    "sweep_deg": 20, "incidence_deg": 5, ...}],
//      "view": {"x_min": -4, "x_max": 4, ...}}
// What a wing leaves out has the default of core3d/elements.hpp, and its tip chord that of its root.
// A wall's angles are those of its normal, which points into the fluid.
#pragma once

#include "core3d/scene.hpp"

#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <string_view>

namespace pfl {

struct Scene3DLoadResult {
    std::optional<flow3d::Scene> scene;
    std::string error; // set when scene is empty
};

std::string scene3dToJson(const flow3d::Scene& scene);
Scene3DLoadResult scene3dFromJson(std::string_view text);

// File wrappers. saveScene3dFile returns false and sets `error` on failure.
bool saveScene3dFile(const flow3d::Scene& scene, const std::filesystem::path& path, std::string& error);
Scene3DLoadResult loadScene3dFile(const std::filesystem::path& path);

// Which mode a scene file belongs to. Unknown: not a scene file, or it cannot be read.
enum class SceneFileKind { Unknown, Flow2D, Flow3D };
SceneFileKind sceneFileKind(const std::filesystem::path& path);

// The 3D example scenes built into the exe (examples/3d/), in menu order.
struct Example3D {
    const char* file; // file name in examples/3d/
    const char* title;
    const char* description;
};
std::span<const Example3D> examples3d();
Scene3DLoadResult loadExample3d(const Example3D& example);

} // namespace pfl
