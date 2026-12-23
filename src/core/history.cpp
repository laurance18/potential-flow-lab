#include "core/history.hpp"

#include <utility>

namespace pfl {

SceneSnapshot snapshotOf(const Scene& scene) { return {scene.elements, scene.rakes}; }

void restore(Scene& scene, SceneSnapshot snapshot) {
    scene.elements = std::move(snapshot.elements);
    scene.rakes = std::move(snapshot.rakes);
}

} // namespace pfl
