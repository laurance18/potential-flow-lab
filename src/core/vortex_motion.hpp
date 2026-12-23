// vortex_motion.hpp: free vortices, which drift with the flow (the 2D mode's View → Free vortices).
//
// Helmholtz: a vortex is carried by the fluid. A point vortex therefore moves with the velocity that
// everything else gives it at its centre: the other vortices, the uniform flows, the sources and
// sinks, and all the wall images, its own included, but not its own term:
//     dz_k/dt = V(z_k) without vortex k
// Everything that is not a free vortex stays where it is. Known results: two vortices keep their
// distance for ever, turning about their centre of vorticity once in 4 pi^2 d^2 / (Gamma1 + Gamma2),
// or, with Gamma2 = -Gamma1, moving straight on at Gamma / (2 pi d); one vortex at height a above a
// wall moves along it at Gamma / (4 pi a). Three vortices can spiral into one point in a finite time,
// when Gamma1 Gamma2 + Gamma2 Gamma3 + Gamma3 Gamma1 = 0 and the distances fit too (see
// examples/free_vortex_collapse.json).
//
// Every small vortex of a vortex patch (vortex_patch.hpp) moves the same way, so the patch turns and changes
// shape. A pair of vortices of which one has a core acts on each other through the wider of their cores,
// equally both ways (vortex_cloud.hpp), so what free vortices conserve is conserved here too: the centre of
// vorticity, sum Gamma |z|^2 and the energy.
//
// The equations are integrated with the Dormand-Prince 5(4) pair, whose step adapts to the vortices'
// smallest distance, so the paths do not depend on the frame rate. A free vortex that comes within a
// thousandth of its first distance to another vortex or a sink has met it: the point-vortex equations
// end there, and so does the motion. Patches and vortices pass through each other's cores smoothly, so
// the only thing a patch can meet is a sink, when the first of its vortices gets there.
//
// The scene that is shown holds the vortices where they are now. VortexMotion remembers where they
// started, which is what is saved, what undo compares, and where reset() puts them back.
#pragma once

#include "core/scene.hpp"
#include "core/vec2.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace pfl {

// Where one free vortex has been, oldest first. The oldest points of a long path are dropped.
struct VortexPath {
    std::size_t element = 0; // index in Scene::elements
    std::vector<Vec2> points;
};

struct VortexCollision {
    std::vector<std::size_t> elements; // indices in Scene::elements, in order
    Vec2 position; // of the one that stays in place, or else their centre of vorticity
};

class VortexMotion {
public:
    // The arrangement in `scene` is the start: time 0, no paths.
    void begin(const Scene& scene);

    // Moves the free vortices of `scene` on by `dt` (in the units of the flow, not of the screen).
    // Does nothing after a collision, or if vorticesMove(scene) is false. Vortices turning very
    // fast around each other, more so with patches, may use up the steps allowed for one call; time()
    // then lags behind.
    void advance(Scene& scene, double dt);

    // Puts the vortices of `scene` back where they started.
    void reset(Scene& scene);

    // Call after an edit of the scene shown. Changing a circulation, or an element that is not a vortex,
    // leaves the motion going. Moving a vortex by hand, changing a patch's radius or number of vortices, or
    // adding an element, makes the arrangement shown (deformed patches included) the new start.
    void edited(const Scene& scene);
    // Call when element `index` has been deleted: the others keep their start and paths.
    void erased(std::size_t index);

    // `scene` with its vortices where they started.
    Scene startOf(Scene scene) const;

    double time() const { return m_time; }
    bool started() const { return m_time > 0.0; }
    const std::optional<VortexCollision>& collision() const { return m_collision; }
    std::span<const VortexPath> paths() const { return m_paths; }

private:
    // Where a vortex or a patch is.
    struct Place {
        Vec2 position;
        double radius = 0.0;
        int count = 0;
        std::vector<Vec2> shape;

        friend bool operator==(const Place&, const Place&) = default;
    };
    static Place placeOf(const SceneElement& element);

    void findCollision(const Scene& scene);
    void recordPaths(const Scene& scene);

    std::vector<Place> m_start; // per element; unused for those that are not vortices
    std::vector<Place> m_now;
    double m_time = 0.0;
    double m_step = 0.0; // the last step size that was accurate enough; 0: none yet
    std::optional<VortexCollision> m_collision;
    std::vector<VortexPath> m_paths;
};

} // namespace pfl
