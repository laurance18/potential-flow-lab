// sweep.hpp: a parameter sweep in 3D. One parameter of one element is stepped through a range, and at each value
// the flow is rebuilt and the wings, bodies and stagnation points are worked out as the view does it. Sweeping a
// wing's incidence gives its lift curve and its drag polar.
#pragma once

#include "core/sweep.hpp" // sweepValues()
#include "core3d/parameters.hpp"
#include "core3d/scene.hpp"

#include <cstddef>
#include <optional>
#include <vector>

namespace pfl::flow3d {

struct SweepBody {
    std::optional<std::size_t> element; // of a solid body, with its loads; none for one that the elements make
    bool closed = false;
    Vec3 front;
    Vec3 rear;               // BodySurface::rear
    double maxSpeed = 0.0;   // over V_inf
    double lowestCp = 0.0;
    BodyLoads loads;         // of a solid body, whose front and rear are the ends of its length
};

struct SweepSample {
    double value = 0.0;
    std::vector<Vec3> stagnationPoints;
    std::vector<SweepBody> bodies;   // empty without a free stream
    std::vector<WingLoads> wings;    // likewise
};

// The scene with `ref` set to `value`. nullopt if the value makes the element invalid (a negative chord, ...).
std::optional<SweepSample> sampleSweep(const Scene& scene, ParameterRef ref, double value);

// A sweep worked out value by value, so that the window can go on in between.
class SweepRun {
public:
    SweepRun(Scene scene, ParameterRef parameter, std::vector<double> values)
        : m_scene(std::move(scene)), m_parameter(parameter), m_values(std::move(values)) {}

    bool done() const { return m_next == m_values.size(); }
    double progress() const { return m_values.empty() ? 1.0 : static_cast<double>(m_next) / static_cast<double>(m_values.size()); }
    void step(); // one more value

    const Scene& scene() const { return m_scene; }
    ParameterRef parameter() const { return m_parameter; }
    const std::vector<double>& values() const { return m_values; }
    const std::vector<SweepSample>& samples() const { return m_samples; } // without the invalid values

private:
    Scene m_scene;
    ParameterRef m_parameter;
    std::vector<double> m_values;
    std::vector<SweepSample> m_samples;
    std::size_t m_next = 0;
};

} // namespace pfl::flow3d
