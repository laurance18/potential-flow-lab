#include "core3d/sweep.hpp"

#include "core3d/streamlines.hpp"

#include <utility>

namespace pfl::flow3d {

std::optional<SweepSample> sampleSweep(const Scene& scene, ParameterRef ref, double value) {
    std::optional<SceneElement> element = withParameter(scene, ref, value);
    if (!element) return std::nullopt;
    Scene swept = scene;
    swept.elements[ref.element] = std::move(*element);
    FlowModel model = buildFlowModel(swept);
    const Box3& box = swept.view.box;

    SweepSample sample;
    sample.value = value;
    const std::vector<StagnationPoint> points = findStagnationPoints(model.field, box, typicalSpeed(model.field, box));
    for (const StagnationPoint& p : points) sample.stagnationPoints.push_back(p.position);
    for (const BodySurface& body : findBodies(model.field, points, box)) {
        sample.bodies.push_back({.closed = body.closed,
                                 .front = body.front,
                                 .rear = body.rear,
                                 .maxSpeed = body.maxSpeed / model.freeStreamSpeed,
                                 .lowestCp = pressureCoefficient(body.maxSpeed, model.freeStreamSpeed)});
    }
    sample.wings = std::move(model.wingLoads);
    return sample;
}

void SweepRun::step() {
    if (done()) return;
    if (std::optional<SweepSample> sample = sampleSweep(m_scene, m_parameter, m_values[m_next])) m_samples.push_back(std::move(*sample));
    ++m_next;
}

} // namespace pfl::flow3d
