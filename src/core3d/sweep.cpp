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
    const std::vector<StagnationPoint> points = stagnationPoints(model, box, typicalSpeed(model.field, box));
    for (const StagnationPoint& p : points) sample.stagnationPoints.push_back(p.position);
    for (const BodySurface& body : findBodies(model.field, points, box)) {
        sample.bodies.push_back({.element = std::nullopt,
                                 .closed = body.closed,
                                 .front = body.front,
                                 .rear = body.rear,
                                 .maxSpeed = body.maxSpeed / model.freeStreamSpeed,
                                 .lowestCp = pressureCoefficient(body.maxSpeed, model.freeStreamSpeed),
                                 .loads = {}});
    }
    for (BodyLoads& loads : model.bodyLoads) {
        if (!(model.freeStreamSpeed > 0.0)) break;
        const Vec3 half = loads.shape.lengthAxis() * (0.5 * loads.shape.length);
        const double fastest = loads.maxSpeed;
        sample.bodies.push_back({.element = loads.element,
                                 .closed = true,
                                 .front = loads.shape.position - half,
                                 .rear = loads.shape.position + half,
                                 .maxSpeed = fastest / model.freeStreamSpeed,
                                 .lowestCp = pressureCoefficient(fastest, model.freeStreamSpeed),
                                 .loads = std::move(loads)});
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
