#include "core3d/particles.hpp"

#include "core/parallel.hpp"
#include "core/particles.hpp"

namespace pfl::flow3d {
namespace {

constexpr std::size_t k_grain = 128;
constexpr int k_maxSubsteps = 16;
constexpr int k_maxTries = 16;
constexpr int k_entryCandidates = 12;

bool allowed(Vec3 p, const FlowField& field, const ParticleSettings& settings) {
    return field.inDomain(p) && field.singularDistance(p) >= settings.guard;
}

} // namespace

void ParticleSystem::step(const FlowField& field, double dt, const ParticleSettings& settings) {
    m_expired.assign(m_particles.size(), 0);
    parallelFor(m_particles.size(), k_grain, [&](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) {
            Particle& p = m_particles[i];
            p.speed = advect(p.position, dt, [&field](Vec3 q) { return field.guidedVelocity(q); }, settings.maxStepLength, k_maxSubsteps);
            p.age += dt;
            // A NaN position is in no box.
            m_expired[i] = !settings.box.contains(p.position) || p.age > settings.maxAge || !field.follows(p.position) ||
                           field.singularDistance(p.position) < settings.guard;
        }
    });
    // In order on this thread: there is only one random number generator.
    for (std::size_t i = 0; i < m_particles.size(); ++i) {
        if (m_expired[i] == 0) continue;
        if (settings.box.contains(m_particles[i].position)) respawn(m_particles[i], field, settings);
        else enter(m_particles[i], field, settings);
    }
}

void ParticleSystem::respawnAll(const FlowField& field, const ParticleSettings& settings) {
    std::uniform_real_distribution<double> age(0.0, settings.maxAge);
    for (Particle& p : m_particles) {
        respawn(p, field, settings);
        p.age = age(m_rng);
    }
}

void ParticleSystem::respawn(Particle& particle, const FlowField& field, const ParticleSettings& settings) {
    const Box3& box = settings.box;
    std::uniform_real_distribution<double> x(box.min.x, box.max.x);
    std::uniform_real_distribution<double> y(box.min.y, box.max.y);
    std::uniform_real_distribution<double> z(box.min.z, box.max.z);
    for (int i = 0; i < k_maxTries; ++i) {
        const double px = x(m_rng);
        const double py = y(m_rng);
        const double pz = z(m_rng);
        particle.position = {px, py, pz};
        if (allowed(particle.position, field, settings)) break;
    }
    particle.age = 0.0;
    particle.speed = length(field.quickVelocity(particle.position));
}

void ParticleSystem::enter(Particle& particle, const FlowField& field, const ParticleSettings& settings) {
    // Of a few random points on the box's surface, one is kept with a chance in proportion to the flow
    // coming in there.
    const Box3& box = settings.box;
    const Vec3 size = box.size();
    const double areas[3] = {size.y * size.z, size.x * size.z, size.x * size.y};
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    double total = 0.0;
    for (int i = 0; i < k_entryCandidates; ++i) {
        const double pick = unit(m_rng) * (areas[0] + areas[1] + areas[2]);
        const int axis = pick < areas[0] ? 0 : pick < areas[0] + areas[1] ? 1 : 2;
        const bool high = unit(m_rng) < 0.5;
        double t[3];
        for (double& value : t) value = unit(m_rng);
        t[axis] = high ? 1.0 : 0.0;
        // Not min + t * size at t = 1, which rounding may put just outside.
        const auto along = [&](double low, double top, double f) { return f == 1.0 ? top : low + f * (top - low); };
        const Vec3 p{along(box.min.x, box.max.x, t[0]), along(box.min.y, box.max.y, t[1]), along(box.min.z, box.max.z, t[2])};
        if (!allowed(p, field, settings)) continue;
        const Vec3 v = field.quickVelocity(p);
        const double outward = axis == 0 ? v.x : axis == 1 ? v.y : v.z;
        const double inflow = high ? -outward : outward;
        if (!(inflow > 0.0)) continue;
        total += inflow;
        // Any age, or those that die of old age would all be downstream.
        if (unit(m_rng) * total <= inflow) particle = {.position = p, .age = unit(m_rng) * settings.maxAge, .speed = length(v)};
    }
    if (total == 0.0) respawn(particle, field, settings);
}

} // namespace pfl::flow3d
