// particles.hpp: tracer particles in a 3D flow, moved on every core (see core/particles.hpp, whose
// integrator they share). A particle that leaves the box comes back in where the flow enters it, most
// often where most flow does, so they stay evenly spread instead of gathering downstream. One that
// leaves the fluid, comes too close to a singular point or has lived for maxAge starts again anywhere.
#pragma once

#include "core3d/flow_field.hpp"

#include <cstddef>
#include <cstdint>
#include <random>
#include <span>
#include <vector>

namespace pfl::flow3d {

struct Particle {
    Vec3 position;
    double age = 0.0;
    double speed = 0.0;
};

struct ParticleSettings {
    Box3 box;
    double maxAge = 6.0;
    double maxStepLength = 0.02; // longest sub-step
    double guard = 0.05;         // nearest a particle may come to a singular point
};

class ParticleSystem {
public:
    explicit ParticleSystem(std::size_t count, std::uint32_t seed = 12345) : m_particles(count), m_rng(seed) {}

    void step(const FlowField& field, double dt, const ParticleSettings& settings);
    // Scatters every particle again, with random ages so that they do not all restart together.
    void respawnAll(const FlowField& field, const ParticleSettings& settings);

    std::span<const Particle> particles() const { return m_particles; }

private:
    void respawn(Particle& particle, const FlowField& field, const ParticleSettings& settings);
    // On a side of the box where the flow comes in; anywhere if none is found.
    void enter(Particle& particle, const FlowField& field, const ParticleSettings& settings);

    std::vector<Particle> m_particles;
    std::vector<unsigned char> m_expired; // per particle, during step()
    std::mt19937 m_rng;
};

} // namespace pfl::flow3d
