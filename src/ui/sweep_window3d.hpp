// sweep_window3d.hpp: the 3D mode's parameter sweep (View → Parameter sweep): one parameter of one element from
// From to To.
//
// Play moves it in the view, back and forth or over again, and the flow follows live; a recording can play it once.
// Calculate works out the wings, bodies and stagnation points at each of Steps values (core3d/sweep.hpp), a few in
// every frame, and plots the result: a lift curve or drag polar for a wing's incidence. The plotted samples can be
// exported as CSV (io/data_export3d.hpp).
#pragma once

#include "core3d/sweep.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace pfl::flow3d {

struct SweepSetup {
    ParameterRef parameter;
    double from = 0.0;
    double to = 1.0;
    int steps = 21;           // values calculated
    double seconds = 5.0;     // one pass from From to To when playing
    bool backAndForth = true; // else From to To and jump back
};

class SweepWindow {
public:
    void open() { m_open = true; }
    // Draws the window if it is open, and calculates. `suggested` is the element to start with. Returns true if
    // the samples are to be exported.
    bool draw(const Scene& scene, std::optional<std::size_t> suggested);

    // Moves the parameter of a playing sweep on by `dt` seconds. Returns true if it changed `scene`.
    bool advance(Scene& scene, double dt);
    // Plays it once from From to To over `seconds`, then stops (for a recording).
    void playOnce(double seconds);
    void stop() { m_playing = false; }
    bool playing() const { return m_playing; }

    // "#2 Wing: Incidence from 0° to 10°", empty without a sweep.
    std::string description(const Scene& scene) const;
    std::span<const SweepSample> samples() const { return m_run ? std::span<const SweepSample>(m_run->samples()) : std::span<const SweepSample>(); }

    // Forgets the sweep (a new scene was loaded).
    void reset();

private:
    // The sweep set up, if its element is still there and of the same kind.
    bool valid(const Scene& scene) const;
    void choose(const Scene& scene, ParameterRef ref);
    void drawSetup(const Scene& scene);
    void drawResults(const Scene& scene) const;

    bool m_open = false;
    std::optional<SweepSetup> m_setup;
    ElementKind m_kind = ElementKind::Uniform; // of the element of m_setup
    std::optional<SweepRun> m_run;
    int m_quantity = 0;
    bool m_playing = false;
    bool m_once = false;
    double m_onceSeconds = 0.0;
    double m_time = 0.0; // since Play
};

} // namespace pfl::flow3d
