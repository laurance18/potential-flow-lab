// verification_window.hpp: Verify → Physics checks, in both modes.
//
// Runs every check it is given (io/verification_checks.hpp, io/verification_checks3d.hpp) in turn, on a worker thread so that the window stays
// responsive, and shows each one as it finishes: a tick or a cross, and a bar for the error on a
// log scale (about the number of digits that agree with theory) with the tolerance marked. A
// check opens up to say what theory predicts and how the program was tested, to set the
// program's numbers beside the exact ones, and to load the flow into the plot. Above the list, a
// badge fills as the checks pass, with tracer particles flowing round it: the flow past a cylinder,
// computed by the program's own solver, that gains circulation once every check has passed.
#pragma once

#include "core/vec2.hpp"
#include "core/verification_result.hpp"

#include <imgui.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <future>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace pfl {

class VerificationWindow {
public:
    // `Check` is the VerificationCheck of either mode. `showLabel` is the button that loads a check's flow.
    template <typename Check>
    VerificationWindow(std::span<const Check> checks, const char* showLabel) : m_showLabel(showLabel) {
        for (const Check& c : checks) m_checks.push_back({c.group, c.title, c.theory, c.method, c.run});
        m_entries.resize(m_checks.size());
        m_current = m_entries.size();
    }
    ~VerificationWindow();
    VerificationWindow(const VerificationWindow&) = delete;
    VerificationWindow& operator=(const VerificationWindow&) = delete;

    // Shows the window, and runs the checks unless a complete run is already on show.
    void open();

    // Draws the window while it is open. Returns the index of a check whose flow is to be shown.
    std::optional<std::size_t> draw();

private:
    // A check without its scene, which the window does not need.
    struct Check {
        const char* group;
        const char* title;
        const char* theory;
        const char* method;
        VerificationResult (*run)();
    };
    struct Entry {
        std::optional<VerificationResult> result;
        double finishedAt = 0.0; // ImGui::GetTime() when the result came in
        bool expanded = false;
    };

    static constexpr std::size_t k_trailLength = 14;
    struct Tracer {
        Vec2 position;
        std::array<Vec2, k_trailLength> trail{}; // oldest first
        std::size_t trailCount = 0;
        double age = 0.0;
    };

    void start();
    void launch(std::size_t index, double now);
    void poll(double now);
    bool running() const { return m_current < m_entries.size(); }
    bool complete() const;
    int passedCount() const;

    void drawHeader(double now, double dt);
    void updateTracers(double dt, double halfWidth, double halfHeight);
    void drawTracers(ImDrawList* dl, ImVec2 centre, float unit, double halfWidth, ImU32 colour) const;
    void drawBadge(ImDrawList* dl, ImVec2 centre, float radius, double now) const;
    void drawSummary(double now);
    std::optional<std::size_t> drawChecks(double now);
    bool drawDetails(std::size_t index); // true if the flow is to be shown
    std::string report() const;
    double random();

    const char* m_showLabel;
    std::vector<Check> m_checks;
    bool m_open = false;
    std::vector<Entry> m_entries;
    std::future<VerificationResult> m_pending;
    std::size_t m_current = 0;  // the check running; m_entries.size() when none is
    double m_checkStartedAt = 0.0;
    double m_runStartedAt = 0.0;
    double m_runFinishedAt = 0.0;
    bool m_followRunning = false; // scroll the running check into view
    double m_copiedAt = -100.0;

    // Header animation.
    double m_lastTime = -1.0;
    double m_shownProgress = 0.0; // eases towards the fraction of checks done
    double m_circulation = 0.0;   // of the badge's flow; eases up once every check has passed
    double m_trailClock = 0.0;
    std::vector<Tracer> m_tracers;
    std::uint32_t m_seed = 0x9e3779b9u;
};

} // namespace pfl
