// menu_status.hpp: the right end of the menu bar, the same in both modes: the performance readout, and left of
// it the recording in progress or a short notice.
#pragma once

#include <optional>
#include <string>

namespace pfl {

struct RecordingProgress {
    double seconds = 0.0; // of video recorded so far
    double total = 0.0;
};

// The performance readout at the right end of the bar (View → Performance stats).
struct PerformanceStats {
    double fps = 0.0;
    double frameMs = 0.0;
    std::optional<double> gpuPercent;     // the whole GPU, as in Task Manager
    std::optional<double> gpuAppPercent;  // this program's share
    std::optional<double> gpuMemoryMB;    // dedicated video memory this program uses
};

struct MenuStatus {
    std::optional<PerformanceStats> performance;
    std::optional<RecordingProgress> recording;
    std::string notice; // hidden by a recording
};

// Call last in the menu bar. Returns true if Stop was pressed.
bool drawMenuStatus(const MenuStatus& status);

} // namespace pfl
