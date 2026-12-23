// performance_meter.hpp: the numbers of the menu bar's performance readout (View → Performance stats).
#pragma once

#include "app/gpu_monitor_win32.hpp"
#include "ui/menu_status.hpp"

#include <memory>
#include <optional>

namespace pfl {

class PerformanceMeter {
public:
    // Once per frame. The graphics card is only watched while the readout is shown.
    void update(bool shown);
    std::optional<PerformanceStats> stats() const; // nullopt while it is not shown

private:
    bool m_shown = false;
    std::unique_ptr<GpuMonitor> m_gpuMonitor;
    double m_start = 0.0; // of the frames being counted
    int m_frames = 0;
    double m_fps = 0.0;
};

} // namespace pfl
