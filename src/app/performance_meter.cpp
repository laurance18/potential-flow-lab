#include "app/performance_meter.hpp"

#include <GLFW/glfw3.h>

namespace pfl {
namespace {

// The frame rate is averaged over this long.
constexpr double k_fpsWindow = 0.5;

} // namespace

void PerformanceMeter::update(bool shown) {
    m_shown = shown;
    if (!shown) m_gpuMonitor.reset();
    else if (!m_gpuMonitor) m_gpuMonitor = std::make_unique<GpuMonitor>();
    const double now = glfwGetTime();
    ++m_frames;
    if (now - m_start >= k_fpsWindow) {
        m_fps = m_start > 0.0 ? m_frames / (now - m_start) : 0.0;
        m_start = now;
        m_frames = 0;
    }
}

std::optional<PerformanceStats> PerformanceMeter::stats() const {
    if (!m_shown) return std::nullopt;
    PerformanceStats stats{.fps = m_fps, .frameMs = m_fps > 0.0 ? 1000.0 / m_fps : 0.0};
    if (m_gpuMonitor) {
        if (const std::optional<GpuReading> gpu = m_gpuMonitor->latest()) {
            stats.gpuPercent = gpu->totalPercent;
            stats.gpuAppPercent = gpu->processPercent;
            if (gpu->processMemoryMB > 0.0) stats.gpuMemoryMB = gpu->processMemoryMB;
        }
    }
    return stats;
}

} // namespace pfl
