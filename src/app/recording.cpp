#include "app/recording.hpp"

#include <algorithm>
#include <cwctype>
#include <format>
#include <utility>

namespace pfl {
namespace {

constexpr double k_exportSeconds = 6.0; // --export-video without --video-seconds

} // namespace

Recording::Recording(const RecordSettings& settings, std::filesystem::path path, int delayFrames, bool everyFrame)
    : m_settings(settings), m_path(std::move(path)), m_delayFrames(delayFrames), m_everyFrame(everyFrame) {}

double Recording::length() const { return static_cast<double>(frameCount(m_settings)) / m_settings.fps; }

Recording::Tick Recording::tick(double& dt) {
    if (m_delayFrames > 0) {
        --m_delayFrames;
        return {};
    }
    const double step = 1.0 / m_settings.fps;
    const bool first = !std::exchange(m_started, true);
    if (first) m_clock = step; // the first frame goes in
    if (!m_everyFrame) {
        m_clock += dt;
        if (m_clock < step) {
            dt = 0.0;
            return {};
        }
        m_clock = std::min(m_clock - step, step); // a slow screen catches up one frame at a time
    }
    dt = step;
    return {.capture = true, .first = first};
}

bool Recording::add(std::vector<std::uint8_t> pixels, int width, int height, const std::string& error) {
    if (pixels.empty()) {
        m_problem = error;
        return true;
    }
    if (!m_recorder) { // the first frame: the video size is known now
        m_capture = {width, height};
        auto recorder = std::make_unique<VideoRecorder>();
        if (!recorder->start(m_path, m_settings.format, m_capture, videoSize(width, height, m_settings), m_settings.fps, m_problem)) return true;
        m_recorder = std::move(recorder);
    }
    if (width != m_capture.width || height != m_capture.height) {
        m_problem = std::format("The window changed size, so the recording stopped after {:.1f} s. The video up to then is saved in {}.",
                                progress().seconds, m_path.filename().string());
        return true;
    }
    if (!m_recorder->addFrame(std::move(pixels))) return true; // finish() says what went wrong
    return ++m_frames >= frameCount(m_settings);
}

RecordingResult Recording::finish() {
    RecordingResult result{.settings = m_settings, .path = m_path, .seconds = progress().seconds, .problem = m_problem, .saved = m_recorder != nullptr};
    std::string error;
    if (m_recorder && !m_recorder->finish(error)) result.problem = error;
    m_recorder.reset();
    return result;
}

RecordingProgress Recording::progress() const { return {.seconds = static_cast<double>(m_frames) / m_settings.fps, .total = length()}; }

RecordSettings exportVideoSettings(const CommandLine& commandLine) {
    std::wstring extension = commandLine.exportVideo ? commandLine.exportVideo->extension().wstring() : std::wstring();
    for (wchar_t& c : extension) c = static_cast<wchar_t>(std::towlower(static_cast<std::wint_t>(c)));
    RecordSettings settings;
    settings.format = extension == L".gif" ? VideoFormat::Gif : VideoFormat::Mp4;
    settings.fps = commandLine.videoFps.value_or(settings.format == VideoFormat::Gif ? 20 : 30);
    settings.seconds = commandLine.videoSeconds.value_or(k_exportSeconds);
    return settings;
}

} // namespace pfl
