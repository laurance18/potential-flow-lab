// recording.hpp: a recording of the plot or the 3D view in progress, the same for both modes.
//
// The mode calls tick() at the start of every frame, which sets how far the animation moves in it, draws, and
// gives the picture to add() when tick() said that the frame goes into the video. The encoder runs on its own
// thread (video_recorder.hpp).
#pragma once

#include "app/platform_win32.hpp"
#include "app/video_recorder.hpp"
#include "ui/menu_status.hpp"
#include "ui/record_dialog.hpp"

#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace pfl {

// How a recording ended.
struct RecordingResult {
    RecordSettings settings;
    std::filesystem::path path;
    double seconds = 0.0; // of video
    std::string problem;  // empty if all went well
    bool saved = false;   // a file was written; without one and without a problem it was stopped before it began
};

class Recording {
public:
    // Starts `delayFrames` frames from now, so that no menu or dialog is in the picture. With `everyFrame` each
    // frame drawn goes into the video, as fast as it can be drawn, instead of keeping to the clock.
    Recording(const RecordSettings& settings, std::filesystem::path path, int delayFrames, bool everyFrame);

    const RecordSettings& settings() const { return m_settings; }
    int frames() const { return m_frames; } // recorded so far
    double length() const; // of the whole video, in seconds

    struct Tick {
        bool capture = false; // this frame goes into the video
        bool first = false;   // ... and is its first
    };
    // Sets `dt`, the time since the last frame, to the animation's. While recording, the animation advances
    // exactly 1/fps per video frame, so the video plays at the right speed however fast or unevenly the screen
    // draws. The screen usually draws faster than the video's frame rate: the frames in between hold the
    // animation still (dt = 0).
    Tick tick(double& dt);

    // Adds the picture of a frame, or with no pixels ends the recording with `error`. Returns true if the
    // recording is over, complete or not: call finish().
    bool add(std::vector<std::uint8_t> pixels, int width, int height, const std::string& error);

    // Closes the file, also if it was stopped early.
    RecordingResult finish();

    RecordingProgress progress() const;

private:
    RecordSettings m_settings;
    std::filesystem::path m_path;
    int m_delayFrames;
    bool m_everyFrame;
    bool m_started = false;
    double m_clock = 0.0; // screen time not yet turned into video frames
    int m_frames = 0;
    VideoSize m_capture;  // size of the first frame; every frame must match it
    std::unique_ptr<VideoRecorder> m_recorder; // created with the first frame
    std::string m_problem;
};

// The settings of --export-video: a GIF if the name ends in .gif, else an MP4.
RecordSettings exportVideoSettings(const CommandLine& commandLine);

} // namespace pfl
