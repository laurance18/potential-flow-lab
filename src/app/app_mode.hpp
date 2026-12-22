// app_mode.hpp: the program's three screens and how one hands over to the next.
//
// They share one window (app_window.hpp). Each runs its own main loop and returns when the window
// closes or when the user moves on to another screen; runApp() (app.cpp) then starts that one.
#pragma once

#include <filesystem>
#include <optional>

namespace pfl {

class AppWindow;
struct CommandLine;

enum class AppMode { StartScreen, Flow2D, Flow3D };

struct ModeResult {
    std::optional<AppMode> next;                // nullopt: quit
    std::optional<std::filesystem::path> scene; // to open there
    int exitCode = 0;
};

ModeResult runStartScreen(AppWindow& window);
// `commandLine` holds the scene to open, if any, and the exports to write before quitting.
ModeResult runFlow2D(AppWindow& window, const CommandLine& commandLine);
ModeResult runFlow3D(AppWindow& window, const CommandLine& commandLine);

} // namespace pfl
