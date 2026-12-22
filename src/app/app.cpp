#include "app/app.hpp"

#include "app/app_mode.hpp"
#include "app/app_window.hpp"
#include "app/platform_win32.hpp"
#include "io/scene3d_io.hpp"

namespace pfl {
namespace {

// Where to begin: a scene file decides for itself, then --2d / --3d. Command-line exports never stop at
// the start screen, and as before a file that is no scene is left to the 2D mode, which says so.
AppMode firstMode(const CommandLine& commandLine) {
    if (commandLine.scene) {
        const SceneFileKind kind = sceneFileKind(*commandLine.scene);
        if (kind == SceneFileKind::Flow3D) return AppMode::Flow3D;
        if (kind == SceneFileKind::Flow2D) return AppMode::Flow2D;
    }
    if (commandLine.mode) return *commandLine.mode;
    return commandLine.scene || commandLine.batch() ? AppMode::Flow2D : AppMode::StartScreen;
}

} // namespace

int runApp() {
    AppWindow window;
    if (!window.init()) return 1;

    CommandLine commandLine = parseCommandLine();
    if (!commandLine.error.empty()) {
        showErrorMessage(window.handle(), "Command line", commandLine.error);
        if (commandLine.batch()) return 1;
    }
    AppMode mode = firstMode(commandLine);
    while (true) {
        ModeResult result;
        switch (mode) {
        case AppMode::StartScreen: result = runStartScreen(window); break;
        case AppMode::Flow2D: result = runFlow2D(window, commandLine); break;
        case AppMode::Flow3D: result = runFlow3D(window, commandLine); break;
        }
        if (!result.next) return result.exitCode;
        mode = *result.next;
        commandLine = CommandLine{}; // the exports, if any, were for the first screen
        commandLine.scene = result.scene;
    }
}

} // namespace pfl
