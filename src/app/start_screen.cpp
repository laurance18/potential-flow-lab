// start_screen.cpp: the first screen: 2D, 3D, or a scene file, which knows which of the two it is.
#include "app/app_mode.hpp"
#include "app/app_window.hpp"
#include "app/platform_win32.hpp"
#include "io/scene3d_io.hpp"
#include "ui/start_view.hpp"

#include <GLFW/glfw3.h>

namespace pfl {

ModeResult runStartScreen(AppWindow& window) {
    window.setTitle(k_appName);
    StartView view;
    HelpWindow help;
    help.setAboutInfo(window.about());

    double dt = 0.0;
    double time = 0.0;
    while (window.nextFrame(dt)) {
        if (!window.beginUi()) continue;
        time += dt;
        const StartActions actions = view.draw(time);
        if (actions.helpGuide) help.openGuide();
        help.draw();
        ImGui::Render();
        window.renderUi();
        window.present();

        if (actions.quit) break;
        if (actions.start2d) return {.next = AppMode::Flow2D};
        if (actions.start3d) return {.next = AppMode::Flow3D};
        if (actions.openFile) {
            const std::optional<std::filesystem::path> path = showOpenSceneDialog(window.handle());
            if (!path) continue;
            const SceneFileKind kind = sceneFileKind(*path);
            if (kind != SceneFileKind::Unknown) {
                return {.next = kind == SceneFileKind::Flow3D ? AppMode::Flow3D : AppMode::Flow2D, .scene = *path};
            }
            showErrorMessage(window.handle(), "Could not open scene", "The file is not a Potential Flow Lab scene.");
        }
    }
    return {};
}

} // namespace pfl
