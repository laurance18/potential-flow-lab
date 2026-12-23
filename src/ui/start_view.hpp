// start_view.hpp: the start screen: a card for the 2D mode and one for the 3D mode, each with a live
// picture of a flow round a cylinder and a sphere.
#pragma once

#include <imgui.h>

#include <vector>

namespace pfl {

struct StartActions {
    bool start2d = false;
    bool start3d = false;
    bool openFile = false;
    bool helpGuide = false;
    bool quit = false;
};

class StartView {
public:
    StartView(); // traces the streamlines of both pictures

    StartActions draw(double time);

private:
    // A streamline in the picture's plane, x and y about -1 .. 1, and how near it is (0 .. 1).
    struct Line {
        std::vector<ImVec2> points;
        std::vector<float> times; // when a particle passes each point
        float nearness = 1.0f;
        bool behind = false; // hidden by the sphere where they overlap
    };

    bool drawCard(const char* id, const char* title, const char* text, const char* key, ImVec2 size,
                  const std::vector<Line>& lines, bool sphere, double time);

    std::vector<Line> m_flat;
    std::vector<Line> m_solid;
};

} // namespace pfl
