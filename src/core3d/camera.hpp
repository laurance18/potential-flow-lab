// camera.hpp: orbit camera for the 3D view (z is always up on screen). Pure math, no OpenGL.
//
// The camera looks at `target` from `distance` away. Screen coordinates are pixels from the top left
// of the viewport, y down, as ImGui's are.
#pragma once

#include "core3d/vec3.hpp"

#include <array>
#include <optional>

namespace pfl::flow3d {

struct Camera {
    Vec3 target;
    double azimuth = -2.0;    // direction from the target to the eye, counter-clockwise from +x
    double elevation = 0.38;  // ... and above the horizontal plane
    double distance = 16.0;
    bool orthographic = false;

    Vec3 backward() const; // unit vector from the target to the eye
    Vec3 right() const;
    Vec3 up() const;
    Vec3 eye() const { return target + backward() * distance; }

    // World height that fills the viewport at the target.
    double viewHeight() const;

    // Mouse gestures, in pixels of a viewport `height` pixels high.
    void orbit(double dx, double dy, double height);
    void pan(double dx, double dy, double height);
    void zoom(double wheelSteps);

    // Looks at the middle of `box` from the current direction, far enough away to show all of it in a
    // viewport of the given aspect ratio (width / height).
    void frame(const Box3& box, double aspect);

    friend bool operator==(const Camera&, const Camera&) = default;
};

// Column-major 4 x 4 matrix, as OpenGL takes it.
using Matrix4 = std::array<double, 16>;

// World to clip space. `sceneRadius` is how far the drawn scene reaches from the target, which sets
// the near and far planes.
Matrix4 viewProjection(const Camera& camera, double aspect, double sceneRadius);

struct ScreenPoint {
    double x = 0.0;
    double y = 0.0;
};

// Where p appears on screen, or nullopt if it is behind the eye.
std::optional<ScreenPoint> project(const Camera& camera, Vec3 p, double width, double height);

// Everything that appears at one point of the screen: a line from `origin` along the unit vector `direction`.
struct Ray {
    Vec3 origin;
    Vec3 direction;
};
Ray rayThrough(const Camera& camera, ScreenPoint at, double width, double height);

// World length of one pixel at p. 0 if p is behind the eye.
double pixelSize(const Camera& camera, Vec3 p, double height);

// For dragging with the mouse. The point of the line through `point` along `axis` that is nearest to the ray, as a
// distance from `point`; nullopt if the two are nearly parallel, when a pixel would move it a long way.
std::optional<double> alongAxis(const Ray& ray, Vec3 point, Vec3 axis);
// Where the ray meets the plane through `point` that faces the camera.
Vec3 onViewPlane(const Camera& camera, const Ray& ray, Vec3 point);
// The direction from `centre` to the point where the ray meets the sphere of `radius` round it, on the side
// `current` (a unit vector) is on; the nearest one to the ray if it misses.
Vec3 onSphere(const Ray& ray, Vec3 centre, double radius, Vec3 current);

} // namespace pfl::flow3d
