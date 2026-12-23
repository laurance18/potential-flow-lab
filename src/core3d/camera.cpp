#include "core3d/camera.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace pfl::flow3d {
namespace {

constexpr double k_halfFieldOfView = 0.5 * 32.0 * std::numbers::pi / 180.0; // vertical
constexpr double k_maxElevation = 0.5 * std::numbers::pi;                   // straight down is allowed
constexpr double k_minDistance = 1e-3;
constexpr double k_maxDistance = 1e5;
constexpr double k_zoomPerStep = 1.12;
constexpr double k_leastTilt = 0.12; // sine of the smallest angle between a ray and an axis dragged along

} // namespace

Vec3 Camera::backward() const {
    return {std::cos(elevation) * std::cos(azimuth), std::cos(elevation) * std::sin(azimuth), std::sin(elevation)};
}

// Horizontal whatever the elevation, so the view from straight above still has a definite "up".
Vec3 Camera::right() const { return {-std::sin(azimuth), std::cos(azimuth), 0.0}; }

Vec3 Camera::up() const { return cross(backward(), right()); }

double Camera::viewHeight() const { return 2.0 * distance * std::tan(k_halfFieldOfView); }

void Camera::orbit(double dx, double dy, double height) {
    const double radiansPerPixel = std::numbers::pi / std::max(height, 1.0);
    azimuth = std::remainder(azimuth - dx * radiansPerPixel, 2.0 * std::numbers::pi);
    elevation = std::clamp(elevation + dy * radiansPerPixel, -k_maxElevation, k_maxElevation);
}

void Camera::pan(double dx, double dy, double height) {
    const double worldPerPixel = viewHeight() / std::max(height, 1.0);
    target += up() * (dy * worldPerPixel) - right() * (dx * worldPerPixel);
}

void Camera::zoom(double wheelSteps) {
    distance = std::clamp(distance * std::pow(k_zoomPerStep, -wheelSteps), k_minDistance, k_maxDistance);
}

void Camera::frame(const Box3& box, double aspect) {
    target = box.center();
    // Every corner has to be inside the frustum: a corner `side` off axis and `ahead` nearer than the
    // target needs distance >= side / tan(half angle) + ahead.
    const double tanY = std::tan(k_halfFieldOfView);
    const double tanX = tanY * std::max(aspect, 1e-3);
    double needed = k_minDistance;
    for (const Vec3 corner : box.corners()) {
        const Vec3 d = corner - target;
        const double ahead = orthographic ? 0.0 : dot(d, backward());
        needed = std::max({needed, std::abs(dot(d, right())) / tanX + ahead, std::abs(dot(d, up())) / tanY + ahead});
    }
    distance = std::min(1.06 * needed, k_maxDistance); // a small margin
}

Matrix4 viewProjection(const Camera& camera, double aspect, double sceneRadius) {
    const Vec3 r = camera.right();
    const Vec3 u = camera.up();
    const Vec3 b = camera.backward();
    const Vec3 e = camera.eye();
    const double reach = std::max(sceneRadius, 1e-6) * 1.05;
    const double farPlane = camera.distance + reach;
    // Perspective depth needs a positive near plane; an orthographic view can start behind the eye.
    const double nearPlane = camera.orthographic ? camera.distance - reach : std::max(camera.distance - reach, 1e-3 * farPlane);

    const double tanY = std::tan(k_halfFieldOfView);
    const double sy = camera.orthographic ? 2.0 / camera.viewHeight() : 1.0 / tanY;
    const double sx = sy / std::max(aspect, 1e-6);
    // Rows of the product projection * view, acting on (x, y, z, 1).
    const auto row = [](Vec3 axis, double scale, double offset) {
        return std::array<double, 4>{axis.x * scale, axis.y * scale, axis.z * scale, offset};
    };
    const std::array<double, 4> x = row(r, sx, -sx * dot(r, e));
    const std::array<double, 4> y = row(u, sy, -sy * dot(u, e));
    // With zEye = dot(b, p - e) (negative ahead of the eye).
    std::array<double, 4> z{};
    std::array<double, 4> w{};
    const double span = farPlane - nearPlane;
    if (camera.orthographic) {
        z = row(b, -2.0 / span, 2.0 * dot(b, e) / span - (farPlane + nearPlane) / span);
        w = {0.0, 0.0, 0.0, 1.0};
    } else {
        const double a = -(farPlane + nearPlane) / span;
        z = row(b, a, -a * dot(b, e) - 2.0 * farPlane * nearPlane / span);
        w = row(b, -1.0, dot(b, e));
    }
    Matrix4 m{};
    for (std::size_t column = 0; column < 4; ++column) {
        m[4 * column + 0] = x[column];
        m[4 * column + 1] = y[column];
        m[4 * column + 2] = z[column];
        m[4 * column + 3] = w[column];
    }
    return m;
}

std::optional<ScreenPoint> project(const Camera& camera, Vec3 p, double width, double height) {
    const Vec3 d = p - camera.target;
    const double depth = camera.distance - dot(d, camera.backward());
    if (!camera.orthographic && depth <= 1e-3 * camera.distance) return std::nullopt;
    const double scale = height / camera.viewHeight() * (camera.orthographic ? 1.0 : camera.distance / depth);
    return ScreenPoint{0.5 * width + dot(d, camera.right()) * scale, 0.5 * height - dot(d, camera.up()) * scale};
}

Ray rayThrough(const Camera& camera, ScreenPoint at, double width, double height) {
    const double scale = camera.viewHeight() / height;
    const Vec3 offset = camera.right() * ((at.x - 0.5 * width) * scale) + camera.up() * ((0.5 * height - at.y) * scale);
    if (camera.orthographic) return {camera.eye() + offset, -camera.backward()};
    return {camera.eye(), normalized(offset - camera.backward() * camera.distance)};
}

double pixelSize(const Camera& camera, Vec3 p, double height) {
    const double depth = camera.orthographic ? camera.distance : camera.distance - dot(p - camera.target, camera.backward());
    return std::max(depth, 0.0) / camera.distance * camera.viewHeight() / height;
}

std::optional<double> alongAxis(const Ray& ray, Vec3 point, Vec3 axis) {
    const Vec3 a = normalized(axis);
    const double c = dot(a, ray.direction);
    const double sine2 = 1.0 - c * c;
    if (sine2 < k_leastTilt * k_leastTilt) return std::nullopt;
    const Vec3 w = ray.origin - point;
    return (dot(w, a) - c * dot(w, ray.direction)) / sine2;
}

Vec3 onViewPlane(const Camera& camera, const Ray& ray, Vec3 point) {
    const Vec3 n = camera.backward();
    return ray.origin + ray.direction * (dot(point - ray.origin, n) / dot(ray.direction, n));
}

Vec3 onSphere(const Ray& ray, Vec3 centre, double radius, Vec3 current) {
    const double middle = dot(centre - ray.origin, ray.direction);
    const Vec3 nearest = ray.origin + ray.direction * middle - centre;
    const double inside = radius * radius - lengthSquared(nearest);
    if (inside <= 0.0) return normalized(nearest, current);
    const Vec3 step = ray.direction * std::sqrt(inside);
    const Vec3 a = normalized(nearest - step, current);
    const Vec3 b = normalized(nearest + step, current);
    return dot(a, current) >= dot(b, current) ? a : b;
}

} // namespace pfl::flow3d
