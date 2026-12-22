// vec3.hpp: minimal 3D vector and box types for the 3D core.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace pfl::flow3d {

struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    constexpr Vec3& operator+=(Vec3 o) {
        x += o.x;
        y += o.y;
        z += o.z;
        return *this;
    }
    constexpr Vec3& operator-=(Vec3 o) {
        x -= o.x;
        y -= o.y;
        z -= o.z;
        return *this;
    }

    friend constexpr bool operator==(Vec3, Vec3) = default;
};

constexpr Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
constexpr Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
constexpr Vec3 operator-(Vec3 a) { return {-a.x, -a.y, -a.z}; }
constexpr Vec3 operator*(Vec3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
constexpr Vec3 operator*(double s, Vec3 a) { return a * s; }
constexpr Vec3 operator/(Vec3 a, double s) { return {a.x / s, a.y / s, a.z / s}; }

constexpr double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
constexpr Vec3 cross(Vec3 a, Vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
constexpr double lengthSquared(Vec3 a) { return dot(a, a); }
inline double length(Vec3 a) { return std::sqrt(lengthSquared(a)); }
inline bool isFinite(Vec3 a) { return std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z); }

// `a` scaled to length 1, or `fallback` if it has no direction.
inline Vec3 normalized(Vec3 a, Vec3 fallback = {1.0, 0.0, 0.0}) {
    const double l = length(a);
    return l > 0.0 && std::isfinite(l) ? a / l : fallback;
}

// Two unit vectors that make a right-handed frame with the unit vector `w`: u x v = w. `u` is
// horizontal, so for a stream along w, u points sideways and v upwards.
inline std::pair<Vec3, Vec3> frameAround(Vec3 w) {
    const Vec3 up{0.0, 0.0, 1.0};
    const Vec3 side = cross(up, w);
    const Vec3 u = lengthSquared(side) > 1e-12 ? normalized(side) : Vec3{0.0, 1.0, 0.0};
    return {u, cross(w, u)};
}

// Axis-aligned box [min, max].
struct Box3 {
    Vec3 min{-1.0, -1.0, -1.0};
    Vec3 max{1.0, 1.0, 1.0};

    constexpr bool contains(Vec3 p) const {
        return p.x >= min.x && p.x <= max.x && p.y >= min.y && p.y <= max.y && p.z >= min.z && p.z <= max.z;
    }
    constexpr Vec3 size() const { return max - min; }
    constexpr Vec3 center() const { return (min + max) * 0.5; }
    double diagonal() const { return length(size()); }
    // Half the box's width measured along the unit vector `direction`.
    double halfExtent(Vec3 direction) const {
        const Vec3 h = size() * 0.5;
        return std::abs(direction.x) * h.x + std::abs(direction.y) * h.y + std::abs(direction.z) * h.z;
    }
    std::array<Vec3, 8> corners() const {
        std::array<Vec3, 8> c;
        for (unsigned i = 0; i < 8; ++i) c[i] = {(i & 1) ? max.x : min.x, (i & 2) ? max.y : min.y, (i & 4) ? max.z : min.z};
        return c;
    }

    friend constexpr bool operator==(const Box3&, const Box3&) = default;
};

// Parameter range [t0, t1] for which origin + t * direction lies inside `box`, restricted to
// [tMin, tMax]. Returns false if the line misses the box.
inline bool clipLine(Vec3 origin, Vec3 direction, const Box3& box, double& tMin, double& tMax) {
    const double d[3] = {direction.x, direction.y, direction.z};
    const double o[3] = {origin.x, origin.y, origin.z};
    const double lo[3] = {box.min.x, box.min.y, box.min.z};
    const double hi[3] = {box.max.x, box.max.y, box.max.z};
    for (int axis = 0; axis < 3; ++axis) {
        if (d[axis] == 0.0) {
            if (o[axis] < lo[axis] || o[axis] > hi[axis]) return false;
            continue;
        }
        double t0 = (lo[axis] - o[axis]) / d[axis];
        double t1 = (hi[axis] - o[axis]) / d[axis];
        if (t0 > t1) std::swap(t0, t1);
        tMin = std::max(tMin, t0);
        tMax = std::min(tMax, t1);
    }
    return tMin <= tMax;
}

} // namespace pfl::flow3d
