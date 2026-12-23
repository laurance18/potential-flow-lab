#include "core/vortex_patch.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>

namespace pfl {
namespace {

// Core radius of the small vortices, in units of their spacing R sqrt(pi / N). Wide enough for the cores
// to overlap into an even vorticity, about 20 of them at any point.
constexpr double k_coreSpacings = 2.5;

// N points spread evenly over the unit disc, with their centroid at the origin.
std::vector<Vec2> roundShape(int count) {
    const double goldenAngle = std::numbers::pi * (3.0 - std::sqrt(5.0));
    std::vector<Vec2> points(static_cast<std::size_t>(std::max(count, 0)));
    Vec2 sum;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const double r = std::sqrt((static_cast<double>(i) + 0.5) / count);
        const double angle = static_cast<double>(i) * goldenAngle;
        points[i] = Vec2{std::cos(angle), std::sin(angle)} * r;
        sum += points[i];
    }
    for (Vec2& p : points) p -= sum / count;
    return points;
}

} // namespace

std::optional<std::string> vortexPatchError(const VortexPatch& patch) {
    if (!std::isfinite(patch.circulation) || !std::isfinite(patch.position.x) || !std::isfinite(patch.position.y) ||
        !std::isfinite(patch.radius)) {
        return "All parameters must be finite numbers.";
    }
    if (patch.radius <= 0.0) return "The radius must be positive.";
    if (patch.count < k_minPatchVortices || patch.count > k_maxPatchVortices) {
        return std::format("The number of vortices must be between {} and {}.", k_minPatchVortices, k_maxPatchVortices);
    }
    if (!std::ranges::all_of(patch.shape, [](Vec2 p) { return std::isfinite(p.x) && std::isfinite(p.y); })) {
        return "The positions of the vortices must be finite numbers.";
    }
    return std::nullopt;
}

std::vector<Vec2> patchVortices(const VortexPatch& patch) {
    std::vector<Vec2> points = patch.deformed() ? patch.shape : roundShape(patch.count);
    for (Vec2& p : points) p = patch.position + p * patch.radius;
    return points;
}

void setPatchVortices(VortexPatch& patch, const std::vector<Vec2>& positions) {
    if (positions.empty()) return;
    Vec2 sum;
    for (const Vec2 p : positions) sum += p;
    patch.position = sum / static_cast<double>(positions.size());
    patch.shape.resize(positions.size());
    std::ranges::transform(positions, patch.shape.begin(), [&](Vec2 p) { return (p - patch.position) / patch.radius; });
}

double patchCore(const VortexPatch& patch) {
    return k_coreSpacings * patch.radius * std::sqrt(std::numbers::pi / std::max(patch.count, 1));
}

} // namespace pfl
