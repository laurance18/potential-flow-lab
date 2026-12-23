#include "core3d/slice.hpp"

#include "core/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace pfl::flow3d {

Vec3 sliceNormal(SliceAxis axis) {
    return {axis == SliceAxis::X ? 1.0 : 0.0, axis == SliceAxis::Y ? 1.0 : 0.0, axis == SliceAxis::Z ? 1.0 : 0.0};
}

double slicePosition(const SliceSettings& settings, const Box3& box) {
    const Vec3 n = sliceNormal(settings.axis);
    return std::clamp(settings.position, dot(box.min, n), dot(box.max, n));
}

Vec3 sliceCentre(const SliceSettings& settings, const Box3& box) {
    const Vec3 n = sliceNormal(settings.axis);
    const Vec3 middle = box.center();
    return middle + n * (slicePosition(settings, box) - dot(middle, n));
}

SliceGrid sampleSlice(const FlowField& field, const Box3& box, const SliceSettings& settings, int nodes, bool exact) {
    SliceGrid grid;
    const Vec3 size = box.size();
    const Vec3 n = sliceNormal(settings.axis);
    grid.across = settings.axis == SliceAxis::X ? Vec3{0.0, size.y, 0.0} : Vec3{size.x, 0.0, 0.0};
    grid.up = settings.axis == SliceAxis::Z ? Vec3{0.0, size.y, 0.0} : Vec3{0.0, 0.0, size.z};
    grid.corner = box.min + n * (slicePosition(settings, box) - dot(box.min, n));
    const double longest = std::max(length(grid.across), length(grid.up));
    const auto count = [&](double side) { return static_cast<std::size_t>(std::max(2L, std::lround((nodes - 1) * side / longest) + 1L)); };
    grid.columns = count(length(grid.across));
    grid.rows = count(length(grid.up));

    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    grid.velocities.assign(grid.columns * grid.rows, Vec3{nan, nan, nan});
    parallelFor(grid.rows, 2, [&](std::size_t begin, std::size_t end) {
        for (std::size_t row = begin; row < end; ++row) {
            for (std::size_t column = 0; column < grid.columns; ++column) {
                const Vec3 p = grid.point(column, row);
                if (!field.inDomain(p) || !(field.singularDistance(p) > k_singularRadius)) continue;
                grid.velocities[grid.node(column, row)] = exact ? field.velocity(p) : field.quickVelocity(p);
            }
        }
    });
    return grid;
}

SliceGrid closedAtBodies(SliceGrid grid, const FlowField& field) {
    if (field.bodies.empty()) return grid;
    const std::vector<Vec3> known = grid.velocities;
    parallelFor(grid.rows, 2, [&](std::size_t begin, std::size_t end) {
        for (std::size_t row = begin; row < end; ++row) {
            for (std::size_t column = 0; column < grid.columns; ++column) {
                Vec3& v = grid.velocities[grid.node(column, row)];
                if (isFinite(v)) continue;
                bool beside = false;
                for (std::size_t r = row > 0 ? row - 1 : 0; r <= std::min(row + 1, grid.rows - 1); ++r) {
                    for (std::size_t c = column > 0 ? column - 1 : 0; c <= std::min(column + 1, grid.columns - 1); ++c) {
                        beside = beside || isFinite(known[grid.node(c, r)]);
                    }
                }
                if (!beside) continue;
                const Vec3 p = grid.point(column, row);
                for (const SourcePanels& body : field.bodies) {
                    const SourcePanels::Nearest near = body.nearest(p);
                    if (!(near.height < 0.0)) continue;
                    const Vec3 onSurface = p - near.normal * near.height;
                    const Vec3 there = field.quickVelocity(onSurface);
                    v = there - near.normal * dot(there, near.normal);
                    break;
                }
            }
        }
    });
    return grid;
}

double highSpeed(const SliceGrid& grid, double share, Vec3 from) {
    std::vector<double> speeds;
    speeds.reserve(grid.velocities.size());
    for (const Vec3 v : grid.velocities) {
        if (isFinite(v)) speeds.push_back(length(v - from));
    }
    if (speeds.empty()) return 0.0;
    const auto last = static_cast<double>(speeds.size() - 1);
    const auto at = speeds.begin() + static_cast<std::ptrdiff_t>(std::lround(last * (1.0 - std::clamp(share, 0.0, 1.0))));
    std::ranges::nth_element(speeds, at);
    return *at;
}

std::optional<Vec3> hitSlice(Vec3 origin, Vec3 direction, const Box3& box, const SliceSettings& settings) {
    const Vec3 n = sliceNormal(settings.axis);
    const double towards = dot(direction, n);
    if (std::abs(towards) < 1e-9 * length(direction)) return std::nullopt; // seen edge on
    const double position = slicePosition(settings, box);
    Vec3 p = origin + direction * ((position - dot(origin, n)) / towards);
    p += n * (position - dot(p, n)); // exactly on it
    if (!box.contains(p)) return std::nullopt;
    return p;
}

} // namespace pfl::flow3d
