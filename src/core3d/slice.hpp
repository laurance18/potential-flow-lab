// slice.hpp: a flat cut through the region shown, coloured by the speed or the pressure on it. The 3D
// counterpart of the 2D mode's contours.
#pragma once

#include "core3d/flow_field.hpp"
#include "core3d/vec3.hpp"

#include <cstddef>
#include <optional>
#include <vector>

namespace pfl::flow3d {

enum class SliceAxis { X, Y, Z }; // the axis the cut is at right angles to
enum class SliceQuantity { Speed, Pressure, Disturbance }; // |V|, Cp, |V - V_inf|

struct SliceSettings {
    bool show = false;
    SliceAxis axis = SliceAxis::Y;
    double position = 0.0; // along the axis
    SliceQuantity quantity = SliceQuantity::Speed;

    friend bool operator==(const SliceSettings&, const SliceSettings&) = default;
};

Vec3 sliceNormal(SliceAxis axis);
// `settings.position` moved into the box if it is outside.
double slicePosition(const SliceSettings& settings, const Box3& box);
// The middle of the cut.
Vec3 sliceCentre(const SliceSettings& settings, const Box3& box);

struct SliceGrid {
    std::size_t columns = 0;
    std::size_t rows = 0;
    Vec3 corner; // node (0, 0); the others follow along `across` and `up`, which span the whole cut
    Vec3 across;
    Vec3 up;
    std::vector<Vec3> velocities; // columns x rows, row by row; NaN behind a wall or on a singular point

    std::size_t node(std::size_t column, std::size_t row) const { return row * columns + column; }
    Vec3 point(std::size_t column, std::size_t row) const {
        return corner + across * (static_cast<double>(column) / static_cast<double>(columns - 1)) +
               up * (static_cast<double>(row) / static_cast<double>(rows - 1));
    }
};

// Samples the velocity on a grid with `nodes` nodes along its longer side.
SliceGrid sampleSlice(const FlowField& field, const Box3& box, const SliceSettings& settings, int nodes, bool exact = false);
// The same for drawing: nodes just inside a solid body get the velocity on its surface, so that the picture runs up to
// it instead of ending in steps before it. The body hides what is too much.
SliceGrid closedAtBodies(SliceGrid grid, const FlowField& field);

// The value of |V - from| that all but `share` of the nodes stay below: a scale that a singular point does not
// spoil. 0 without any nodes in the fluid.
double highSpeed(const SliceGrid& grid, double share, Vec3 from = {});

// Where the line from `origin` along `direction` meets the cut, if it does.
std::optional<Vec3> hitSlice(Vec3 origin, Vec3 direction, const Box3& box, const SliceSettings& settings);

} // namespace pfl::flow3d
