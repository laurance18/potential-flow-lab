// data_export3d.hpp: CSV exports of the 3D mode, for MATLAB, Excel or Python. Numbers are written as in
// data_export.hpp: the shortest form that reads back as the same double, "NaN" where there is no value.
//
// Field and slice: one row per node of a regular grid over the region shown, or over the slice,
//     x, y, z, u, v, w, speed, cp
// Nodes behind a wall, in a solid body or on a singular point have no velocity, and cp needs a free stream.
//
// Lines: one row per point of every streamline, in the direction of the flow,
//     line, x, y, z, speed, cp
//
// Surfaces: one row per point of every body and per panel of every solid body and wing,
//     kind, index, row, column, x, y, z, speed, cp, delta_cp
// kind "body": the points of ring `row` (from the front) and streamline `column`, with the speed and cp there.
// kind "solid": the control point of the panel in `row` from the nose and `column` round a solid body from its top to the
// right, with the speed and cp there; index is the body's element number.
// kind "wing": the control point of the panel in `row` from the leading edge and `column` from the left tip, with
// the pressure difference delta_cp, below minus above; index is the wing's element number.
//
// Wing loads: one row per strip of every wing, from the left tip to the right one,
//     wing, alpha_deg, CL, CDi, Cm, e, eta, chord, cl, circulation
// The first six columns are those of the whole wing and repeat; eta = 2y/b.
//
// Sweep: one row per wing, solid body, body and stagnation point at each step,
//     step, value, kind, index, alpha_deg, CL, CDi, Cm, CY, e, closed, max_speed, cp_min, x, y, z, x_rear, y_rear, z_rear
// kind "wing": index is its element number and (x, y, z) its position. kind "solid": likewise for a solid body, with its
// C_D under CDi, and (x, y, z) and (x_rear, ...) the ends of its length. kind "body": (x, y, z) is its front stagnation point, max_speed is over
// V_inf. kind "stagnation": only (x, y, z). The value of an angle is in radians. Lines, bodies and steps count from 1.
#pragma once

#include "core3d/scene.hpp"
#include "core3d/slice.hpp"
#include "core3d/streamlines.hpp"
#include "core3d/sweep.hpp"

#include <span>
#include <string>

namespace pfl::flow3d {

// `nodes` along the longest side of the box.
std::string fieldCsv(const FlowModel& model, const Box3& box, int nodes);
std::string sliceCsv(const FlowModel& model, const SliceGrid& grid);
std::string linesCsv(const FlowModel& model, std::span<const Streamline> lines);
std::string surfaceCsv(const FlowModel& model, std::span<const BodySurface> bodies);
std::string wingLoadsCsv(std::span<const WingLoads> wings);
std::string sweepCsv(std::span<const SweepSample> samples);

} // namespace pfl::flow3d
