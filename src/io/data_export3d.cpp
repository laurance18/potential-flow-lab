#include "io/data_export3d.hpp"

#include "core/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <numbers>
#include <vector>

namespace pfl::flow3d {
namespace {

constexpr double k_nan = std::numeric_limits<double>::quiet_NaN();
constexpr double k_degrees = 180.0 / std::numbers::pi;

// Adds the numbers to the row that `out` ends in, and ends it.
void finishRow(std::string& out, std::initializer_list<double> values) {
    for (const double value : values) {
        if (std::isfinite(value)) std::format_to(std::back_inserter(out), "{},", value);
        else out += "NaN,";
    }
    out.back() = '\n';
}

double cpAt(const FlowModel& model, double speed) {
    return model.freeStreamSpeed > 0.0 ? pressureCoefficient(speed, model.freeStreamSpeed) : k_nan;
}

void addNode(std::string& out, const FlowModel& model, Vec3 p, Vec3 v) {
    const double speed = length(v);
    finishRow(out, {p.x, p.y, p.z, v.x, v.y, v.z, speed, cpAt(model, speed)});
}

double efficiency(const WingLoads& w) { return w.inducedDrag > 0.0 ? w.spanEfficiency() : k_nan; }

} // namespace

std::string fieldCsv(const FlowModel& model, const Box3& box, int nodes) {
    const Vec3 size = box.size();
    const double spacing = std::max({size.x, size.y, size.z}) / std::max(nodes - 1, 1);
    const auto count = [spacing](double side) { return static_cast<std::size_t>(std::max(2L, std::lround(side / spacing) + 1L)); };
    const std::size_t nx = count(size.x);
    const std::size_t ny = count(size.y);
    const std::size_t nz = count(size.z);
    std::vector<Vec3> points;
    points.reserve(nx * ny * nz);
    const auto along = [](double low, double high, std::size_t i, std::size_t n) {
        return i + 1 == n ? high : low + (high - low) * static_cast<double>(i) / static_cast<double>(n - 1);
    };
    for (std::size_t k = 0; k < nz; ++k) {
        for (std::size_t j = 0; j < ny; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                points.push_back({along(box.min.x, box.max.x, i, nx), along(box.min.y, box.max.y, j, ny), along(box.min.z, box.max.z, k, nz)});
            }
        }
    }
    std::vector<Vec3> velocities(points.size(), {k_nan, k_nan, k_nan});
    parallelFor(points.size(), 64, [&](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) {
            if (model.field.inDomain(points[i]) && model.field.singularDistance(points[i]) > k_singularRadius) {
                velocities[i] = model.field.velocity(points[i]);
            }
        }
    });
    std::string out = "x,y,z,u,v,w,speed,cp\n";
    for (std::size_t i = 0; i < points.size(); ++i) addNode(out, model, points[i], velocities[i]);
    return out;
}

std::string sliceCsv(const FlowModel& model, const SliceGrid& grid) {
    std::string out = "x,y,z,u,v,w,speed,cp\n";
    for (std::size_t row = 0; row < grid.rows; ++row) {
        for (std::size_t column = 0; column < grid.columns; ++column) addNode(out, model, grid.point(column, row), grid.velocities[grid.node(column, row)]);
    }
    return out;
}

std::string linesCsv(const FlowModel& model, std::span<const Streamline> lines) {
    std::string out = "line,x,y,z,speed,cp\n";
    for (std::size_t i = 0; i < lines.size(); ++i) {
        for (std::size_t k = 0; k < lines[i].points.size(); ++k) {
            const Vec3 p = lines[i].points[k];
            std::format_to(std::back_inserter(out), "{},", i + 1);
            finishRow(out, {p.x, p.y, p.z, lines[i].speeds[k], cpAt(model, lines[i].speeds[k])});
        }
    }
    return out;
}

std::string surfaceCsv(const FlowModel& model, std::span<const BodySurface> bodies) {
    std::string out = "kind,index,row,column,x,y,z,speed,cp,delta_cp\n";
    for (std::size_t b = 0; b < bodies.size(); ++b) {
        const BodySurface& body = bodies[b];
        for (std::size_t i = 0; i < body.points.size(); ++i) {
            const Vec3 p = body.points[i];
            std::format_to(std::back_inserter(out), "body,{},{},{},", b + 1, i / body.lines + 1, i % body.lines + 1);
            finishRow(out, {p.x, p.y, p.z, body.speeds[i], cpAt(model, body.speeds[i]), k_nan});
        }
    }
    for (std::size_t b = 0; b < model.bodyLoads.size(); ++b) {
        const SourcePanels& body = model.field.bodies[b];
        for (std::size_t i = 0; i < body.panels.size(); ++i) {
            const Vec3 p = body.panels[i].centre;
            const double speed = length(model.bodyLoads[b].velocities[i]);
            std::format_to(std::back_inserter(out), "solid,{},{},{},", body.element + 1, i / body.grid.columns + 1, i % body.grid.columns + 1);
            finishRow(out, {p.x, p.y, p.z, speed, cpAt(model, speed), k_nan});
        }
    }
    for (std::size_t w = 0; w < model.wingLoads.size(); ++w) {
        const VortexLattice& lattice = model.field.wings[w];
        for (std::size_t i = 0; i < lattice.controlPoints.size(); ++i) {
            const Vec3 p = lattice.controlPoints[i];
            std::format_to(std::back_inserter(out), "wing,{},{},{},", model.wingLoads[w].element + 1, i / lattice.columns + 1, i % lattice.columns + 1);
            finishRow(out, {p.x, p.y, p.z, k_nan, k_nan, model.wingLoads[w].deltaCp[i]});
        }
    }
    return out;
}

std::string wingLoadsCsv(std::span<const WingLoads> wings) {
    std::string out = "wing,alpha_deg,CL,CDi,Cm,e,eta,chord,cl,circulation\n";
    for (const WingLoads& w : wings) {
        for (const SpanStation& s : w.stations) {
            std::format_to(std::back_inserter(out), "{},", w.element + 1);
            finishRow(out, {w.alpha * k_degrees, w.lift, w.inducedDrag, w.moment, efficiency(w), s.eta, s.chord, s.lift, s.circulation});
        }
    }
    return out;
}

std::string sweepCsv(std::span<const SweepSample> samples) {
    std::string out = "step,value,kind,index,alpha_deg,CL,CDi,Cm,CY,e,closed,max_speed,cp_min,x,y,z,x_rear,y_rear,z_rear\n";
    for (std::size_t s = 0; s < samples.size(); ++s) {
        const SweepSample& sample = samples[s];
        const auto start = [&](const char* kind, std::size_t index) {
            std::format_to(std::back_inserter(out), "{},{},{},{},", s + 1, sample.value, kind, index);
        };
        for (const WingLoads& w : sample.wings) {
            start("wing", w.element + 1);
            const Vec3 p = w.shape.position;
            finishRow(out, {w.alpha * k_degrees, w.lift, w.inducedDrag, w.moment, w.sideForce, efficiency(w), k_nan, k_nan, k_nan, p.x, p.y, p.z, k_nan, k_nan, k_nan});
        }
        for (std::size_t i = 0; i < sample.bodies.size(); ++i) {
            const SweepBody& b = sample.bodies[i];
            const bool solid = b.element.has_value();
            const auto load = [solid](double value) { return solid ? value : k_nan; };
            start(solid ? "solid" : "body", solid ? *b.element + 1 : i + 1);
            finishRow(out, {load(b.loads.alpha * k_degrees), load(b.loads.lift), load(b.loads.drag), load(b.loads.moment), load(b.loads.sideForce), k_nan, b.closed ? 1.0 : 0.0, b.maxSpeed, b.lowestCp, b.front.x, b.front.y, b.front.z,
                            b.rear.x, b.rear.y, b.rear.z});
        }
        for (std::size_t i = 0; i < sample.stagnationPoints.size(); ++i) {
            const Vec3 p = sample.stagnationPoints[i];
            start("stagnation", i + 1);
            finishRow(out, {k_nan, k_nan, k_nan, k_nan, k_nan, k_nan, k_nan, k_nan, k_nan, p.x, p.y, p.z, k_nan, k_nan, k_nan});
        }
    }
    return out;
}

} // namespace pfl::flow3d
