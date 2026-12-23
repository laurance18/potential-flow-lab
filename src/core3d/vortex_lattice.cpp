#include "core3d/vortex_lattice.hpp"

#include "core/linear_solve.hpp"
#include "core/parallel.hpp"
#include "core3d/flow_field.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <numbers>
#include <span>
#include <tuple>
#include <utility>

namespace pfl::flow3d {
namespace {

constexpr double k_fourPi = 4.0 * std::numbers::pi;
constexpr double k_coreShare = 0.9;   // core radius, relative to the distance from the control point to the vortices
constexpr double k_tiny = 1e-200;     // keeps 0 / 0 out of vortices without length

// The core. |a| |b| (|a| |b| + a . b) is h^2 l^2 / 2 or more, h being the distance from the line of the
// vortex and l its length, and nearly equal to it close to the vortex. Keeping it from falling below
// eps^2 l^2 / 2 therefore changes nothing outside the core and makes V proportional to h inside. For an
// endless vortex |a| (|a| - a . d) is h^2 / 2 or more in the same way. VortexLines::core holds these limits.
double segmentCore(Vec3 a, Vec3 b, double radius) { return 0.5 * radius * radius * lengthSquared(b - a) + k_tiny; }
double endlessCore(double radius) { return 0.5 * radius * radius + k_tiny; }

// Velocities for a strength of 4 pi.
Vec3 segmentVelocity(Vec3 from, Vec3 to, double core, Vec3 p) {
    const Vec3 a = p - from;
    const Vec3 b = p - to;
    const double la = length(a);
    const double lb = length(b);
    return cross(a, b) * ((la + lb) / std::max(la * lb * (la * lb + dot(a, b)), core));
}

Vec3 endlessVelocity(Vec3 from, Vec3 direction, double core, Vec3 p) {
    const Vec3 a = p - from;
    const double la = length(a);
    return cross(direction, a) / std::max(la * (la - dot(a, direction)), core);
}

void add(VortexLines& lines, Vec3 a, Vec3 b, double strength, double core) {
    lines.ax.push_back(a.x);
    lines.ay.push_back(a.y);
    lines.az.push_back(a.z);
    lines.bx.push_back(b.x);
    lines.by.push_back(b.y);
    lines.bz.push_back(b.z);
    lines.strength.push_back(strength / k_fourPi);
    lines.core.push_back(core);
}

// The smallest core among the panels at a vortex.
double coreAt(const VortexLattice& l, std::initializer_list<std::pair<std::size_t, std::size_t>> panels) {
    double radius = std::numeric_limits<double>::infinity();
    for (const auto& [row, column] : panels) {
        if (row < l.rows && column < l.columns) radius = std::min(radius, l.coreRadii[l.panel(row, column)]);
    }
    return radius;
}

// The three families of vortices. `none` (the largest index) stands for "no panel there".
constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
double boundCore(const VortexLattice& l, std::size_t row, std::size_t column) {
    return segmentCore(l.nodes[l.node(row, column)], l.nodes[l.node(row, column + 1)],
                       coreAt(l, {{row, column}, {row > 0 ? row - 1 : none, column}}));
}
double sideCore(const VortexLattice& l, std::size_t row, std::size_t edge) {
    return segmentCore(l.nodes[l.node(row, edge)], l.nodes[l.node(row + 1, edge)],
                       coreAt(l, {{row, edge}, {row, edge > 0 ? edge - 1 : none}}));
}
double wakeCore(const VortexLattice& l, std::size_t edge) {
    return endlessCore(coreAt(l, {{l.rows - 1, edge}, {l.rows - 1, edge > 0 ? edge - 1 : none}}));
}

double ringStrength(const VortexLattice& l, std::size_t row, std::size_t column) {
    return row < l.rows && column < l.columns ? l.circulation[l.panel(row, column)] : 0.0;
}
// Of a bound vortex, from left to right, and of the sides and the wake, downstream.
double boundStrength(const VortexLattice& l, std::size_t row, std::size_t column) {
    return ringStrength(l, row, column) - (row > 0 ? ringStrength(l, row - 1, column) : 0.0);
}
double sideStrength(const VortexLattice& l, std::size_t row, std::size_t edge) {
    return (edge > 0 ? ringStrength(l, row, edge - 1) : 0.0) - ringStrength(l, row, edge);
}

void setStrengths(VortexLattice& l, std::vector<double> circulation) {
    l.circulation = std::move(circulation);
    l.bound = {};
    l.trailing = {};
    for (std::size_t i = 0; i < l.rows; ++i) {
        for (std::size_t j = 0; j < l.columns; ++j) {
            add(l.bound, l.nodes[l.node(i, j)], l.nodes[l.node(i, j + 1)], boundStrength(l, i, j), boundCore(l, i, j));
        }
        for (std::size_t e = 0; e <= l.columns; ++e) {
            add(l.bound, l.nodes[l.node(i, e)], l.nodes[l.node(i + 1, e)], sideStrength(l, i, e), sideCore(l, i, e));
        }
    }
    for (std::size_t e = 0; e <= l.columns; ++e) {
        add(l.trailing, l.nodes[l.node(l.rows, e)], {}, sideStrength(l, l.rows - 1, e), wakeCore(l, e));
    }
}

// Adds to `row` (one number per ring) the velocity along n at p of every ring of `l` with unit strength.
void addInfluence(const VortexLattice& l, Vec3 p, Vec3 n, double* row) {
    const double k = l.handedness / k_fourPi;
    for (std::size_t j = 0; j < l.columns; ++j) {
        for (std::size_t i = 0; i < l.rows; ++i) {
            const double v = k * dot(n, segmentVelocity(l.nodes[l.node(i, j)], l.nodes[l.node(i, j + 1)], boundCore(l, i, j), p));
            row[l.panel(i, j)] += v;
            if (i > 0) row[l.panel(i - 1, j)] -= v;
        }
    }
    for (std::size_t e = 0; e <= l.columns; ++e) {
        for (std::size_t i = 0; i < l.rows; ++i) {
            double v = k * dot(n, segmentVelocity(l.nodes[l.node(i, e)], l.nodes[l.node(i + 1, e)], sideCore(l, i, e), p));
            if (i + 1 == l.rows) v += k * dot(n, endlessVelocity(l.nodes[l.node(l.rows, e)], l.wake, wakeCore(l, e), p));
            if (e > 0) row[l.panel(i, e - 1)] += v;
            if (e < l.columns) row[l.panel(i, e)] -= v;
        }
    }
}

double distanceToSegment(Vec3 p, Vec3 a, Vec3 b) {
    const Vec3 l = b - a;
    const double l2 = lengthSquared(l);
    const double t = l2 > 0.0 ? std::clamp(dot(p - a, l) / l2, 0.0, 1.0) : 0.0;
    return length(p - a - l * t);
}

// The solid angle of a triangle seen from the origin, with a sign for its sense (Van Oosterom & Strackee).
// A corner may be a unit vector towards infinity.
double solidAngle(Vec3 a, Vec3 b, Vec3 c) {
    const double la = length(a);
    const double lb = length(b);
    const double lc = length(c);
    return 2.0 * std::atan2(dot(a, cross(b, c)), la * lb * lc + dot(a, b) * lc + dot(a, c) * lb + dot(b, c) * la);
}

// The drag over rho of wing `l` in the wakes of `sources`, far downstream: every strip's circulation across the
// velocity there, of which half reaches the wing.
double wakeDrag(const VortexLattice& l, std::span<const VortexLattice> sources) {
    double drag = 0.0;
    const double step = std::numbers::pi / static_cast<double>(l.columns);
    for (std::size_t j = 0; j < l.columns; ++j) {
        const Vec3 a = l.nodes[l.node(l.rows, j)];
        const Vec3 b = l.nodes[l.node(l.rows, j + 1)];
        // Where the control points are across the strip.
        const double k = static_cast<double>(j);
        const double f = (std::cos(step * k) - std::cos(step * (k + 0.5))) / (std::cos(step * k) - std::cos(step * (k + 1.0)));
        const Vec3 p = a + (b - a) * f;
        // Far downstream the wake's vortices are endless both ways.
        Vec3 v;
        for (const VortexLattice& source : sources) {
            const VortexLines& wake = source.trailing;
            for (std::size_t e = 0; e < wake.size(); ++e) {
                Vec3 r = p - Vec3{wake.ax[e], wake.ay[e], wake.az[e]};
                r -= l.wake * dot(r, l.wake);
                v += cross(l.wake, r) * (2.0 * source.handedness * wake.strength[e] / std::max(lengthSquared(r), 2.0 * wake.core[e]));
            }
        }
        drag += 0.5 * l.circulation[l.panel(l.rows - 1, j)] * dot(l.wake, cross(v, b - a));
    }
    return drag;
}

} // namespace

VortexLattice makeLattice(const Wing& wing, std::size_t element, std::size_t index, Vec3 stream) {
    VortexLattice l;
    l.element = element;
    l.wing = index;
    l.rows = static_cast<std::size_t>(wing.chordPanels);
    l.columns = static_cast<std::size_t>(wing.spanPanels);
    l.wake = normalized(stream, wing.chordAxis());

    const double m = static_cast<double>(l.rows);
    const double angle = std::numbers::pi / static_cast<double>(l.columns);
    const auto across = [&](double j) { return -std::cos(angle * j); }; // eta
    for (std::size_t i = 0; i <= l.rows; ++i) {
        const double front = static_cast<double>(i);
        for (std::size_t e = 0; e <= l.columns; ++e) {
            // The middle exactly, so that the two halves are mirror images.
            const double eta = 2 * e == l.columns ? 0.0 : across(static_cast<double>(e));
            l.corners.push_back(wing.surfacePoint(eta, front / m));
            l.nodes.push_back(wing.surfacePoint(eta, i < l.rows ? (front + 0.25) / m : 1.0));
        }
    }
    double size = 0.0;
    for (std::size_t i = 0; i < l.rows; ++i) {
        for (std::size_t j = 0; j < l.columns; ++j) {
            const double left = across(static_cast<double>(j));
            const double right = across(static_cast<double>(j) + 1.0);
            const double eta = across(static_cast<double>(j) + 0.5);
            const double x = (static_cast<double>(i) + 0.75) / m;
            const Vec3 p = wing.surfacePoint(eta, x);
            // The slope of the camber surface itself at the control point.
            constexpr double h = 1e-4;
            const double x1 = std::min(x + h, 1.0);
            const Vec3 back = wing.surfacePoint(eta, x1) - wing.surfacePoint(eta, x - h);
            const Vec3 side = wing.surfacePoint(right, x) - wing.surfacePoint(left, x);
            const Vec3 a = l.nodes[l.node(i, j)];
            const Vec3 b = l.nodes[l.node(i, j + 1)];
            const Vec3 c = l.nodes[l.node(i + 1, j + 1)];
            const Vec3 d = l.nodes[l.node(i + 1, j)];
            l.controlPoints.push_back(p);
            l.normals.push_back(normalized(cross(back, side), wing.normalAxis()));
            l.loadPoints.push_back(a + (b - a) * ((eta - left) / (right - left)));
            double nearest = std::min({distanceToSegment(p, a, b), distanceToSegment(p, b, c), distanceToSegment(p, d, a)});
            if (i + 1 < l.rows) nearest = std::min(nearest, distanceToSegment(p, c, d));
            l.coreRadii.push_back(k_coreShare * nearest);
            size += length(d - a) + length(c - b);
        }
    }
    l.panelSize = size / (2.0 * m * static_cast<double>(l.columns));

    std::tie(l.frameU, l.frameV) = frameAround(l.wake);
    setStrengths(l, std::vector<double>(l.rows * l.columns, 0.0));
    constexpr double inf = std::numeric_limits<double>::infinity();
    l.low = {inf, inf, inf};
    l.high = {-inf, -inf, -inf};
    for (const Vec3 p : l.corners) {
        const Vec3 q{dot(p, l.wake), dot(p, l.frameU), dot(p, l.frameV)};
        l.low = {std::min(l.low.x, q.x), std::min(l.low.y, q.y), std::min(l.low.z, q.z)};
        l.high = {std::max(l.high.x, q.x), std::max(l.high.y, q.y), std::max(l.high.z, q.z)};
    }
    return l;
}

VortexLattice mirrored(const VortexLattice& lattice, const SymmetryPlane& wall) {
    VortexLattice l = lattice;
    const Vec3 n = wall.normal.unit();
    const auto turn = [n](Vec3 v) { return v - n * (2.0 * dot(v, n)); };
    for (std::vector<Vec3>* points : {&l.corners, &l.nodes, &l.controlPoints, &l.loadPoints}) {
        for (Vec3& p : *points) p = p - n * (2.0 * wall.distance(p));
    }
    for (Vec3& v : l.normals) v = turn(v);
    l.wake = turn(l.wake);
    l.frameU = turn(l.frameU);
    l.frameV = turn(l.frameV);
    l.handedness = -l.handedness;
    // The box moves with the wing: only its place along each axis changes.
    const Vec3 moved = l.corners.front();
    const Vec3 old = lattice.corners.front();
    const Vec3 shift{dot(moved, l.wake) - dot(old, lattice.wake), dot(moved, l.frameU) - dot(old, lattice.frameU),
                     dot(moved, l.frameV) - dot(old, lattice.frameV)};
    l.low += shift;
    l.high += shift;
    setStrengths(l, std::move(l.circulation));
    return l;
}

bool coincide(const VortexLattice& a, const VortexLattice& b, double tolerance) {
    if (a.rows != b.rows || a.columns != b.columns) return false;
    bool same = true;
    bool reversed = true;
    for (std::size_t i = 0; i <= a.rows && (same || reversed); ++i) {
        for (std::size_t e = 0; e <= a.columns && (same || reversed); ++e) {
            const Vec3 p = a.nodes[a.node(i, e)];
            same = same && length(p - b.nodes[b.node(i, e)]) <= tolerance;
            reversed = reversed && length(p - b.nodes[b.node(i, a.columns - e)]) <= tolerance;
        }
    }
    return same || reversed;
}

Vec3 VortexLattice::velocity(Vec3 p) const {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    {
        const VortexLines& v = bound;
        const std::size_t n = v.size();
        const double *ax = v.ax.data(), *ay = v.ay.data(), *az = v.az.data();
        const double *bx = v.bx.data(), *by = v.by.data(), *bz = v.bz.data();
        const double *g = v.strength.data(), *core = v.core.data();
        for (std::size_t i = 0; i < n; ++i) {
            const Vec3 a{p.x - ax[i], p.y - ay[i], p.z - az[i]};
            const Vec3 b{p.x - bx[i], p.y - by[i], p.z - bz[i]};
            const double la = length(a);
            const double lb = length(b);
            const double d = la * lb * (la * lb + dot(a, b));
            const double k = g[i] * (la + lb) / (d > core[i] ? d : core[i]);
            x += k * (a.y * b.z - a.z * b.y);
            y += k * (a.z * b.x - a.x * b.z);
            z += k * (a.x * b.y - a.y * b.x);
        }
    }
    const VortexLines& v = trailing;
    for (std::size_t i = 0; i < v.size(); ++i) {
        const Vec3 e = endlessVelocity({v.ax[i], v.ay[i], v.az[i]}, wake, v.core[i], p) * v.strength[i];
        x += e.x;
        y += e.y;
        z += e.z;
    }
    return Vec3{x, y, z} * handedness;
}

// Each term is k (c times grad f), c being the cross product and f the factor behind it. The part from the
// gradient of c is antisymmetric and cancels over a closed vortex, so only the symmetric part is summed.
Gradient VortexLattice::velocityGradient(Vec3 p) const {
    Gradient g;
    const auto addOuter = [&g](Vec3 c, Vec3 f) {
        g += {c.x * f.x, c.y * f.y, c.z * f.z, 0.5 * (c.x * f.y + c.y * f.x), 0.5 * (c.x * f.z + c.z * f.x), 0.5 * (c.y * f.z + c.z * f.y)};
    };
    for (std::size_t i = 0; i < bound.size(); ++i) {
        const Vec3 a = p - Vec3{bound.ax[i], bound.ay[i], bound.az[i]};
        const Vec3 b = p - Vec3{bound.bx[i], bound.by[i], bound.bz[i]};
        const double la = length(a);
        const double lb = length(b);
        if (!(la > 0.0) || !(lb > 0.0)) continue;
        const double q = la * lb + dot(a, b);
        const double d = la * lb * q;
        const Vec3 sum = a / la + b / lb;                      // grad (|a| + |b|)
        const Vec3 product = a * (lb / la) + b * (la / lb);    // grad (|a| |b|)
        const bool inside = d < bound.core[i];
        const double used = inside ? bound.core[i] : d;
        const Vec3 slope = inside ? Vec3{} : product * q + (product + a + b) * (la * lb); // grad d
        addOuter(cross(a, b) * (handedness * bound.strength[i]), (sum - slope * ((la + lb) / used)) / used);
    }
    for (std::size_t i = 0; i < trailing.size(); ++i) {
        const Vec3 a = p - Vec3{trailing.ax[i], trailing.ay[i], trailing.az[i]};
        const double la = length(a);
        const double along = dot(a, wake);
        const double d = la * (la - along);
        if (!(d > trailing.core[i])) continue;
        const Vec3 slope = a * 2.0 - a * (along / la) - wake * la;
        addOuter(cross(wake, a) * (handedness * trailing.strength[i]), slope * (-1.0 / (d * d)));
    }
    return g;
}

double VortexLattice::potential(Vec3 p) const {
    double sum = 0.0;
    for (std::size_t j = 0; j < columns; ++j) {
        for (std::size_t i = 0; i < rows; ++i) {
            const Vec3 a = nodes[node(i, j)] - p;
            const Vec3 b = nodes[node(i, j + 1)] - p;
            const Vec3 c = nodes[node(i + 1, j + 1)] - p;
            const Vec3 d = nodes[node(i + 1, j)] - p;
            sum += circulation[panel(i, j)] * (solidAngle(a, b, c) + solidAngle(a, c, d));
        }
        sum += circulation[panel(rows - 1, j)] * solidAngle(nodes[node(rows, j)] - p, nodes[node(rows, j + 1)] - p, wake);
    }
    return handedness * sum / k_fourPi;
}

double VortexLattice::distance(Vec3 p) const {
    const auto outside = [](double x, double lo, double hi) { return std::max({lo - x, x - hi, 0.0}); };
    return length({std::max(low.x - dot(p, wake), 0.0), outside(dot(p, frameU), low.y, high.y), outside(dot(p, frameV), low.z, high.z)});
}

void solveLattices(std::vector<VortexLattice>& lattices, std::size_t wings, const std::function<Vec3(Vec3)>& others) {
    std::vector<std::size_t> first(wings + 1, 0); // where the unknowns of each wing start
    for (std::size_t w = 0; w < wings; ++w) first[w + 1] = first[w] + lattices[w].rows * lattices[w].columns;
    const std::size_t n = first[wings];
    if (n == 0) return;
    std::vector<double> matrix(n * n, 0.0);
    std::vector<double> rhs(n, 0.0);
    for (std::size_t w = 0; w < wings; ++w) {
        const VortexLattice& l = lattices[w];
        parallelFor(l.controlPoints.size(), 8, [&](std::size_t begin, std::size_t end) {
            for (std::size_t k = begin; k < end; ++k) {
                double* row = matrix.data() + (first[w] + k) * n;
                for (const VortexLattice& source : lattices) addInfluence(source, l.controlPoints[k], l.normals[k], row + first[source.wing]);
                rhs[first[w] + k] = -dot(others(l.controlPoints[k]), l.normals[k]);
            }
        });
    }
    const std::vector<double> x = solveDense(std::move(matrix), std::move(rhs), 1);
    for (VortexLattice& l : lattices) {
        const auto from = x.begin() + static_cast<std::ptrdiff_t>(first[l.wing]);
        setStrengths(l, std::vector<double>(from, from + static_cast<std::ptrdiff_t>(l.rows * l.columns)));
    }
}

double WingLoads::spanEfficiency() const {
    return inducedDrag > 0.0 ? lift * lift / (std::numbers::pi * shape.aspectRatio() * inducedDrag) : 0.0;
}

std::vector<WingLoads> wingLoads(const std::vector<Wing>& shapes, const FlowField& field) {
    const double speed = length(field.freeStream);
    if (!(speed > 0.0)) return {};
    const Vec3 downstream = field.freeStream / speed;
    std::vector<WingLoads> all;
    for (std::size_t w = 0; w < shapes.size(); ++w) {
        const VortexLattice& l = field.wings[w];
        const Wing& shape = shapes[w];
        const Vec3 span = shape.spanAxis();
        const Vec3 up = normalized(cross(downstream, span), shape.normalAxis());
        const Vec3 about = shape.meanQuarterChord();

        // Forces over rho; those of the bound vortices first, then of the sides.
        const std::size_t panels = l.rows * l.columns;
        std::vector<Vec3> forces(panels + l.rows * (l.columns + 1));
        std::vector<Vec3> places(forces.size());
        std::vector<Vec3> foreign(forces.size()); // what the rest of the scene adds to them
        parallelFor(forces.size(), 16, [&](std::size_t begin, std::size_t end) {
            for (std::size_t k = begin; k < end; ++k) {
                Vec3 along;
                double strength = 0.0;
                if (k < panels) {
                    const std::size_t i = k / l.columns;
                    const std::size_t j = k % l.columns;
                    along = l.nodes[l.node(i, j + 1)] - l.nodes[l.node(i, j)];
                    places[k] = l.loadPoints[k];
                    strength = boundStrength(l, i, j);
                } else {
                    const std::size_t i = (k - panels) / (l.columns + 1);
                    const std::size_t e = (k - panels) % (l.columns + 1);
                    const Vec3 a = l.nodes[l.node(i, e)];
                    const Vec3 b = l.nodes[l.node(i + 1, e)];
                    along = b - a;
                    places[k] = (a + b) * 0.5;
                    strength = sideStrength(l, i, e);
                }
                const Vec3 v = field.velocity(places[k]);
                forces[k] = cross(v, along) * strength;
                foreign[k] = cross(v - field.freeStream - l.velocity(places[k]), along) * strength;
            }
        });

        WingLoads loads;
        loads.element = l.element;
        loads.shape = shape;
        loads.alpha = angleOfAttack(shape, field.freeStream);
        const double pressure = 0.5 * speed * speed;
        Vec3 force;
        Vec3 moment;
        // A wing's drag from its own vortices is more accurate from its wake than from the sum of its forces,
        // which converges slowly where a swept wing has its kink.
        double drag = wakeDrag(l, {&l, 1});
        for (std::size_t k = 0; k < forces.size(); ++k) {
            force += forces[k];
            drag += dot(foreign[k], downstream);
            moment += cross(places[k] - about, forces[k]);
        }
        const double scale = 1.0 / (pressure * shape.area());
        loads.lift = scale * dot(force, up);
        loads.inducedDrag = scale * drag;
        loads.sideForce = scale * dot(force, span);
        loads.moment = scale / shape.meanChord() * dot(moment, span);
        for (std::size_t j = 0; j < l.columns; ++j) {
            SpanStation s;
            const double left = -std::cos(std::numbers::pi * static_cast<double>(j) / static_cast<double>(l.columns));
            const double right = -std::cos(std::numbers::pi * static_cast<double>(j + 1) / static_cast<double>(l.columns));
            s.eta = -std::cos(std::numbers::pi * (static_cast<double>(j) + 0.5) / static_cast<double>(l.columns));
            s.chord = shape.chordAt(s.eta);
            Vec3 strip;
            for (std::size_t i = 0; i < l.rows; ++i) strip += forces[l.panel(i, j)];
            s.lift = dot(strip, up) / (pressure * 0.5 * shape.span * (right - left) * s.chord);
            s.circulation = l.circulation[l.panel(l.rows - 1, j)];
            loads.stations.push_back(s);
        }
        for (std::size_t i = 0; i < l.rows; ++i) {
            for (std::size_t j = 0; j < l.columns; ++j) {
                const Vec3 a = l.corners[l.node(i + 1, j + 1)] - l.corners[l.node(i, j)];
                const Vec3 b = l.corners[l.node(i, j + 1)] - l.corners[l.node(i + 1, j)];
                const Vec3 area = cross(a, b) * 0.5; // up, as the normal
                loads.deltaCp.push_back(dot(forces[l.panel(i, j)], normalized(area)) / (pressure * std::max(length(area), k_tiny)));
            }
        }
        all.push_back(std::move(loads));
    }
    return all;
}

double wakeDragArea(const FlowField& field) {
    const double speed = length(field.freeStream);
    if (!(speed > 0.0)) return 0.0;
    double drag = 0.0;
    for (std::size_t w = 0; w < field.wings.size(); ++w) {
        if (field.wings[w].wing == w) drag += wakeDrag(field.wings[w], field.wings); // not of the images
    }
    return drag / (0.5 * speed * speed);
}

double wingLeakage(const FlowField& field) {
    double through = 0.0;
    double speed = length(field.freeStream);
    const bool stream = speed > 0.0;
    for (std::size_t w = 0; w < field.wings.size(); ++w) {
        const VortexLattice& l = field.wings[w];
        if (l.wing != w) continue; // an image
        for (std::size_t k = 0; k < l.controlPoints.size(); ++k) {
            const Vec3 v = field.velocity(l.controlPoints[k]);
            through = std::max(through, std::abs(dot(v, l.normals[k])));
            if (!stream) speed = std::max(speed, length(v));
        }
    }
    return speed > 0.0 ? through / speed : 0.0;
}

} // namespace pfl::flow3d
