#include "core3d/streamlines.hpp"

#include "core/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <utility>

namespace pfl::flow3d {
namespace {

constexpr double k_step = 1.0 / 400.0;        // largest step, relative to the box's diagonal
constexpr double k_longStep = 1.0 / 100.0;    // ... far from a wing or a solid body
constexpr double k_nearStep = 0.06;           // ... and relative to the distance to a singular point
constexpr double k_singularGuard = 1.0 / 400.0; // lines end this close to a singular point (box diagonals)
constexpr double k_closedLoop = 1e-3;         // a line this close to its start, in steps, is a loop
constexpr double k_stoppedSpeed = 1e-7;       // relative to the reference speed
constexpr double k_maxLength = 8.0;           // box diagonals

constexpr int k_tipLines = 6;                 // round each wing tip ...
constexpr double k_tipCircle = 0.03;          // ... this far from it, relative to the span

// Body surfaces.
constexpr std::size_t k_bodyLines = 72;
constexpr std::size_t k_bodyRings = 72;
constexpr int k_spreadPasses = 4;            // at most, to even out the lines of a lopsided body
constexpr double k_unevenGap = 1.8;          // widest gap between lines, in average gaps, that is left alone
constexpr double k_noseOffset = 1e-3; // the lines start this far from the front point (box diagonals)
constexpr double k_rearReach = 1.0;   // see traceSurface()
constexpr double k_otherRearReach = 0.4;
constexpr double k_bodyMargin = 0.1;  // an open body is followed this far beyond the box

struct TraceLimits {
    Box3 box;
    double diagonal = 1.0;
    double referenceSpeed = 1.0;
};

// One RK4 step of length `h` along (h > 0) or against (h < 0) the flow. nullopt where it stops.
std::optional<Vec3> advance(const FlowField& field, Vec3 p, double h, double stopped) {
    const auto direction = [&](Vec3 q) -> std::optional<Vec3> {
        const Vec3 v = field.guidedVelocity(q);
        const double speed = length(v);
        if (!(speed > stopped) || !std::isfinite(speed)) return std::nullopt;
        return v / speed;
    };
    const auto k1 = direction(p);
    if (!k1) return std::nullopt;
    const auto k2 = direction(p + *k1 * (0.5 * h));
    if (!k2) return std::nullopt;
    const auto k3 = direction(p + *k2 * (0.5 * h));
    if (!k3) return std::nullopt;
    const auto k4 = direction(p + *k3 * h);
    if (!k4) return std::nullopt;
    // The direction turns round when a step jumps over a stagnation point: the line ends there.
    if (dot(*k1, *k4) < 0.0) return std::nullopt;
    return p + (*k1 + *k2 * 2.0 + *k3 * 2.0 + *k4) * (h / 6.0);
}

double stepLength(const FlowField& field, Vec3 p, double diagonal) {
    const double near = k_nearStep * field.singularDistance(p);
    // Every step past a wing or body costs all its panels, so they grow with the distance to it.
    if (!field.wings.empty() || !field.bodies.empty()) return std::min({k_longStep * diagonal, field.surfaceStep(p), near});
    return std::min(k_step * diagonal, near);
}

// The points after `start` along (sign = 1) or against (sign = -1) the flow, until the line leaves the
// box or the fluid, reaches a singular point or stops, or comes back to `start`, which sets `closed`.
std::vector<Vec3> trace(const FlowField& field, Vec3 start, double sign, const TraceLimits& limits, bool& closed) {
    std::vector<Vec3> points;
    closed = false;
    const double guard = k_singularGuard * limits.diagonal;
    const double wallTolerance = 1e-6 * limits.diagonal;
    double travelled = 0.0;
    Vec3 p = start;
    while (travelled < k_maxLength * limits.diagonal) {
        const double h = stepLength(field, p, limits.diagonal);
        const std::optional<Vec3> next = advance(field, p, sign * h, k_stoppedSpeed * limits.referenceSpeed);
        if (!next || !isFinite(*next) || !field.follows(*next, wallTolerance)) break;
        // A line round a vortex can be a closed loop. A step that passes the start is retaken so as to end beside it.
        if (const double ahead = dot(start - p, *next - p) / h; travelled > 2.0 * h && ahead > 0.0 && ahead <= h && length(start - p) < 1.5 * h) {
            const std::optional<Vec3> beside = advance(field, p, sign * ahead, 0.0);
            if (beside && length(*beside - start) < k_closedLoop * h) {
                points.push_back(start);
                closed = true;
                break;
            }
        }
        if (!limits.box.contains(*next)) {
            // End on the box's side.
            double t0 = 0.0;
            double t1 = 1.0;
            if (clipLine(p, *next - p, limits.box, t0, t1)) points.push_back(p + (*next - p) * t1);
            break;
        }
        p = *next;
        points.push_back(p);
        travelled += h;
        if (field.singularDistance(p) < guard) break;
    }
    return points;
}

Streamline through(const FlowField& field, Vec3 seed, const TraceLimits& limits) {
    Streamline line;
    if (field.singularDistance(seed) < k_singularGuard * limits.diagonal) return line;
    bool closed = false;
    const std::vector<Vec3> onwards = trace(field, seed, 1.0, limits, closed);
    if (!closed) {
        bool loop = false;
        line.points = trace(field, seed, -1.0, limits, loop);
        std::ranges::reverse(line.points);
    }
    line.points.push_back(seed);
    std::ranges::copy(onwards, std::back_inserter(line.points));
    line.speeds.reserve(line.points.size());
    for (const Vec3 p : line.points) line.speeds.push_back(length(field.guidedVelocity(p)));
    return line;
}

// Seeds on the side of the box the stream comes in through.
std::vector<Vec3> streamSeeds(const FlowField& field, const StreamlineSettings& settings) {
    const Vec3 along = normalized(field.freeStream);
    const auto [side, up] = frameAround(along);
    const Box3& box = settings.box;
    const double width = box.halfExtent(side);
    const double height = box.halfExtent(up);
    const int n = std::max(settings.density, 1);
    const double spacing = 2.0 * std::min(width, height) / n;

    // Offsets from the middle on one axis: a row centred on it, half a spacing from the box's edge.
    const auto offsets = [spacing](double half) {
        const int count = std::max(1, static_cast<int>(std::floor(2.0 * half / spacing + 1e-9)));
        std::vector<double> o(static_cast<std::size_t>(count));
        for (int i = 0; i < count; ++i) o[static_cast<std::size_t>(i)] = (i - 0.5 * (count - 1)) * spacing;
        return o;
    };
    std::vector<double> across = offsets(width);
    std::vector<double> upwards = offsets(height);
    if (settings.pattern == SeedPattern::HorizontalSheet) upwards = {settings.sheetOffset};
    if (settings.pattern == SeedPattern::VerticalSheet) across = {settings.sheetOffset};

    std::vector<Vec3> seeds;
    for (const double b : upwards) {
        for (const double a : across) {
            const Vec3 origin = box.center() + side * a + up * b;
            double t0 = -std::numeric_limits<double>::infinity();
            double t1 = std::numeric_limits<double>::infinity();
            if (!clipLine(origin, along, box, t0, t1)) continue;
            const Vec3 seed = origin + along * (t0 + 1e-9 * (t1 - t0)); // just inside
            if (field.inDomain(seed)) seeds.push_back(seed);
        }
    }
    return seeds;
}

// Seeds on a small circle round both ends of every wing's trailing edge.
std::vector<Vec3> tipSeeds(const FlowField& field, const Box3& box) {
    std::vector<Vec3> seeds;
    for (std::size_t w = 0; w < field.wings.size(); ++w) {
        const VortexLattice& l = field.wings[w];
        if (l.wing != w) continue; // an image
        const Vec3 left = l.nodes[l.node(l.rows, 0)];
        const Vec3 right = l.nodes[l.node(l.rows, l.columns)];
        const double radius = k_tipCircle * length(right - left);
        for (const Vec3 tip : {left, right}) {
            for (int i = 0; i < k_tipLines; ++i) {
                const double angle = 2.0 * std::numbers::pi * (i + 0.5) / k_tipLines;
                const Vec3 p = tip + (l.frameU * std::cos(angle) + l.frameV * std::sin(angle)) * radius;
                if (box.contains(p) && field.inDomain(p)) seeds.push_back(p);
            }
        }
    }
    return seeds;
}

// Seeds on the axis of every vortex ring and at growing distances from it inside the ring. They follow the fluid
// that goes round and round the ring, which no line from outside reaches.
std::vector<Vec3> ringSeeds(const FlowField& field, const StreamlineSettings& settings) {
    std::vector<Vec3> seeds;
    const auto add = [&](Vec3 p) {
        if (settings.box.contains(p) && field.inDomain(p)) seeds.push_back(p);
    };
    const int around = std::max(6, settings.density);
    for (const VortexRing& vortex : field.rings) {
        if (vortex.circulation == 0.0) continue;
        const auto [u, v] = frameAround(vortex.axis.unit());
        add(vortex.position);
        for (const double share : {0.35, 0.6, 0.8}) {
            for (int i = 0; i < around; ++i) {
                const double angle = 2.0 * std::numbers::pi * i / around;
                add(vortex.position + (u * std::cos(angle) + v * std::sin(angle)) * (share * vortex.radius));
            }
        }
    }
    return seeds;
}

// Seeds spread evenly over a small sphere round every source and sink, and on rings round the
// doublets, whose loops all cross the plane through the centre at right angles to the axis. Round a vortex line
// they are on a spiral along it.
std::vector<Vec3> singularSeeds(const FlowField& field, const StreamlineSettings& settings) {
    std::vector<Vec3> seeds;
    const double diagonal = settings.box.diagonal();
    const int count = std::max(6, settings.density * settings.density / 2);
    const double golden = std::numbers::pi * (3.0 - std::sqrt(5.0));
    const auto add = [&](Vec3 p) {
        if (settings.box.contains(p) && field.inDomain(p)) seeds.push_back(p);
    };
    for (const PointSource& source : field.sources) {
        if (source.strength == 0.0) continue;
        for (int i = 0; i < count; ++i) { // a Fibonacci sphere
            const double z = 1.0 - (2.0 * i + 1.0) / count;
            const double r = std::sqrt(1.0 - z * z);
            add(source.position + Vec3{r * std::cos(golden * i), r * std::sin(golden * i), z} * (0.015 * diagonal));
        }
    }
    for (const PointDoublet& doublet : field.doublets) {
        if (doublet.strength == 0.0) continue;
        const auto [u, v] = frameAround(doublet.axis.unit());
        const int around = std::max(6, settings.density);
        for (int ring = 1; ring <= 3; ++ring) {
            for (int i = 0; i < around; ++i) {
                const double angle = 2.0 * std::numbers::pi * i / around;
                add(doublet.position + (u * std::cos(angle) + v * std::sin(angle)) * (0.05 * ring * diagonal));
            }
        }
    }
    for (const VortexLine& vortex : field.lines) {
        if (vortex.circulation == 0.0) continue;
        double t0 = -std::numeric_limits<double>::infinity();
        double t1 = std::numeric_limits<double>::infinity();
        if (!clipLine(vortex.position, vortex.axis.unit(), settings.box, t0, t1)) continue;
        const auto [u, v] = frameAround(vortex.axis.unit());
        for (int i = 0; i < count; ++i) {
            const Vec3 on = vortex.position + vortex.axis.unit() * (t0 + (t1 - t0) * (i + 0.5) / count);
            const double distance = (0.03 + 0.15 * (i % 5) / 4.0) * diagonal;
            add(on + (u * std::cos(golden * i) + v * std::sin(golden * i)) * distance);
        }
    }
    std::ranges::move(ringSeeds(field, settings), std::back_inserter(seeds));
    return seeds;
}

// The centre of the source, doublet or vortex ring nearest to p, or the point given for the vortex line.
std::optional<Vec3> nearestSingularity(const FlowField& field, Vec3 p) {
    std::optional<Vec3> nearest;
    double distance = std::numeric_limits<double>::infinity();
    const auto consider = [&](const auto& e) {
        const double d = singularDistance(e, p);
        if (d >= distance) return;
        distance = d;
        nearest = e.position;
    };
    std::ranges::for_each(field.sources, consider);
    std::ranges::for_each(field.doublets, consider);
    std::ranges::for_each(field.lines, consider);
    std::ranges::for_each(field.rings, consider);
    return nearest;
}

// A line on the surface, with the potential at each point (it only grows along a streamline). With wings or
// vortices it is added up along the line, so that it does not jump.
struct SurfaceLine {
    std::vector<Vec3> points;
    std::vector<double> potentials;
    std::vector<double> lengths;
    std::optional<Vec3> rear; // the stagnation point it ended in
};

SurfaceLine traceSurface(const FlowField& field, Vec3 front, Vec3 start, std::span<const StagnationPoint> points,
                         const TraceLimits& limits) {
    SurfaceLine line;
    const double capture = 1.5 * k_step * limits.diagonal;
    double lastSpeed = 0.0;
    std::vector<double> nearest(points.size(), std::numeric_limits<double>::infinity()); // the line came to each point
    std::vector<double> reach; // how near counts as passing it: a share of the body's thickness there
    const std::optional<Vec3> head = nearestSingularity(field, front);
    for (const StagnationPoint& s : points) {
        const bool sameBody = head && head == nearestSingularity(field, s.position); // one doublet makes both ends
        reach.push_back((sameBody ? k_rearReach : k_otherRearReach) * field.singularDistance(s.position));
    }
    const auto add = [&](Vec3 p) {
        line.lengths.push_back(line.points.empty() ? 0.0 : line.lengths.back() + length(p - line.points.back()));
        if (field.potentialIsSingleValued()) {
            const double potential = field.quickPotential(p);
            line.potentials.push_back(line.points.empty() ? potential : std::max(potential, line.potentials.back()));
        } else {
            const double speed = length(field.quickVelocity(p));
            line.potentials.push_back(line.points.empty() ? 0.0 : line.potentials.back() + 0.5 * (speed + lastSpeed) * length(p - line.points.back()));
            lastSpeed = speed;
        }
        line.points.push_back(p);
    };
    add(start);
    while (line.lengths.back() < k_maxLength * limits.diagonal) {
        const Vec3 p = line.points.back();
        // Ends in a rear stagnation point: the surface streamlines all run into it.
        for (std::size_t i = 0; i < points.size(); ++i) {
            const Vec3 s = points[i].position;
            const bool collects = points[i].gradient.values[1] < 0.0; // two negative: the flow closes in on it
            if (!collects || length(s - front) <= capture) continue;
            const double distance = length(s - p);
            // A stream that is not quite along a doublet's axis (beside a wing, say) opens the body at its rear:
            // the lines pass the point and turn into the body or away from it. They end where they are nearest
            // to it. (By how much they miss it grows with the cube root of the angle, so it is soon a lot.)
            const bool passed = distance > nearest[i] && nearest[i] < reach[i];
            if (distance < capture || passed) line.rear = s;
            nearest[i] = std::min(nearest[i], distance);
        }
        if (line.rear) {
            add(*line.rear);
            break;
        }
        const double h = std::min({stepLength(field, p, limits.diagonal), k_step * limits.diagonal, 0.2 * length(p - front)});
        const std::optional<Vec3> next = advance(field, p, h, 0.0);
        if (!next || !isFinite(*next)) break;
        add(*next);
        if (!limits.box.contains(*next)) break;
    }
    return line;
}

// The point of `line` where the potential is phi, or its end if that is sooner.
Vec3 atPotential(const SurfaceLine& line, double phi) {
    const auto after = std::ranges::lower_bound(line.potentials, phi);
    if (after == line.potentials.begin()) return line.points.front();
    if (after == line.potentials.end()) return line.points.back();
    const auto i = static_cast<std::size_t>(after - line.potentials.begin());
    const double span = line.potentials[i] - line.potentials[i - 1];
    const double t = span > 0.0 ? (phi - line.potentials[i - 1]) / span : 1.0;
    return line.points[i - 1] + (line.points[i] - line.points[i - 1]) * t;
}

double potentialAtLength(const SurfaceLine& line, double s) {
    const auto after = std::ranges::lower_bound(line.lengths, s);
    if (after == line.lengths.begin()) return line.potentials.front();
    if (after == line.lengths.end()) return line.potentials.back();
    const auto i = static_cast<std::size_t>(after - line.lengths.begin());
    const double t = (s - line.lengths[i - 1]) / (line.lengths[i] - line.lengths[i - 1]);
    return line.potentials[i - 1] + (line.potentials[i] - line.potentials[i - 1]) * t;
}

} // namespace

std::vector<Streamline> computeStreamlines(const FlowField& field, const StreamlineSettings& settings, double referenceSpeed) {
    if (field.empty() || !(referenceSpeed > 0.0)) return {};
    const bool stream = length(field.freeStream) > 0.0;
    std::vector<Vec3> seeds = stream ? streamSeeds(field, settings) : singularSeeds(field, settings);
    if (stream) {
        std::ranges::move(tipSeeds(field, settings.box), std::back_inserter(seeds));
        std::ranges::move(ringSeeds(field, settings), std::back_inserter(seeds));
    }
    const TraceLimits limits{settings.box, settings.box.diagonal(), referenceSpeed};
    std::vector<Streamline> lines(seeds.size());
    parallelFor(seeds.size(), 1, [&](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) lines[i] = through(field, seeds[i], limits);
    });
    std::erase_if(lines, [](const Streamline& line) { return line.points.size() < 2; });
    return lines;
}

namespace {

// An open body is cut where the first of its lines leaves the box, a closed one where the last ends.
double lastPotential(const std::vector<SurfaceLine>& lines, bool closed) {
    double last = closed ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity();
    for (const SurfaceLine& line : lines) {
        const double end = line.potentials.back();
        if (closed) last = std::max(last, end);
        else if (!line.rear) last = std::min(last, end);
    }
    return last;
}

bool allClosed(const std::vector<SurfaceLine>& lines) {
    return std::ranges::all_of(lines, [](const SurfaceLine& line) { return line.rear.has_value(); });
}

// Lines that leave the nose at even angles gather where the flow spreads fastest, which leaves the rest of
// a lopsided body to a few of them. Moves the angles towards the widest gaps between neighbours; returns
// false if they are even enough already.
bool spreadAngles(std::vector<double>& angles, const std::vector<SurfaceLine>& lines) {
    constexpr int samples = 16;
    const std::size_t n = lines.size();
    const double last = lastPotential(lines, allClosed(lines));
    double first = std::numeric_limits<double>::infinity();
    for (const SurfaceLine& line : lines) first = std::min(first, line.potentials.front());
    std::vector<double> gaps(n, 0.0);
    for (int s = 1; s <= samples; ++s) {
        const double phi = first + (last - first) * s / samples;
        std::vector<Vec3> ring;
        ring.reserve(n);
        for (const SurfaceLine& line : lines) ring.push_back(atPotential(line, phi));
        for (std::size_t i = 0; i < n; ++i) gaps[i] = std::max(gaps[i], length(ring[(i + 1) % n] - ring[i]));
    }
    const double average = std::accumulate(gaps.begin(), gaps.end(), 0.0) / static_cast<double>(n);
    if (!(average > 0.0) || std::ranges::max(gaps) <= k_unevenGap * average) return false;

    // New angles at equal shares of the gaps, with a little for every gap so none is left empty. Line 0
    // stays, and so does the one opposite it if the body is symmetric.
    std::vector<double> share(n + 1, 0.0);
    for (std::size_t i = 0; i < n; ++i) share[i + 1] = share[i] + gaps[i] + 0.15 * average;
    std::vector<double> spread(n);
    std::size_t gap = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const double wanted = share[n] * static_cast<double>(i) / static_cast<double>(n);
        while (gap + 1 < n && share[gap + 1] <= wanted) ++gap;
        const double from = angles[gap];
        const double to = gap + 1 < n ? angles[gap + 1] : 2.0 * std::numbers::pi;
        spread[i] = from + (to - from) * (wanted - share[gap]) / (share[gap + 1] - share[gap]);
        if (std::abs(spread[i] - std::numbers::pi) < 1e-6) spread[i] = std::numbers::pi;
    }
    angles = std::move(spread);
    return true;
}

} // namespace

std::vector<BodySurface> findBodies(const FlowField& field, std::span<const StagnationPoint> points, const Box3& box) {
    const double stream = length(field.freeStream);
    if (!(stream > 0.0)) return {};
    const double diagonal = box.diagonal();
    const Vec3 margin = box.size() * k_bodyMargin;
    const TraceLimits limits{{box.min - margin, box.max + margin}, diagonal, stream};

    std::vector<BodySurface> bodies;
    for (const StagnationPoint& nose : points) {
        if (nose.body || !(nose.gradient.values[0] < 0.0 && nose.gradient.values[1] > 0.0)) continue;
        // The flow runs into the point from both sides, the stream outside and the body's own flow inside.
        const Vec3 inwards = nose.gradient.vectors[0];
        const Vec3 upstream = dot(inwards, field.freeStream) > 0.0 ? -inwards : inwards;

        BodySurface body;
        body.lines = k_bodyLines;
        body.rings = k_bodyRings;
        body.front = nose.position;
        body.upstream = upstream;

        // The ring's plane. For a point on a wall the first direction runs along the wall, so that two of
        // the lines follow it and the rest are mirror images.
        Vec3 u = nose.gradient.vectors[1];
        for (const SymmetryPlane& wall : field.walls) {
            if (std::abs(wall.distance(nose.position)) < 1e-6 * diagonal) u = normalized(cross(upstream, wall.normal.unit()), u);
        }
        const Vec3 v = cross(upstream, u);

        std::vector<double> angles(k_bodyLines);
        for (std::size_t i = 0; i < k_bodyLines; ++i) angles[i] = 2.0 * std::numbers::pi * static_cast<double>(i) / k_bodyLines;
        std::vector<SurfaceLine> lines(k_bodyLines);
        for (int pass = 0; pass <= k_spreadPasses; ++pass) {
            parallelFor(k_bodyLines, 4, [&](std::size_t begin, std::size_t end) {
                for (std::size_t i = begin; i < end; ++i) {
                    const Vec3 out = u * std::cos(angles[i]) + v * std::sin(angles[i]);
                    lines[i] = traceSurface(field, nose.position, nose.position + out * (k_noseOffset * diagonal), points, limits);
                }
            });
            if (pass == k_spreadPasses || !spreadAngles(angles, lines)) break;
        }

        body.closed = allClosed(lines);
        const double last = lastPotential(lines, body.closed);
        const SurfaceLine& longest = *std::ranges::max_element(lines, {}, [](const SurfaceLine& line) { return line.lengths.back(); });
        const auto cut = std::ranges::lower_bound(longest.potentials, last);
        const double reach = cut == longest.potentials.end() ? longest.lengths.back()
                                                            : longest.lengths[static_cast<std::size_t>(cut - longest.potentials.begin())];
        if (!(reach > 4.0 * k_noseOffset * diagonal)) continue;

        body.points.reserve(body.rings * body.lines);
        for (std::size_t ring = 0; ring < body.rings; ++ring) {
            const double phi = potentialAtLength(longest, reach * static_cast<double>(ring) / (k_bodyRings - 1));
            for (const SurfaceLine& line : lines) body.points.push_back(atPotential(line, std::min(phi, last)));
        }
        for (const Vec3 p : body.points) {
            body.speeds.push_back(length(field.quickVelocity(p)));
            body.maxSpeed = std::max(body.maxSpeed, body.speeds.back());
        }
        Vec3 sum;
        for (std::size_t i = 0; i < body.lines; ++i) sum += body.points[body.index(body.rings - 1, i)];
        body.rear = sum / static_cast<double>(body.lines);
        bodies.push_back(std::move(body));
    }
    return bodies;
}

} // namespace pfl::flow3d
