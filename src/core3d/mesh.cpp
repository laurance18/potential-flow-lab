#include "core3d/mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace pfl::flow3d {
namespace {

constexpr int k_tubeSides = 6;
constexpr int k_coneSides = 12;
constexpr double k_bendCosine = 0.9994; // a tube gets a new ring where it has turned by 2 degrees ...
constexpr double k_longestPiece = 8.0;  // ... or after this many radii, so its colour can change
constexpr double k_faintestVortex = 0.05; // of a wake that is drawn, by its radius against the strongest
constexpr double k_dyeFade = 0.3;       // share of its life over which dye thins out ...
constexpr int k_dyeFadeSteps = 6;       // ... in this many steps
constexpr Color k_capColor = rgba(92, 98, 112);

std::uint32_t addVertex(Mesh& mesh, Vec3 p, Vec3 n, Color color) {
    const auto f = [](double v) { return static_cast<float>(v); };
    mesh.vertices.push_back({{f(p.x), f(p.y), f(p.z)}, {f(n.x), f(n.y), f(n.z)}, color});
    return static_cast<std::uint32_t>(mesh.vertices.size() - 1);
}

void addTriangle(Mesh& mesh, std::uint32_t a, std::uint32_t b, std::uint32_t c) {
    mesh.indices.insert(mesh.indices.end(), {a, b, c});
}

} // namespace

Color speedColor(double t) {
    constexpr double c[4][3] = {{38, 89, 242}, {51, 217, 230}, {242, 230, 77}, {255, 89, 51}};
    const double x = 3.0 * std::clamp(std::isnan(t) ? 0.0 : t, 0.0, 1.0);
    const int i = std::min(static_cast<int>(x), 2);
    const auto channel = [&](int k) { return static_cast<unsigned>(std::lround(c[i][k] + (c[i + 1][k] - c[i][k]) * (x - i))); };
    return rgba(channel(0), channel(1), channel(2));
}

void addTube(Mesh& mesh, const Streamline& line, double radius, const std::function<Color(double)>& color) {
    const std::size_t count = line.points.size();
    if (count < 2) return;
    Vec3 tangent = normalized(line.points[1] - line.points[0]);
    Vec3 u = frameAround(tangent).first;
    Vec3 lastPoint = line.points[0];
    std::uint32_t previous = 0;
    bool first = true;
    for (std::size_t i = 0; i < count; ++i) {
        const Vec3 p = line.points[i];
        const Vec3 direction = normalized(line.points[std::min(i + 1, count - 1)] - line.points[i > 0 ? i - 1 : 0], tangent);
        const bool needed = i == 0 || i + 1 == count || dot(direction, tangent) < k_bendCosine ||
                            length(p - lastPoint) > k_longestPiece * radius;
        if (!needed) continue;
        // Carry the frame along without twisting it.
        tangent = direction;
        u = normalized(u - tangent * dot(u, tangent), frameAround(tangent).first);
        const Vec3 v = cross(tangent, u);
        lastPoint = p;
        const Color c = color(line.speeds[i]);
        const auto ring = static_cast<std::uint32_t>(mesh.vertices.size());
        for (int k = 0; k < k_tubeSides; ++k) {
            const double angle = 2.0 * std::numbers::pi * k / k_tubeSides;
            const Vec3 n = u * std::cos(angle) + v * std::sin(angle);
            addVertex(mesh, p + n * radius, n, c);
        }
        if (!first) {
            for (std::uint32_t k = 0; k < k_tubeSides; ++k) {
                const std::uint32_t next = (k + 1) % k_tubeSides;
                addTriangle(mesh, previous + k, previous + next, ring + next);
                addTriangle(mesh, previous + k, ring + next, ring + k);
            }
        }
        previous = ring;
        first = false;
    }
}

void addArrows(Mesh& mesh, const Streamline& line, double spacing, double size, const std::function<Color(double)>& color) {
    if (!(spacing > 0.0)) return;
    double travelled = 0.0;
    double next = 0.5 * spacing;
    for (std::size_t i = 1; i < line.points.size(); ++i) {
        const Vec3 step = line.points[i] - line.points[i - 1];
        travelled += length(step);
        if (travelled < next) continue;
        const Vec3 direction = normalized(step);
        addCone(mesh, line.points[i] + direction * (0.5 * size), direction, size, 0.36 * size, color(line.speeds[i]));
        while (next <= travelled) next += spacing;
    }
}

void addCone(Mesh& mesh, Vec3 tip, Vec3 direction, double height, double radius, Color color) {
    const auto [u, v] = frameAround(direction);
    const Vec3 base = tip - direction * height;
    const std::uint32_t middle = addVertex(mesh, base, -direction, color);
    const auto ring = static_cast<std::uint32_t>(mesh.vertices.size());
    for (int k = 0; k < k_coneSides; ++k) {
        const double angle = 2.0 * std::numbers::pi * k / k_coneSides;
        const Vec3 out = u * std::cos(angle) + v * std::sin(angle);
        const Vec3 n = normalized(out * height + direction * radius);
        addVertex(mesh, tip, n, color);
        addVertex(mesh, base + out * radius, n, color);
        addVertex(mesh, base + out * radius, -direction, color);
    }
    for (std::uint32_t k = 0; k < k_coneSides; ++k) {
        const std::uint32_t next = (k + 1) % k_coneSides;
        addTriangle(mesh, ring + 3 * k, ring + 3 * k + 1, ring + 3 * next + 1);
        addTriangle(mesh, middle, ring + 3 * next + 2, ring + 3 * k + 2);
    }
}

void addBall(Mesh& mesh, Vec3 center, double radius, Color color) {
    constexpr int rings = 8; // pole to pole
    constexpr int sides = 2 * rings;
    const auto first = static_cast<std::uint32_t>(mesh.vertices.size());
    for (int ring = 0; ring <= rings; ++ring) {
        const double polar = std::numbers::pi * ring / rings;
        for (int side = 0; side < sides; ++side) {
            const double angle = 2.0 * std::numbers::pi * side / sides;
            const Vec3 n{std::sin(polar) * std::cos(angle), std::sin(polar) * std::sin(angle), std::cos(polar)};
            addVertex(mesh, center + n * radius, n, color);
        }
    }
    const auto at = [first](int ring, int side) { return first + static_cast<std::uint32_t>(ring * sides + side % sides); };
    for (int ring = 0; ring < rings; ++ring) {
        for (int side = 0; side < sides; ++side) {
            addTriangle(mesh, at(ring, side), at(ring + 1, side), at(ring + 1, side + 1));
            addTriangle(mesh, at(ring, side), at(ring + 1, side + 1), at(ring, side + 1));
        }
    }
}

void addBody(Mesh& mesh, const BodySurface& body, const FlowField& field, const std::function<Color(double)>& color) {
    // Normals: the sum of the normals of the triangles round each point, which all face the same way
    // because every ring runs the same way round. The nose decides which way is out.
    std::vector<Vec3> normals(body.points.size());
    const auto point = [&](std::size_t ring, std::size_t line) { return body.points[body.index(ring, line)]; };
    for (std::size_t ring = 0; ring + 1 < body.rings; ++ring) {
        for (std::size_t line = 0; line < body.lines; ++line) {
            const Vec3 n = cross(point(ring + 1, line + 1) - point(ring, line), point(ring + 1, line) - point(ring, line + 1));
            for (const std::size_t r : {ring, ring + 1}) {
                for (const std::size_t l : {line, line + 1}) normals[body.index(r, l)] += n;
            }
        }
    }
    Vec3 nose;
    for (std::size_t line = 0; line < body.lines; ++line) nose += normals[line];
    const double outwards = dot(nose, body.upstream) >= 0.0 ? 1.0 : -1.0;

    const double tolerance = 1e-6 * length(body.rear - body.front);
    const std::uint32_t front = addVertex(mesh, body.front, body.upstream, color(0.0));
    const auto base = static_cast<std::uint32_t>(mesh.vertices.size());
    for (std::size_t i = 0; i < body.points.size(); ++i) {
        // The last ring of a closed body is a single point, whose triangles have no area.
        const bool pole = body.closed && i >= (body.rings - 1) * body.lines;
        const Vec3 fallback = pole ? normalized(body.rear - body.front) : body.upstream;
        addVertex(mesh, body.points[i], pole ? fallback : normalized(normals[i] * outwards, fallback), color(body.speeds[i]));
    }
    // Lines never cross a wall, so a piece is on one side of it: its middle tells which.
    const auto visible = [&](std::initializer_list<Vec3> corners) {
        Vec3 sum;
        for (const Vec3 c : corners) sum += c;
        return field.inDomain(sum / static_cast<double>(corners.size()), tolerance);
    };
    const auto id = [&](std::size_t ring, std::size_t line) { return base + static_cast<std::uint32_t>(body.index(ring, line)); };
    for (std::size_t line = 0; line < body.lines; ++line) {
        if (visible({body.front, point(0, line), point(0, line + 1)})) addTriangle(mesh, front, id(0, line), id(0, line + 1));
        for (std::size_t ring = 0; ring + 1 < body.rings; ++ring) {
            if (!visible({point(ring, line), point(ring, line + 1), point(ring + 1, line), point(ring + 1, line + 1)})) continue;
            addTriangle(mesh, id(ring, line), id(ring + 1, line), id(ring + 1, line + 1));
            addTriangle(mesh, id(ring, line), id(ring + 1, line + 1), id(ring, line + 1));
        }
    }
    if (body.closed) return;

    const Vec3 downstream = normalized(body.rear - body.front);
    const std::size_t end = body.rings - 1;
    const std::uint32_t middle = addVertex(mesh, body.rear, downstream, k_capColor);
    const auto rim = static_cast<std::uint32_t>(mesh.vertices.size());
    for (std::size_t line = 0; line < body.lines; ++line) addVertex(mesh, point(end, line), downstream, k_capColor);
    for (std::size_t line = 0; line < body.lines; ++line) {
        if (!visible({body.rear, point(end, line), point(end, line + 1)})) continue;
        addTriangle(mesh, middle, rim + static_cast<std::uint32_t>(line), rim + static_cast<std::uint32_t>((line + 1) % body.lines));
    }
}

void addBody(Mesh& mesh, const SourcePanels& body, std::span<const Vec3> velocities, const FlowField& field,
             const std::function<Color(double)>& color) {
    // At each node, the average of the panels that meet there. The nodes of a pole are all the same point.
    const SurfaceGrid& g = body.grid;
    struct Node {
        Vec3 normal;
        Vec3 velocity;
        double count = 0.0;
    };
    std::vector<Node> nodes((g.rows + 1) * g.columns);
    const auto shared = [&g](std::size_t i, std::size_t j) { return i * g.columns + (i == 0 || i == g.rows ? 0 : j % g.columns); };
    for (std::size_t i = 0; i < g.rows; ++i) {
        for (std::size_t j = 0; j < g.columns; ++j) {
            const std::size_t panel = g.panel(i, j);
            for (const std::size_t k : {shared(i, j), shared(i + 1, j), shared(i + 1, j + 1), shared(i, j + 1)}) {
                nodes[k].normal += body.panels[panel].normal;
                nodes[k].velocity += velocities[panel];
                nodes[k].count += 1.0;
            }
        }
    }
    const double tolerance = 1e-6 * body.panelSize;
    const auto base = static_cast<std::uint32_t>(mesh.vertices.size());
    for (std::size_t i = 0; i <= g.rows; ++i) {
        for (std::size_t j = 0; j < g.columns; ++j) {
            const Node& n = nodes[shared(i, j)];
            addVertex(mesh, g.nodes[g.node(i, j)], normalized(n.normal), color(length(n.velocity) / n.count));
        }
    }
    for (std::size_t i = 0; i < g.rows; ++i) {
        for (std::size_t j = 0; j < g.columns; ++j) {
            if (!field.inDomain(body.panels[g.panel(i, j)].centre, tolerance)) continue;
            const auto at = [&](std::size_t row, std::size_t column) { return base + static_cast<std::uint32_t>(row * g.columns + column % g.columns); };
            if (i > 0) addTriangle(mesh, at(i, j), at(i + 1, j + 1), at(i, j + 1));
            if (i + 1 < g.rows) addTriangle(mesh, at(i, j), at(i + 1, j), at(i + 1, j + 1));
        }
    }
}

void addBodyLines(std::vector<LineVertex>& lines, const SourcePanels& body, const FlowField& field, Color color, double offset, std::size_t stride) {
    const SurfaceGrid& g = body.grid;
    for (std::size_t i = 0; i < g.rows; ++i) {
        for (std::size_t j = 0; j < g.columns; ++j) {
            const SourcePanel& panel = body.panels[g.panel(i, j)];
            if (!field.inDomain(panel.centre, 1e-6 * body.panelSize)) continue;
            const Vec3 off = panel.normal * offset;
            const Vec3 corner = g.nodes[g.node(i, j)] + off;
            if (i > 0 && i % stride == 0) addLine(lines, corner, g.nodes[g.node(i, j + 1)] + off, color);
            if (j % stride == 0) addLine(lines, corner, g.nodes[g.node(i + 1, j)] + off, color);
        }
    }
}

void addWing(Mesh& mesh, const VortexLattice& lattice, std::span<const double> deltaCp, const FlowField& field,
             const std::function<Color(double)>& color) {
    // Smooth normals: the sum of those of the panels round each corner.
    std::vector<Vec3> normals(lattice.corners.size());
    const auto corners = [&](std::size_t i, std::size_t j) {
        return std::array{lattice.node(i, j), lattice.node(i, j + 1), lattice.node(i + 1, j + 1), lattice.node(i + 1, j)};
    };
    for (std::size_t i = 0; i < lattice.rows; ++i) {
        for (std::size_t j = 0; j < lattice.columns; ++j) {
            for (const std::size_t k : corners(i, j)) normals[k] += lattice.normals[lattice.panel(i, j)];
        }
    }
    for (std::size_t i = 0; i < lattice.rows; ++i) {
        for (std::size_t j = 0; j < lattice.columns; ++j) {
            const std::size_t panel = lattice.panel(i, j);
            if (!field.inDomain(lattice.controlPoints[panel])) continue;
            const Color c = color(deltaCp.empty() ? 0.0 : deltaCp[panel]);
            const auto base = static_cast<std::uint32_t>(mesh.vertices.size());
            for (const std::size_t k : corners(i, j)) addVertex(mesh, lattice.corners[k], normalized(normals[k]), c);
            addTriangle(mesh, base, base + 1, base + 2);
            addTriangle(mesh, base, base + 2, base + 3);
        }
    }
}

void addWingLines(std::vector<LineVertex>& lines, const VortexLattice& lattice, const FlowField& field, Color edge, Color grid,
                  double offset) {
    const auto add = [&](std::size_t from, std::size_t to, std::size_t panel, bool outer) {
        const Color c = outer ? edge : grid;
        if (c >> 24 == 0 || !field.inDomain(lattice.controlPoints[panel])) return;
        const Vec3 off = lattice.normals[panel] * offset;
        addLine(lines, lattice.corners[from] + off, lattice.corners[to] + off, c);
        addLine(lines, lattice.corners[from] - off, lattice.corners[to] - off, c);
    };
    for (std::size_t i = 0; i <= lattice.rows; ++i) {
        for (std::size_t j = 0; j < lattice.columns; ++j) {
            add(lattice.node(i, j), lattice.node(i, j + 1), lattice.panel(std::min(i, lattice.rows - 1), j), i == 0 || i == lattice.rows);
        }
    }
    for (std::size_t i = 0; i < lattice.rows; ++i) {
        for (std::size_t j = 0; j <= lattice.columns; ++j) {
            add(lattice.node(i, j), lattice.node(i + 1, j), lattice.panel(i, std::min(j, lattice.columns - 1)), j == 0 || j == lattice.columns);
        }
    }
}

void addWake(Mesh& mesh, const VortexLattice& lattice, const FlowField& field, const Box3& box, double radius, Color color) {
    const std::vector<double>& strengths = lattice.trailing.strength;
    double strongest = 0.0;
    for (const double s : strengths) strongest = std::max(strongest, std::abs(s));
    if (!(strongest > 0.0)) return;
    for (std::size_t e = 0; e < strengths.size(); ++e) {
        const Vec3 start = lattice.nodes[lattice.node(lattice.rows, e)];
        double t0 = 0.0;
        double t1 = std::numeric_limits<double>::infinity();
        if (!clipLine(start, lattice.wake, box, t0, t1) || !field.inDomain(start)) continue;
        const double share = std::sqrt(std::abs(strengths[e]) / strongest);
        if (share < k_faintestVortex) continue;
        const Streamline line{.points = {start + lattice.wake * t0, start + lattice.wake * t1}, .speeds = {0.0, 0.0}};
        addTube(mesh, line, share * radius, [color](double) { return color; });
    }
}

namespace {

constexpr int k_ringSides = 96;
constexpr double k_vortexArrow = 4.0;         // length of the arrow heads on a vortex, in radii of its tube
constexpr double k_vortexArrowSpacing = 40.0; // likewise

// Draws `curve`, leaving out what is behind a wall or outside the box.
void addVortexCurve(Mesh& mesh, const std::vector<Vec3>& curve, const FlowField& field, const Box3& box, double radius, Color color) {
    const auto plain = [color](double) { return color; };
    Streamline piece;
    const auto finish = [&] {
        if (piece.points.size() > 1) {
            piece.speeds.assign(piece.points.size(), 1.0);
            addTube(mesh, piece, radius, plain);
            addArrows(mesh, piece, k_vortexArrowSpacing * radius, k_vortexArrow * radius, plain);
        }
        piece = {};
    };
    for (const Vec3 p : curve) {
        if (box.contains(p) && field.inDomain(p)) piece.points.push_back(p);
        else finish();
    }
    finish();
}

} // namespace

void addVortex(Mesh& mesh, const VortexLine& vortex, const FlowField& field, const Box3& box, double radius, Color color) {
    double t0 = -std::numeric_limits<double>::infinity();
    double t1 = std::numeric_limits<double>::infinity();
    Vec3 along = vortex.axis.unit();
    if (vortex.circulation < 0.0) along = -along;
    if (!clipLine(vortex.position, along, box, t0, t1)) return;
    constexpr int pieces = 200; // so that a wall cuts it nearly where it should
    std::vector<Vec3> curve;
    for (int i = 0; i <= pieces; ++i) {
        const double t = std::clamp(static_cast<double>(i) / pieces, 1e-9, 1.0 - 1e-9); // not outside the box by rounding
        curve.push_back(vortex.position + along * (t0 + (t1 - t0) * t));
    }
    addVortexCurve(mesh, curve, field, box, radius, color);
}

void addVortex(Mesh& mesh, const VortexRing& vortex, const FlowField& field, const Box3& box, double radius, Color color) {
    const auto [u, v] = frameAround(vortex.axis.unit());
    const double sense = vortex.circulation < 0.0 ? -1.0 : 1.0;
    std::vector<Vec3> curve;
    for (int i = 0; i <= k_ringSides; ++i) {
        const double angle = sense * 2.0 * std::numbers::pi * i / k_ringSides;
        curve.push_back(vortex.position + (u * std::cos(angle) + v * std::sin(angle)) * vortex.radius);
    }
    addVortexCurve(mesh, curve, field, box, radius, color);
}

void addDye(Mesh& mesh, const DyeStreak& streak, const DyeLook& look, Color bright, Color dim) {
    // Pieces of one brightness and thickness. Neighbours share the point where they meet.
    Streamline piece;
    int looks = -1;
    const auto finish = [&] {
        if (piece.points.size() > 1) {
            piece.speeds.assign(piece.points.size(), 0.0);
            const Color color = looks % 2 == 0 ? bright : dim;
            const double thickness = 1.0 - static_cast<double>(looks / 2) / k_dyeFadeSteps;
            addTube(mesh, piece, look.radius * thickness, [color](double) { return color; });
        }
        piece.points.clear();
    };
    const double fadeFrom = (1.0 - k_dyeFade) * look.maxAge;
    for (const DyePoint& p : streak.points) {
        if (!p.alive || (!piece.points.empty() && length(p.pos - piece.points.back()) > look.widestGap)) finish();
        if (!p.alive) continue;
        const double faded = std::clamp((p.age - fadeFrom) / (look.maxAge - fadeFrom), 0.0, 1.0);
        const int step = std::min(static_cast<int>(faded * k_dyeFadeSteps), k_dyeFadeSteps - 1);
        const int mine = 2 * step + static_cast<int>((p.serial / std::max(look.pulse, 1u)) % 2);
        if (mine != looks && !piece.points.empty()) {
            piece.points.push_back(p.pos);
            finish();
        }
        looks = mine;
        piece.points.push_back(p.pos);
    }
    finish();
}

void addSlice(Mesh& mesh, const SliceGrid& grid, const std::function<Color(Vec3)>& color) {
    const auto first = static_cast<std::uint32_t>(mesh.vertices.size());
    for (std::size_t row = 0; row < grid.rows; ++row) {
        for (std::size_t column = 0; column < grid.columns; ++column) {
            const Vec3 v = grid.velocities[grid.node(column, row)];
            addVertex(mesh, grid.point(column, row), {}, isFinite(v) ? color(v) : 0);
        }
    }
    const auto inFluid = [&](std::size_t node) { return isFinite(grid.velocities[node]); };
    for (std::size_t row = 0; row + 1 < grid.rows; ++row) {
        for (std::size_t column = 0; column + 1 < grid.columns; ++column) {
            const std::size_t a = grid.node(column, row);
            const std::size_t b = a + 1;
            const std::size_t c = grid.node(column, row + 1);
            const std::size_t d = c + 1;
            if (!inFluid(a) || !inFluid(b) || !inFluid(c) || !inFluid(d)) continue;
            const auto at = [first](std::size_t node) { return first + static_cast<std::uint32_t>(node); };
            addTriangle(mesh, at(a), at(b), at(d));
            addTriangle(mesh, at(a), at(d), at(c));
        }
    }
}

void addPolygon(Mesh& mesh, const std::vector<Vec3>& corners, Vec3 normal, Color color) {
    if (corners.size() < 3) return;
    const auto base = static_cast<std::uint32_t>(mesh.vertices.size());
    for (const Vec3 p : corners) addVertex(mesh, p, normal, color);
    for (std::uint32_t i = 1; i + 1 < corners.size(); ++i) addTriangle(mesh, base, base + i, base + i + 1);
}

void addLine(std::vector<LineVertex>& lines, Vec3 a, Vec3 b, Color color) {
    const auto f = [](double v) { return static_cast<float>(v); };
    lines.push_back({{f(a.x), f(a.y), f(a.z)}, color});
    lines.push_back({{f(b.x), f(b.y), f(b.z)}, color});
}

} // namespace pfl::flow3d
