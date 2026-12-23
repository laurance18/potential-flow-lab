#include "core3d/scene.hpp"

#include "core/parallel.hpp"
#include "core3d/surface_solver.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <iterator>
#include <limits>
#include <numbers>
#include <span>
#include <utility>
#include <variant>

namespace pfl::flow3d {
namespace {

constexpr double k_tolerance = 1e-9;
constexpr int k_maxGenerations = 24;
constexpr std::size_t k_maxImagesPerElement = 48;
constexpr std::size_t k_maxImagesPerWing = 8; // each costs as much as the wing itself, or the body
constexpr double k_thinnest = 1.5; // panels: the smallest side of a body without a warning
constexpr double k_stallAngle = 12.0 * std::numbers::pi / 180.0;

bool close(double a, double b) { return std::abs(a - b) <= k_tolerance * (1.0 + std::max(std::abs(a), std::abs(b))); }
bool close(Vec3 a, Vec3 b) { return close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z); }

// True for two sources, doublets or vortices that make the same flow.
bool same(const SceneElement& a, const SceneElement& b) {
    if (a.index() != b.index()) return false;
    if (const auto* s = std::get_if<PointSource>(&a)) {
        const auto& t = std::get<PointSource>(b);
        return close(s->strength, t.strength) && close(s->position, t.position);
    }
    if (const auto* s = std::get_if<PointDoublet>(&a)) {
        const auto& t = std::get<PointDoublet>(b);
        return close(s->strength, t.strength) && close(s->position, t.position) && close(s->axis.unit(), t.axis.unit());
    }
    if (const auto* s = std::get_if<VortexLine>(&a)) {
        const auto& t = std::get<VortexLine>(b);
        return close(s->axis.unit() * s->circulation, t.axis.unit() * t.circulation) && close(singularDistance(*s, t.position), 0.0);
    }
    if (const auto* s = std::get_if<VortexRing>(&a)) {
        const auto& t = std::get<VortexRing>(b);
        return close(s->axis.unit() * s->circulation, t.axis.unit() * t.circulation) && close(s->position, t.position) && close(s->radius, t.radius);
    }
    return false;
}

Vec3 mirrored(Vec3 direction, Vec3 normal) { return direction - normal * (2.0 * dot(direction, normal)); }

// Image of a source, doublet or vortex.
SceneElement mirror(const SceneElement& element, const SymmetryPlane& wall) {
    if (const auto* s = std::get_if<PointSource>(&element)) {
        return PointSource{.strength = s->strength, .position = reflect(s->position, wall)};
    }
    // The flow of a line goes round its axis, so a mirror reverses it; that of a ring goes along its axis.
    if (const auto* line = std::get_if<VortexLine>(&element)) {
        return VortexLine{.circulation = -line->circulation,
                          .position = reflect(line->position, wall),
                          .axis = Direction::of(mirrored(line->axis.unit(), wall.normal.unit()))};
    }
    if (const auto* ring = std::get_if<VortexRing>(&element)) {
        return VortexRing{.circulation = ring->circulation,
                          .position = reflect(ring->position, wall),
                          .axis = Direction::of(mirrored(ring->axis.unit(), wall.normal.unit())),
                          .radius = ring->radius};
    }
    const auto& d = std::get<PointDoublet>(element);
    return PointDoublet{.strength = d.strength,
                        .position = reflect(d.position, wall),
                        .axis = Direction::of(mirrored(d.axis.unit(), wall.normal.unit()))};
}

// `stream` without its parts across the walls.
Vec3 alongWalls(Vec3 stream, std::span<const SymmetryPlane> walls) {
    std::vector<Vec3> basis; // orthonormal, spanning the walls' normals
    for (const SymmetryPlane& wall : walls) {
        Vec3 n = wall.normal.unit();
        for (const Vec3 b : basis) n -= b * dot(n, b);
        if (length(n) > k_tolerance) basis.push_back(normalized(n));
    }
    const double speed = length(stream);
    for (const Vec3 b : basis) stream -= b * dot(stream, b);
    return length(stream) > 1e-12 * speed ? stream : Vec3{};
}

bool same(const VortexLattice& a, const VortexLattice& b) { return a.wing == b.wing && coincide(a, b, 1e-6 * a.panelSize); }
VortexLattice mirror(const VortexLattice& lattice, const SymmetryPlane& wall) { return mirrored(lattice, wall); }
bool same(const SourcePanels& a, const SourcePanels& b) { return a.body == b.body && coincide(a, b, 1e-6 * a.panelSize); }
SourcePanels mirror(const SourcePanels& panels, const SymmetryPlane& wall) { return mirrored(panels, wall); }

// Every distinct mirror image of `elements`, generation by generation until no new ones appear or there
// are `most` of each. Sets `exact` to false in the second case.
template <typename Element>
std::vector<Element> buildImages(const std::vector<Element>& elements, std::span<const SymmetryPlane> walls, std::size_t most,
                                 bool& exact) {
    if (elements.empty()) return {};
    std::vector<Element> all = elements;
    std::vector<Element> frontier = elements;
    const std::size_t cap = elements.size() * (most + 1);
    for (int generation = 0; generation < k_maxGenerations && !frontier.empty() && all.size() < cap; ++generation) {
        std::vector<Element> next;
        for (const Element& e : frontier) {
            for (const SymmetryPlane& wall : walls) {
                Element image = mirror(e, wall);
                if (all.size() >= cap || std::ranges::any_of(all, [&](const Element& o) { return same(o, image); })) continue;
                all.push_back(image);
                next.push_back(std::move(image));
            }
        }
        frontier = std::move(next);
    }
    exact = exact && frontier.empty() && all.size() < cap;
    return {std::make_move_iterator(all.begin() + static_cast<std::ptrdiff_t>(elements.size())), std::make_move_iterator(all.end())};
}

} // namespace

Vec3 reflect(Vec3 p, const SymmetryPlane& wall) { return p - wall.normal.unit() * (2.0 * wall.distance(p)); }

namespace {

// Solves for the wings and the solid bodies in the flow of everything else.
void addSurfaces(const Scene& scene, FlowModel& model) {
    std::vector<VortexLattice> lattices;
    std::vector<SourcePanels> bodies;
    for (std::size_t i = 0; i < scene.elements.size(); ++i) {
        if (const auto* wing = std::get_if<Wing>(&scene.elements[i])) {
            lattices.push_back(makeLattice(*wing, i, lattices.size(), model.field.freeStream));
        }
        if (const auto* body = std::get_if<Body>(&scene.elements[i])) bodies.push_back(makeSourcePanels(bodyGrid(*body), i, bodies.size()));
    }
    std::ranges::move(buildImages(lattices, model.field.walls, k_maxImagesPerWing, model.imagesExact), std::back_inserter(lattices));
    std::ranges::move(buildImages(bodies, model.field.walls, k_maxImagesPerWing, model.imagesExact), std::back_inserter(bodies));
    solveSurfaces(lattices, model.wings.size(), bodies, model.bodies.size(), [&model](Vec3 p) { return model.field.velocity(p); });
    model.field.wings = std::move(lattices);
    model.field.bodies = std::move(bodies);
    model.wingLoads = wingLoads(model.wings, model.field);
    model.wakeDragArea = wakeDragArea(model.field);
    model.bodyLoads = bodyLoads(model.bodies, model.field);
    model.panelLeakage = wingLeakage(model.field);
    for (const BodyLoads& loads : model.bodyLoads) model.panelLeakage = std::max(model.panelLeakage, loads.leakage);
}

// Which sides of the wall the wing is on: the smallest and largest distance of its corners.
std::pair<double, double> reach(const Wing& wing, const SymmetryPlane& wall) {
    double low = std::numeric_limits<double>::infinity();
    double high = -low;
    for (const double eta : {-1.0, 0.0, 1.0}) {
        for (const double x : {0.0, 1.0}) {
            const double d = wall.distance(wing.surfacePoint(eta, x));
            low = std::min(low, d);
            high = std::max(high, d);
        }
    }
    return {low, high};
}

// Notes about wing `i` (0-based) of the scene.
void addWingWarnings(const Scene& scene, const FlowModel& model, std::size_t i, std::vector<std::string>& warnings) {
    const Wing& wing = std::get<Wing>(scene.elements[i]);
    if (model.freeStreamSpeed > 0.0) {
        const double alpha = angleOfAttack(wing, model.field.freeStream);
        if (std::abs(alpha) > 0.5 * std::numbers::pi) {
            warnings.push_back(std::format("Wing #{} meets the stream with its trailing edge: its wake runs back over it. Turn its "
                                           "heading round.", i + 1));
        } else if (std::abs(alpha) > k_stallAngle) {
            warnings.push_back(std::format("Wing #{} is at an angle of attack of {:.3g}°. A real wing would stall: the flow would "
                                           "leave its surface, which potential flow cannot show.", i + 1, alpha * 180.0 / std::numbers::pi));
        }
    }
    for (std::size_t j = 0; j < scene.elements.size(); ++j) {
        const auto* wall = std::get_if<SymmetryPlane>(&scene.elements[j]);
        if (wall == nullptr) continue;
        const auto [low, high] = reach(wing, *wall);
        const double tolerance = 1e-9 * wing.span;
        if (high <= tolerance) {
            warnings.push_back(std::format("Wing #{} is behind wall #{}, outside the flow. Only its image is in the fluid; turn the "
                                           "wall's normal round to swap the sides.", i + 1, j + 1));
        } else if (low < -tolerance) {
            // One down the middle of a symmetric wing is fine: the wing is its own image.
            const auto lattice = std::ranges::find(model.field.wings, i, &VortexLattice::element);
            if (lattice == model.field.wings.end() || !same(*lattice, mirrored(*lattice, *wall))) {
                warnings.push_back(std::format("Wing #{} goes through wall #{}. It crosses its own image there, so its loads mean "
                                               "nothing.", i + 1, j + 1));
            }
        }
    }
    const Box3& box = scene.view.box;
    const bool outside = std::ranges::any_of(std::array{-1.0, 0.0, 1.0}, [&](double eta) { return !box.contains(wing.surfacePoint(eta, 0.25)); });
    if (outside) warnings.push_back(std::format("Wing #{} reaches out of the region shown (View → Region shown).", i + 1));
}

// Notes about solid body `i` (0-based) of the scene.
void addBodyWarnings(const Scene& scene, const FlowModel& model, std::size_t i, std::vector<std::string>& warnings) {
    const Body& body = std::get<Body>(scene.elements[i]);
    const auto found = std::ranges::find(model.field.bodies, i, &SourcePanels::element); // itself, before its images
    if (found == model.field.bodies.end()) return;
    const SourcePanels& panels = *found;
    if (std::min({body.length, body.width, body.height}) < k_thinnest * panels.panelSize) {
        warnings.push_back(std::format("Body #{} is thin for its panels, so its pressures are rough. Give it more of them, or use a wing.", i + 1));
    }
    const double tolerance = 1e-9 * (body.length + body.width + body.height);
    for (std::size_t j = 0; j < scene.elements.size(); ++j) {
        const SceneElement& other = scene.elements[j];
        if (const auto* wall = std::get_if<SymmetryPlane>(&other)) {
            double low = std::numeric_limits<double>::infinity();
            double high = -low;
            for (const Vec3 p : panels.grid.nodes) {
                low = std::min(low, wall->distance(p));
                high = std::max(high, wall->distance(p));
            }
            if (high <= tolerance) {
                warnings.push_back(std::format("Body #{} is behind wall #{}, outside the flow. Only its image is in the fluid; turn the "
                                               "wall's normal round to swap the sides.", i + 1, j + 1));
            } else if (low < -tolerance && !same(panels, mirrored(panels, *wall))) {
                warnings.push_back(std::format("Body #{} goes through wall #{} and overlaps its own image there. Put its centre on the wall "
                                               "and line it up, or move it clear.", i + 1, j + 1));
            }
        } else if (std::holds_alternative<Wing>(other)) {
            const auto lattice = std::ranges::find(model.field.wings, j, &VortexLattice::element);
            if (lattice == model.field.wings.end()) continue;
            if (std::ranges::any_of(lattice->corners, [&](Vec3 p) { return panels.contains(p); })) {
                warnings.push_back(std::format("Wing #{} goes into body #{}. Its vortices inside the body still act, so the loads near the "
                                               "body are not right.", j + 1, i + 1));
                continue;
            }
            const bool hit = std::ranges::any_of(lattice->corners.end() - static_cast<std::ptrdiff_t>(lattice->columns + 1), lattice->corners.end(), [&](Vec3 p) {
                const auto crossing = panels.crossing(p, lattice->wake);
                return crossing && crossing->second > 0.0;
            });
            if (hit) {
                warnings.push_back(std::format("The wake of wing #{} runs straight into body #{}; a real one would go round it. The "
                                               "pressures on the body are rough there.", j + 1, i + 1));
            }
        } else if (const auto* second = std::get_if<Body>(&other)) {
            const auto theirs = std::ranges::find(model.field.bodies, j, &SourcePanels::element);
            const auto into = [](const SourcePanels& a, const SourcePanels& b) {
                return std::ranges::any_of(a.grid.nodes, [&b](Vec3 p) { return b.contains(p); });
            };
            if (j > i && theirs != model.field.bodies.end() && (into(panels, *theirs) || into(*theirs, panels) || panels.contains(second->position))) {
                warnings.push_back(std::format("Bodies #{} and #{} overlap. Their flow means nothing where they do.", i + 1, j + 1));
            }
        } else if (const std::optional<Vec3> p = anchorPoint(other); p && panels.contains(*p)) {
            const ElementKind kind = kindOf(other);
            if (kind == ElementKind::Source || kind == ElementKind::Doublet) {
                warnings.push_back(std::format("Element #{} is inside body #{}, whose sources cancel its flow outside.", j + 1, i + 1));
            } else {
                warnings.push_back(std::format("Element #{} goes through body #{}, so the forces on the body are not right.", j + 1, i + 1));
            }
        }
    }
    const auto inFluid = [&](Vec3 p) {
        return std::ranges::all_of(model.field.walls, [&](const SymmetryPlane& wall) { return wall.distance(p) >= -tolerance; });
    };
    if (std::ranges::any_of(panels.grid.nodes, [&](Vec3 p) { return inFluid(p) && !scene.view.box.contains(p); })) {
        warnings.push_back(std::format("Body #{} reaches out of the region shown (View → Region shown).", i + 1));
    }
}

// Notes about vortex `i` (0-based) of the scene.
void addVortexWarnings(const Scene& scene, std::size_t i, std::vector<std::string>& warnings) {
    const SceneElement& element = scene.elements[i];
    const Box3& box = scene.view.box;
    const auto* line = std::get_if<VortexLine>(&element);
    const auto* ring = std::get_if<VortexRing>(&element);
    for (std::size_t j = 0; j < scene.elements.size(); ++j) {
        const auto* wall = std::get_if<SymmetryPlane>(&scene.elements[j]);
        if (wall == nullptr) continue;
        const double distance = wall->distance(*anchorPoint(element));
        const double across = std::abs(dot(line != nullptr ? line->axis.unit() : ring->axis.unit(), wall->normal.unit()));
        // How far it reaches to either side of its middle.
        const double reach = ring != nullptr ? ring->radius * std::sqrt(std::max(0.0, 1.0 - across * across))
                             : across > k_tolerance ? std::numeric_limits<double>::infinity()
                                                    : 0.0;
        if (distance + reach < -k_tolerance) {
            warnings.push_back(std::format("Element #{} is behind wall #{}, outside the flow. Only its image is in the fluid; turn the "
                                           "wall's normal round to swap the sides.", i + 1, j + 1));
        } else if (distance - reach <= k_tolerance && !same(element, mirror(element, *wall))) {
            if (reach <= k_tolerance || (ring != nullptr && std::abs(distance) <= k_tolerance && across > 1.0 - k_tolerance)) {
                warnings.push_back(std::format("Element #{} lies in wall #{}: its image cancels it, so it has no effect.", i + 1, j + 1));
            } else {
                warnings.push_back(std::format("Element #{} goes through wall #{} at an angle: its image comes out of the wall there, "
                                               "into the fluid.", i + 1, j + 1));
            }
        }
    }
    bool inView = box.contains(*anchorPoint(element));
    if (line != nullptr) {
        double t0 = -std::numeric_limits<double>::infinity();
        double t1 = std::numeric_limits<double>::infinity();
        inView = clipLine(line->position, line->axis.unit(), box, t0, t1);
    }
    if (!inView) warnings.push_back(std::format("Element #{} is outside the region shown (View → Region shown).", i + 1));
}

} // namespace

FlowModel buildFlowModel(const Scene& scene) {
    FlowModel model;
    std::vector<SceneElement> centred; // the sources, doublets and vortices
    for (const SceneElement& element : scene.elements) {
        if (const auto* uniform = std::get_if<UniformFlow>(&element)) model.field.freeStream += uniform->velocity();
        else if (const auto* wall = std::get_if<SymmetryPlane>(&element)) model.field.walls.push_back(*wall);
        else if (const auto* wing = std::get_if<Wing>(&element)) model.wings.push_back(*wing);
        else if (const auto* body = std::get_if<Body>(&element)) model.bodies.push_back(*body);
        else centred.push_back(element);
    }
    if (!model.field.walls.empty()) {
        model.field.freeStream = alongWalls(model.field.freeStream, model.field.walls);
        model.images = buildImages(centred, model.field.walls, k_maxImagesPerElement, model.imagesExact);
    }
    for (const std::vector<SceneElement>* list : {&centred, &model.images}) {
        for (const SceneElement& element : *list) {
            if (const auto* source = std::get_if<PointSource>(&element)) model.field.sources.push_back(*source);
            if (const auto* doublet = std::get_if<PointDoublet>(&element)) model.field.doublets.push_back(*doublet);
            if (const auto* line = std::get_if<VortexLine>(&element)) model.field.lines.push_back(*line);
            if (const auto* ring = std::get_if<VortexRing>(&element)) model.field.rings.push_back(*ring);
        }
    }
    model.freeStreamSpeed = length(model.field.freeStream);
    if (!model.wings.empty() || !model.bodies.empty()) addSurfaces(scene, model);
    return model;
}

std::vector<StagnationPoint> stagnationPoints(const FlowModel& model, const Box3& box, double referenceSpeed) {
    std::vector<StagnationPoint> points = findStagnationPoints(model.field, box, referenceSpeed);
    for (std::size_t b = 0; b < model.bodyLoads.size(); ++b) {
        for (const Vec3 p : model.bodyLoads[b].stagnationPoints) {
            if (box.contains(p) && model.field.inDomain(p, 1e-6 * box.diagonal())) points.push_back({.position = p, .gradient = {}, .body = b});
        }
    }
    return points;
}

std::vector<std::string> sceneWarnings(const Scene& scene, const FlowModel& model) {
    std::vector<std::string> warnings;
    const std::vector<SceneElement>& elements = scene.elements;
    Vec3 stream;
    for (std::size_t i = 0; i < elements.size(); ++i) {
        if (const auto* uniform = std::get_if<UniformFlow>(&elements[i])) stream += uniform->velocity();
        const ElementKind kind = kindOf(elements[i]);
        if (kind == ElementKind::Wing) addWingWarnings(scene, model, i, warnings);
        if (kind == ElementKind::Body) addBodyWarnings(scene, model, i, warnings);
        if (kind == ElementKind::VortexLine || kind == ElementKind::VortexRing) addVortexWarnings(scene, i, warnings);
        if (kind != ElementKind::Source && kind != ElementKind::Doublet) continue;
        const Vec3 p = *anchorPoint(elements[i]);
        for (std::size_t j = 0; j < elements.size(); ++j) {
            if (const auto* wall = std::get_if<SymmetryPlane>(&elements[j])) {
                const double distance = wall->distance(p);
                if (std::abs(distance) <= k_tolerance) {
                    warnings.push_back(std::format("Element #{} lies on wall #{}: it coincides with its own image, and only "
                                                   "half of its flow is on the fluid's side.", i + 1, j + 1));
                } else if (distance < 0.0) {
                    warnings.push_back(std::format("Element #{} is behind wall #{}, outside the flow. Only its image is in "
                                                   "the fluid; turn the wall's normal round to swap the sides.", i + 1, j + 1));
                }
            } else if (j > i && (kindOf(elements[j]) == ElementKind::Source || kindOf(elements[j]) == ElementKind::Doublet) &&
                       close(p, *anchorPoint(elements[j]))) {
                warnings.push_back(std::format("Elements #{} and #{} are at the same point: their singularities coincide.",
                                               i + 1, j + 1));
            }
        }
        if (!scene.view.box.contains(p)) {
            warnings.push_back(std::format("Element #{} is outside the region shown (View → Region shown).", i + 1));
        }
    }
    if (const double before = length(stream); before - model.freeStreamSpeed > 1e-9 * before) {
        warnings.push_back(std::format("The walls stop part of the uniform flow: V∞ = {:.4g} is left of {:.4g}, along every wall.",
                                       model.freeStreamSpeed, before));
    }
    if (!model.imagesExact) {
        warnings.push_back("These walls need infinitely many images (parallel walls, or walls not meeting at 180°/k). The "
                           "series is cut off, so a little flow crosses the walls; the status bar shows how much.");
    }
    return warnings;
}

std::optional<double> wallLeakage(const FlowField& field, const Box3& box, int samples) {
    const double guard = 0.01 * box.diagonal();
    struct Sample {
        Vec3 position;
        Vec3 normal;
    };
    std::vector<Sample> places;
    for (const SymmetryPlane& wall : field.walls) {
        const std::vector<Vec3> outline = wallOutline(wall, box);
        // A fan of points: along lines from the first corner to the other edges.
        for (std::size_t edge = 1; edge + 1 < outline.size(); ++edge) {
            for (int i = 0; i <= samples; ++i) {
                const Vec3 end = outline[edge] + (outline[edge + 1] - outline[edge]) * (static_cast<double>(i) / samples);
                for (int k = 0; k <= samples; ++k) {
                    const Vec3 p = outline[0] + (end - outline[0]) * (static_cast<double>(k) / samples);
                    if (field.singularDistance(p) >= guard && field.inDomain(p)) places.push_back({p, wall.normal.unit()});
                }
            }
        }
    }
    std::vector<Vec3> velocities(places.size());
    parallelFor(places.size(), 32, [&](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) velocities[i] = field.velocity(places[i].position);
    });
    double normalSpeed = 0.0;
    double speed = 0.0;
    for (std::size_t i = 0; i < places.size(); ++i) {
        normalSpeed = std::max(normalSpeed, std::abs(dot(velocities[i], places[i].normal)));
        speed = std::max(speed, length(velocities[i]));
    }
    if (!(speed > 0.0)) return std::nullopt;
    return normalSpeed / speed;
}

std::vector<Vec3> wallOutline(const SymmetryPlane& wall, const Box3& box) {
    // Start from a square bigger than the box and cut it with the box's six sides (Sutherland-Hodgman).
    const Vec3 n = wall.normal.unit();
    const Vec3 middle = box.center() - n * wall.distance(box.center());
    const auto [u, v] = frameAround(n);
    const double r = 2.0 * box.diagonal();
    std::vector<Vec3> polygon = {middle + u * r + v * r, middle - u * r + v * r, middle - u * r - v * r, middle + u * r - v * r};
    const std::array<std::pair<Vec3, Vec3>, 6> sides = {{{box.min, {1, 0, 0}}, {box.min, {0, 1, 0}}, {box.min, {0, 0, 1}},
                                                         {box.max, {-1, 0, 0}}, {box.max, {0, -1, 0}}, {box.max, {0, 0, -1}}}};
    // A wall lying in one of the sides counts as inside whichever way its corners are rounded.
    const double tolerance = 1e-9 * r;
    for (const auto& [point, inward] : sides) {
        std::vector<Vec3> kept;
        for (std::size_t i = 0; i < polygon.size(); ++i) {
            const Vec3 a = polygon[i];
            const Vec3 b = polygon[(i + 1) % polygon.size()];
            const double da = dot(a - point, inward) + tolerance;
            const double db = dot(b - point, inward) + tolerance;
            if (da >= 0.0) kept.push_back(a);
            if ((da >= 0.0) != (db >= 0.0)) kept.push_back(a + (b - a) * (da / (da - db)));
        }
        polygon = std::move(kept);
        if (polygon.empty()) return {};
    }
    return polygon.size() >= 3 ? polygon : std::vector<Vec3>{};
}

} // namespace pfl::flow3d
