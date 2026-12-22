#include "core3d/scene.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <iterator>
#include <span>
#include <utility>
#include <variant>

namespace pfl::flow3d {
namespace {

constexpr double k_tolerance = 1e-9;
constexpr int k_maxGenerations = 24;
constexpr std::size_t k_maxImagesPerElement = 48;

bool close(double a, double b) { return std::abs(a - b) <= k_tolerance * (1.0 + std::max(std::abs(a), std::abs(b))); }
bool close(Vec3 a, Vec3 b) { return close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z); }

// True for two sources, or two doublets, with the same parameters.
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
    return false;
}

Vec3 mirrored(Vec3 direction, Vec3 normal) { return direction - normal * (2.0 * dot(direction, normal)); }

// Image of a source or doublet.
SceneElement mirror(const SceneElement& element, const SymmetryPlane& wall) {
    if (const auto* s = std::get_if<PointSource>(&element)) {
        return PointSource{.strength = s->strength, .position = reflect(s->position, wall)};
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

// Every distinct mirror image of `elements`, generation by generation until no new ones appear.
std::vector<SceneElement> buildImages(const std::vector<SceneElement>& elements, std::span<const SymmetryPlane> walls,
                                      bool& exact) {
    exact = true;
    if (elements.empty()) return {};
    std::vector<SceneElement> all = elements;
    std::vector<SceneElement> frontier = elements;
    const std::size_t cap = elements.size() * (k_maxImagesPerElement + 1);
    for (int generation = 0; generation < k_maxGenerations && !frontier.empty() && all.size() < cap; ++generation) {
        std::vector<SceneElement> next;
        for (const SceneElement& e : frontier) {
            for (const SymmetryPlane& wall : walls) {
                SceneElement image = mirror(e, wall);
                if (all.size() >= cap || std::ranges::any_of(all, [&](const SceneElement& o) { return same(o, image); })) continue;
                all.push_back(image);
                next.push_back(std::move(image));
            }
        }
        frontier = std::move(next);
    }
    exact = frontier.empty() && all.size() < cap;
    return {std::make_move_iterator(all.begin() + static_cast<std::ptrdiff_t>(elements.size())), std::make_move_iterator(all.end())};
}

} // namespace

Vec3 reflect(Vec3 p, const SymmetryPlane& wall) { return p - wall.normal.unit() * (2.0 * wall.distance(p)); }

FlowModel buildFlowModel(const Scene& scene) {
    FlowModel model;
    std::vector<SceneElement> centred; // the sources and doublets
    for (const SceneElement& element : scene.elements) {
        if (const auto* uniform = std::get_if<UniformFlow>(&element)) model.field.freeStream += uniform->velocity();
        else if (const auto* wall = std::get_if<SymmetryPlane>(&element)) model.field.walls.push_back(*wall);
        else centred.push_back(element);
    }
    if (!model.field.walls.empty()) {
        model.field.freeStream = alongWalls(model.field.freeStream, model.field.walls);
        model.images = buildImages(centred, model.field.walls, model.imagesExact);
    }
    for (const std::vector<SceneElement>* list : {&centred, &model.images}) {
        for (const SceneElement& element : *list) {
            if (const auto* source = std::get_if<PointSource>(&element)) model.field.sources.push_back(*source);
            if (const auto* doublet = std::get_if<PointDoublet>(&element)) model.field.doublets.push_back(*doublet);
        }
    }
    model.freeStreamSpeed = length(model.field.freeStream);
    return model;
}

std::vector<std::string> sceneWarnings(const Scene& scene, const FlowModel& model) {
    std::vector<std::string> warnings;
    const std::vector<SceneElement>& elements = scene.elements;
    Vec3 stream;
    for (std::size_t i = 0; i < elements.size(); ++i) {
        if (const auto* uniform = std::get_if<UniformFlow>(&elements[i])) stream += uniform->velocity();
        const ElementKind kind = kindOf(elements[i]);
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
            } else if (j > i && kindOf(elements[j]) != ElementKind::Uniform && close(p, *anchorPoint(elements[j]))) {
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
    double normalSpeed = 0.0;
    double speed = 0.0;
    int count = 0;
    const double guard = 0.01 * box.diagonal();
    for (const SymmetryPlane& wall : field.walls) {
        const std::vector<Vec3> outline = wallOutline(wall, box);
        // A fan of points: along lines from the first corner to the other edges.
        for (std::size_t edge = 1; edge + 1 < outline.size(); ++edge) {
            for (int i = 0; i <= samples; ++i) {
                const Vec3 end = outline[edge] + (outline[edge + 1] - outline[edge]) * (static_cast<double>(i) / samples);
                for (int k = 0; k <= samples; ++k) {
                    const Vec3 p = outline[0] + (end - outline[0]) * (static_cast<double>(k) / samples);
                    if (field.singularDistance(p) < guard || !field.inDomain(p)) continue;
                    const Vec3 v = field.velocity(p);
                    normalSpeed = std::max(normalSpeed, std::abs(dot(v, wall.normal.unit())));
                    speed = std::max(speed, length(v));
                    ++count;
                }
            }
        }
    }
    if (count == 0 || !(speed > 0.0)) return std::nullopt;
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
