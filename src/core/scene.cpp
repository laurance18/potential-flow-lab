#include "core/scene.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>

namespace pfl {
namespace {

using std::numbers::pi;
constexpr double k_degrees = 180.0 / pi;
constexpr double k_coincidenceTolerance = 1e-9;

template <typename... Ts>
struct Overloaded : Ts... {
    using Ts::operator()...;
};

std::string formatPoint(Vec2 p) { return std::format("({:.4g}, {:.4g})", p.x, p.y); }

bool coincide(Vec2 a, Vec2 b) {
    const double scale = 1.0 + std::max(length(a), length(b));
    return length(a - b) <= k_coincidenceTolerance * scale;
}

double distanceToWall(Vec2 p, const SymmetryWall& wall) { return std::abs(dot(p - wall.point, wall.normal())); }

// The flow element of a scene element, or nullopt for a vortex patch, a wall, a panel body or a thin airfoil.
std::optional<FlowElement> asFlowElement(const SceneElement& element) {
    return std::visit(Overloaded{
                          [](const VortexPatch&) -> std::optional<FlowElement> { return std::nullopt; },
                          [](const SymmetryWall&) -> std::optional<FlowElement> { return std::nullopt; },
                          [](const PanelBody&) -> std::optional<FlowElement> { return std::nullopt; },
                          [](const ThinAirfoil&) -> std::optional<FlowElement> { return std::nullopt; },
                          [](const auto& e) -> std::optional<FlowElement> { return FlowElement{e}; },
                      },
                      element);
}

std::string describeAirfoil(const ThinAirfoil& e) {
    const std::string turn = e.angle != 0.0 ? std::format(", θ = {:.4g}°", e.angle * k_degrees) : std::string();
    return std::format("{}, chord {:.4g} at {}{}, N = {}", airfoilName(e), e.chord, formatPoint(e.position), turn, e.panels);
}

// Distance from p to the segment a-b.
double segmentDistance(Vec2 p, Vec2 a, Vec2 b) {
    const Vec2 d = b - a;
    const double l2 = lengthSquared(d);
    const double t = l2 > 0.0 ? std::clamp(dot(p - a, d) / l2, 0.0, 1.0) : 0.0;
    return length(p - (a + d * t));
}

bool segmentsCross(Vec2 a, Vec2 b, Vec2 c, Vec2 d) {
    const double o1 = cross(b - a, c - a);
    const double o2 = cross(b - a, d - a);
    const double o3 = cross(d - c, a - c);
    const double o4 = cross(d - c, b - c);
    return ((o1 > 0.0) != (o2 > 0.0)) && ((o3 > 0.0) != (o4 > 0.0));
}

// The polyline (open) or polygon (closed) a crosses polyline b.
bool linesCross(const std::vector<Vec2>& a, bool aClosed, const std::vector<Vec2>& b, bool bClosed) {
    const std::size_t na = aClosed ? a.size() : a.size() - 1;
    const std::size_t nb = bClosed ? b.size() : b.size() - 1;
    for (std::size_t i = 0; i < na; ++i) {
        for (std::size_t j = 0; j < nb; ++j) {
            if (segmentsCross(a[i], a[(i + 1) % a.size()], b[j], b[(j + 1) % b.size()])) return true;
        }
    }
    return false;
}

std::string describeBody(const PanelBody& e) {
    const std::string turn = e.angle != 0.0 ? std::format(", θ = {:.4g}°", e.angle * k_degrees) : std::string();
    if (e.shape == PanelShape::Rectangle) {
        return std::format("{:.4g} × {:.4g} rectangle at {}{}, N = {}", 2.0 * e.semiAxisA, 2.0 * e.semiAxisB,
                           formatPoint(e.position), turn, e.panels);
    }
    if (e.shape == PanelShape::Naca) {
        return std::format("{}, chord {:.4g} at {}{}, N = {}", nacaName(e), 2.0 * e.semiAxisA, formatPoint(e.position),
                           turn, e.panels);
    }
    if (e.shape == PanelShape::Custom) {
        return std::format("{} outline \"{}\" ({} points), {:.4g} × {:.4g} at {}{}, N = {}", e.smooth ? "smooth" : "straight",
                           e.name.empty() ? "custom" : e.name, e.outline.size(), 2.0 * e.semiAxisA, 2.0 * e.semiAxisB,
                           formatPoint(e.position), turn, e.panels);
    }
    if (e.semiAxisA == e.semiAxisB) {
        return std::format("circle a = {:.4g} at {}, N = {}", e.semiAxisA, formatPoint(e.position), e.panels);
    }
    return std::format("ellipse a = {:.4g}, b = {:.4g} at {}{}, N = {}", e.semiAxisA, e.semiAxisB, formatPoint(e.position),
                       turn, e.panels);
}

} // namespace

const char* kindName(ElementKind kind) {
    switch (kind) {
    case ElementKind::Uniform: return "Uniform flow";
    case ElementKind::SourceSink: return "Source / sink";
    case ElementKind::Vortex: return "Point vortex";
    case ElementKind::VortexPatch: return "Vortex patch";
    case ElementKind::Doublet: return "Doublet";
    case ElementKind::Sector: return "Sector (wedge) flow";
    case ElementKind::Wall: return "Symmetry wall";
    case ElementKind::PanelBody: return "Source-panel body";
    case ElementKind::ThinAirfoil: return "Vortex-sheet airfoil";
    }
    return "?";
}

SceneElement defaultElement(ElementKind kind, Vec2 position) {
    switch (kind) {
    case ElementKind::Uniform: return UniformFlow{.speed = 1.0, .angle = 0.0};
    case ElementKind::SourceSink: return SourceSink{.strength = 2.0 * pi, .position = position};
    case ElementKind::Vortex: return Vortex{.circulation = 2.0 * pi, .position = position};
    case ElementKind::VortexPatch: return VortexPatch{.circulation = 2.0 * pi, .position = position, .radius = 0.5};
    case ElementKind::Doublet: return Doublet{.strength = 1.0, .position = position, .angle = 0.0};
    case ElementKind::Sector: return SectorFlow{.strength = 1.0, .vertex = position, .wall1 = 0.0, .wall2 = pi / 2.0};
    case ElementKind::Wall: return SymmetryWall{.point = position, .angle = 0.0};
    case ElementKind::PanelBody: return PanelBody{.position = position};
    case ElementKind::ThinAirfoil: return ThinAirfoil{.position = position};
    }
    return UniformFlow{};
}

std::string describe(const SceneElement& element) {
    return std::visit(
        Overloaded{
            [](const UniformFlow& e) { return std::format("U = {:.4g}, α = {:.4g}°", e.speed, e.angle * k_degrees); },
            [](const SourceSink& e) {
                return std::format("Λ = {:.4g} at {}{}", e.strength, formatPoint(e.position),
                                   e.strength < 0.0 ? " (sink)" : "");
            },
            [](const Vortex& e) {
                return std::format("Γ = {:.4g} at {}{}", e.circulation, formatPoint(e.position), e.pinned ? ", pinned" : "");
            },
            [](const VortexPatch& e) {
                return std::format("Γ = {:.4g}, R = {:.4g} at {}, N = {}{}", e.circulation, e.radius, formatPoint(e.position),
                                   e.count, e.pinned ? ", pinned" : "");
            },
            [](const Doublet& e) {
                return std::format("μ = {:.4g} at {}, β = {:.4g}°", e.strength, formatPoint(e.position),
                                   e.angle * k_degrees);
            },
            [](const SectorFlow& e) {
                return std::format("V = {:.4g} at {}, θ₁ = {:.4g}°, θ₂ = {:.4g}° (n = {:.4g})", e.strength,
                                   formatPoint(e.vertex), e.wall1 * k_degrees, e.wall2 * k_degrees, e.exponent());
            },
            [](const SymmetryWall& e) {
                return std::format("through {} at {:.4g}°", formatPoint(e.point), e.angle * k_degrees);
            },
            [](const PanelBody& e) { return describeBody(e); },
            [](const ThinAirfoil& e) { return describeAirfoil(e); },
        },
        element);
}

std::optional<std::string> sceneElementError(const SceneElement& element) {
    if (const auto* wall = std::get_if<SymmetryWall>(&element)) {
        if (!std::isfinite(wall->point.x) || !std::isfinite(wall->point.y) || !std::isfinite(wall->angle)) {
            return "All parameters must be finite numbers.";
        }
        return std::nullopt;
    }
    if (const auto* patch = std::get_if<VortexPatch>(&element)) return vortexPatchError(*patch);
    if (const auto* body = std::get_if<PanelBody>(&element)) return panelBodyError(*body);
    if (const auto* airfoil = std::get_if<ThinAirfoil>(&element)) return thinAirfoilError(*airfoil);
    return validationError(*asFlowElement(element));
}

std::optional<Vec2> anchorPoint(const SceneElement& element) {
    return std::visit(Overloaded{
                          [](const UniformFlow&) -> std::optional<Vec2> { return std::nullopt; },
                          [](const SectorFlow& e) -> std::optional<Vec2> { return e.vertex; },
                          [](const SymmetryWall& e) -> std::optional<Vec2> { return e.point; },
                          [](const auto& e) -> std::optional<Vec2> { return e.position; },
                      },
                      element);
}

SceneElement movedTo(SceneElement element, Vec2 position) {
    std::visit(Overloaded{
                   [](UniformFlow&) {},
                   [position](SectorFlow& e) { e.vertex = position; },
                   [position](SymmetryWall& e) { e.point = position; },
                   [position](auto& e) { e.position = position; },
               },
               element);
    return element;
}

bool isFreeVortex(const SceneElement& element) {
    if (const auto* patch = std::get_if<VortexPatch>(&element)) return !patch->pinned;
    const auto* vortex = std::get_if<Vortex>(&element);
    return vortex != nullptr && !vortex->pinned;
}

std::optional<std::string> motionObstacle(const Scene& scene) {
    for (std::size_t i = 0; i < scene.elements.size(); ++i) {
        const ElementKind kind = kindOf(scene.elements[i]);
        if (kind != ElementKind::Doublet && kind != ElementKind::Sector && !isPanelKind(kind)) continue;
        return std::format("Vortices can only move among uniform flows, sources, sinks and walls, not with #{} ({}).", i + 1,
                           kindName(kind));
    }
    if (std::ranges::none_of(scene.elements, isFreeVortex)) return "There is no vortex that is free to move.";
    return std::nullopt;
}

bool vorticesMove(const Scene& scene) { return scene.motion.freeVortices && !motionObstacle(scene); }

const char* FlowModel::noPressureReason() const {
    if (!steady) return "No Cp while vortices are free to move: the flow is unsteady.";
    if (rotational) return "No Cp with a vortex patch: the fluid inside it turns.";
    if (!(freeStreamSpeed > 0.0)) return "Cp needs a free stream: add a uniform flow.";
    return nullptr;
}

FlowModel buildFlowModel(const Scene& scene, bool solvePanels) {
    FlowModel model;
    model.steady = !vorticesMove(scene);
    std::vector<FlowElement> flows;
    std::vector<PanelBody> bodies;
    std::vector<std::size_t> bodyElements;
    std::vector<ThinAirfoil> airfoils;
    std::vector<std::size_t> airfoilElements;
    std::vector<CloudVortex> patchVortexList;
    for (std::size_t i = 0; i < scene.elements.size(); ++i) {
        const SceneElement& element = scene.elements[i];
        if (const auto* wall = std::get_if<SymmetryWall>(&element)) {
            model.walls.push_back(*wall);
        } else if (const auto* body = std::get_if<PanelBody>(&element)) {
            bodies.push_back(*body);
            bodyElements.push_back(i);
        } else if (const auto* airfoil = std::get_if<ThinAirfoil>(&element)) {
            airfoils.push_back(*airfoil);
            airfoilElements.push_back(i);
        } else if (const auto* patch = std::get_if<VortexPatch>(&element)) {
            if (vortexPatchError(*patch)) continue;
            for (const Vec2 p : patchVortices(*patch)) {
                patchVortexList.push_back({.position = p, .circulation = patch->circulation / patch->count, .core = patchCore(*patch)});
            }
        } else {
            flows.push_back(*asFlowElement(element));
        }
    }

    ImageSystem images = buildImageSystem(flows, model.walls);
    model.imagesExact = images.exact;
    model.images = std::move(images.images);

    Complex freeStream{};
    for (const FlowElement& flow : flows) {
        if (const auto* uniform = std::get_if<UniformFlow>(&flow)) {
            const UniformFlow constrained = constrainToWalls(*uniform, model.walls);
            freeStream += complexVelocity(constrained, {});
            model.field.elements.push_back(constrained);
        } else if (images.rows.empty() || !mirror(flow, model.walls.front())) {
            model.field.elements.push_back(flow); // otherwise it is in its row
        }
    }
    model.field.rows = std::move(images.rows);
    model.field.elements.insert(model.field.elements.end(), model.images.begin(), model.images.end());
    if (!patchVortexList.empty()) {
        ImageGroup group = buildImageGroup(model.walls);
        model.imagesExact = model.imagesExact && group.exact;
        model.rotational = true;
        model.field.patches = std::make_shared<const VortexCloud>(std::move(patchVortexList), std::move(group));
    }
    model.freeStream = velocityFromW(freeStream);
    model.freeStreamSpeed = std::abs(freeStream);
    // Last, since the panels must cancel the normal flow of everything else, images included.
    if (solvePanels && (!bodies.empty() || !airfoils.empty())) {
        PanelSolution solution = solvePanelMethods(bodies, bodyElements, airfoils, airfoilElements, model.field);
        model.field.panelBodies = std::move(solution.bodies);
        model.field.vortexSheets = std::move(solution.sheets);
    }
    return model;
}

std::vector<std::string> sceneWarnings(const Scene& scene, const FlowModel& model) {
    std::vector<std::string> warnings;
    const auto& elements = scene.elements;

    // Singular points (and sector vertices) of the original elements, with their 1-based numbers.
    struct Centre {
        std::size_t number;
        Vec2 point;
    };
    std::vector<Centre> centres;
    std::vector<std::pair<std::size_t, SymmetryWall>> walls;
    std::vector<std::pair<std::size_t, std::vector<Vec2>>> bodies; // panel bodies and their vertices
    std::vector<std::pair<std::size_t, std::vector<Vec2>>> airfoils; // thin airfoils and their camber lines
    for (std::size_t i = 0; i < elements.size(); ++i) {
        const SceneElement& e = elements[i];
        if (const auto* wall = std::get_if<SymmetryWall>(&e)) {
            walls.emplace_back(i + 1, *wall);
        } else if (const auto* body = std::get_if<PanelBody>(&e)) {
            if (!panelBodyError(*body)) bodies.emplace_back(i + 1, panelVertices(*body));
        } else if (const auto* airfoil = std::get_if<ThinAirfoil>(&e)) {
            if (!thinAirfoilError(*airfoil)) airfoils.emplace_back(i + 1, sheetVertices(*airfoil));
        } else if (const auto* sector = std::get_if<SectorFlow>(&e)) {
            centres.push_back({i + 1, sector->vertex});
        } else if (const auto* patch = std::get_if<VortexPatch>(&e)) {
            centres.push_back({i + 1, patch->position});
        } else if (const std::optional<Vec2> point = singularPoint(*asFlowElement(e))) {
            centres.push_back({i + 1, *point});
        }
    }

    for (std::size_t a = 0; a < centres.size(); ++a) {
        for (std::size_t b = a + 1; b < centres.size(); ++b) {
            if (!coincide(centres[a].point, centres[b].point)) continue;
            warnings.push_back(std::format("Elements #{} and #{} share the point {}; their fields add there "
                                           "(e.g. source + vortex is a spiral vortex).",
                                           centres[a].number, centres[b].number, formatPoint(centres[a].point)));
        }
    }

    for (const auto& [wallNumber, wall] : walls) {
        for (const Centre& c : centres) {
            if (distanceToWall(c.point, wall) > k_coincidenceTolerance * (1.0 + length(c.point))) continue;
            if (std::holds_alternative<SectorFlow>(elements[c.number - 1])) continue; // handled below
            warnings.push_back(std::format("Element #{} lies on wall #{} and coincides with its own image "
                                           "(a vortex there is cancelled by it).",
                                           c.number, wallNumber));
        }
        for (std::size_t i = 0; i < elements.size(); ++i) {
            const auto* patch = std::get_if<VortexPatch>(&elements[i]);
            if (patch == nullptr || patch->deformed() || distanceToWall(patch->position, wall) >= patch->radius) continue;
            warnings.push_back(std::format("Vortex patch #{} reaches across wall #{}, where it overlaps its own image and they "
                                           "cancel.",
                                           i + 1, wallNumber));
        }
    }

    for (std::size_t i = 0; i < elements.size(); ++i) {
        if (const auto* uniform = std::get_if<UniformFlow>(&elements[i]); uniform != nullptr && !walls.empty()) {
            const UniformFlow constrained = constrainToWalls(*uniform, model.walls);
            if (std::abs(constrained.speed - uniform->speed) > 1e-9 * (1.0 + uniform->speed)) {
                warnings.push_back(std::format("Uniform flow #{}: only the component along the walls is kept "
                                               "(U = {:.4g} instead of {:.4g}); an infinite wall admits no flow "
                                               "across it.",
                                               i + 1, constrained.speed, uniform->speed));
            }
        }
        if (const auto* sector = std::get_if<SectorFlow>(&elements[i])) {
            for (const auto& [wallNumber, wall] : walls) {
                // A symmetry wall is a streamline of the sector term only if it runs along one of the
                // sector's own walls (through the vertex, parallel to theta1 or theta2).
                const bool throughVertex = distanceToWall(sector->vertex, wall) <= 1e-9 * (1.0 + length(sector->vertex));
                const bool alongWall = std::abs(std::sin(wall.angle - sector->wall1)) <= 1e-9 ||
                                       std::abs(std::sin(wall.angle - sector->wall2)) <= 1e-9;
                if (throughVertex && alongWall) continue;
                warnings.push_back(std::format("Sector #{} is not mirrored by wall #{}, so that wall is not a "
                                               "streamline of the sector flow.",
                                               i + 1, wallNumber));
            }
        }
    }

    const auto sectorCount = std::ranges::count_if(elements, [](const SceneElement& e) {
        return std::holds_alternative<SectorFlow>(e);
    });
    if (sectorCount > 1) {
        warnings.push_back("Several sector flows: the flow domain is the intersection of their wedges.");
    }
    if (!model.field.rows.empty() || (model.field.patches && model.field.patches->images().period)) {
        const Vec2 normal = model.walls.front().normal();
        const auto offset = [&](Vec2 p) { return dot(p - model.walls.front().point, normal); };
        double low = 0.0;
        double high = 0.0;
        for (const SymmetryWall& wall : model.walls) {
            low = std::min(low, offset(wall.point));
            high = std::max(high, offset(wall.point));
        }
        for (const Centre& c : centres) {
            if (std::holds_alternative<SectorFlow>(elements[c.number - 1])) continue;
            const double tolerance = k_coincidenceTolerance * (1.0 + length(c.point));
            if (offset(c.point) >= low - tolerance && offset(c.point) <= high + tolerance) continue;
            warnings.push_back(std::format("Element #{} lies outside the channel, so one of its images lies inside it "
                                           "and acts as a real element there.",
                                           c.number));
        }
    }
    for (const auto& [number, vertices] : bodies) {
        for (const Centre& c : centres) {
            if (!insidePolygon(vertices, c.point)) continue;
            warnings.push_back(std::format("Element #{} lies inside source-panel body #{}. Outside the body only its "
                                           "circulation counts (a vortex gives the body lift, as in a lifting "
                                           "cylinder); the panels cancel the rest of its flow through the surface.",
                                           c.number, number));
        }
        if (!walls.empty()) {
            warnings.push_back(std::format("Source-panel body #{} has no images in the walls, so the walls are not "
                                           "streamlines near it (it does feel the images of the other elements).",
                                           number));
        }
    }
    for (std::size_t a = 0; a < bodies.size(); ++a) {
        for (std::size_t b = a + 1; b < bodies.size(); ++b) {
            const auto overlaps = [](const std::vector<Vec2>& inner, const std::vector<Vec2>& outer) {
                return std::ranges::any_of(inner, [&](Vec2 v) { return insidePolygon(outer, v); });
            };
            if (!overlaps(bodies[a].second, bodies[b].second) && !overlaps(bodies[b].second, bodies[a].second)) continue;
            warnings.push_back(std::format("Source-panel bodies #{} and #{} overlap: panels of one lie inside the "
                                           "other, so the solution has no meaning.",
                                           bodies[a].first, bodies[b].first));
        }
    }
    for (std::size_t a = 0; a < airfoils.size(); ++a) {
        const auto& [number, line] = airfoils[a];
        const auto& airfoil = std::get<ThinAirfoil>(elements[number - 1]);
        if (!(model.freeStreamSpeed > 0.0)) {
            warnings.push_back(std::format("Vortex-sheet airfoil #{}: there is no uniform flow, so no stream passes its "
                                           "trailing edge and it gets no lift from one (and Cp has no reference speed).",
                                           number));
        } else if (const double alpha = angleOfAttack(airfoil, model.freeStream); std::abs(alpha) > 15.0 * pi / 180.0) {
            warnings.push_back(std::format("Vortex-sheet airfoil #{} is at α = {:.3g}°. A real airfoil stalls long before; "
                                           "potential flow keeps the flow attached, and thin-airfoil theory, linear in α, "
                                           "drifts away from the panels.",
                                           number, alpha * k_degrees));
        }
        for (const auto& [bodyNumber, vertices] : bodies) {
            const bool inside = std::ranges::any_of(line, [&](Vec2 v) { return insidePolygon(vertices, v); });
            if (!inside && !linesCross(line, false, vertices, true)) continue;
            warnings.push_back(std::format("Vortex-sheet airfoil #{} runs into source-panel body #{}, so the solution "
                                           "has no meaning.",
                                           number, bodyNumber));
        }
        for (std::size_t b = a + 1; b < airfoils.size(); ++b) {
            if (!linesCross(line, false, airfoils[b].second, false)) continue;
            warnings.push_back(std::format("Vortex-sheet airfoils #{} and #{} cross each other, so the solution has no "
                                           "meaning.",
                                           number, airfoils[b].first));
        }
        for (const Centre& c : centres) {
            double distance = 1e300;
            for (std::size_t k = 0; k + 1 < line.size(); ++k) distance = std::min(distance, segmentDistance(c.point, line[k], line[k + 1]));
            if (distance > 1e-6 * airfoil.chord) continue;
            warnings.push_back(std::format("Element #{} lies on vortex-sheet airfoil #{}: its singular point is on the "
                                           "sheet, where the boundary condition cannot hold.",
                                           c.number, number));
        }
        if (!walls.empty()) {
            warnings.push_back(std::format("Vortex-sheet airfoil #{} has no images in the walls, so the walls are not "
                                           "streamlines near it (it does feel the images of the other elements).",
                                           number));
        }
    }
    if (!model.imagesExact) {
        warnings.push_back("The walls do not form a closed image system (e.g. three parallel walls, or walls not "
                           "meeting at 180°/k); the images were truncated, so the wall condition is approximate.");
    }
    return warnings;
}

WallCheck checkWall(const FlowField& field, const SymmetryWall& wall, const Rect& region, int samples) {
    WallCheck check;
    const Vec2 t = wall.direction();
    double t0 = -1e300;
    double t1 = 1e300;
    if (samples < 1 || !clipLine(wall.point, t, region, t0, t1)) return check;

    const Vec2 n = wall.normal();
    const double guard = 1e-3 * length(region.size());
    for (int i = 0; i < samples; ++i) {
        const double s = t0 + (t1 - t0) * (i + 0.5) / samples;
        const Vec2 p = wall.point + t * s;
        if (!field.inDomain(p) || field.nearSingularity(p, guard)) continue;
        const Vec2 v = field.velocity(p);
        check.maxNormalSpeed = std::max(check.maxNormalSpeed, std::abs(dot(v, n)));
        check.maxSpeed = std::max(check.maxSpeed, length(v));
        ++check.samples;
    }
    return check;
}

} // namespace pfl
