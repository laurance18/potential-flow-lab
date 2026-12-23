#include "core3d/parameters.hpp"

#include <array>
#include <format>
#include <utility>

namespace pfl::flow3d {
namespace {

template <typename T, double T::*Field>
constexpr ElementParameter field(const char* label, ParameterKind kind) {
    return {label, kind, [](const SceneElement& e) { return std::get<T>(e).*Field; }, [](SceneElement& e, double v) { std::get<T>(e).*Field = v; }};
}

template <typename T, Vec3 T::*Point, double Vec3::*Coord>
constexpr ElementParameter coordinate(const char* label) {
    return {label, ParameterKind::Position, [](const SceneElement& e) { return std::get<T>(e).*Point.*Coord; },
            [](SceneElement& e, double v) { std::get<T>(e).*Point.*Coord = v; }};
}

template <typename T, Direction T::*Axis, double Direction::*Part>
constexpr ElementParameter angle(const char* label) {
    return {label, ParameterKind::Angle, [](const SceneElement& e) { return std::get<T>(e).*Axis.*Part; },
            [](SceneElement& e, double v) { std::get<T>(e).*Axis.*Part = v; }};
}

constexpr std::array k_uniform = {
    field<UniformFlow, &UniformFlow::speed>("Speed V∞", ParameterKind::Speed),
    angle<UniformFlow, &UniformFlow::direction, &Direction::azimuth>("Azimuth"),
    angle<UniformFlow, &UniformFlow::direction, &Direction::elevation>("Elevation"),
};
constexpr std::array k_source = {
    field<PointSource, &PointSource::strength>("Strength Λ", ParameterKind::Strength),
    coordinate<PointSource, &PointSource::position, &Vec3::x>("x₀"),
    coordinate<PointSource, &PointSource::position, &Vec3::y>("y₀"),
    coordinate<PointSource, &PointSource::position, &Vec3::z>("z₀"),
};
constexpr std::array k_doublet = {
    field<PointDoublet, &PointDoublet::strength>("Strength μ", ParameterKind::Strength),
    coordinate<PointDoublet, &PointDoublet::position, &Vec3::x>("x₀"),
    coordinate<PointDoublet, &PointDoublet::position, &Vec3::y>("y₀"),
    coordinate<PointDoublet, &PointDoublet::position, &Vec3::z>("z₀"),
    angle<PointDoublet, &PointDoublet::axis, &Direction::azimuth>("Azimuth"),
    angle<PointDoublet, &PointDoublet::axis, &Direction::elevation>("Elevation"),
};
constexpr std::array k_wall = {
    coordinate<SymmetryPlane, &SymmetryPlane::point, &Vec3::x>("x₀"),
    coordinate<SymmetryPlane, &SymmetryPlane::point, &Vec3::y>("y₀"),
    coordinate<SymmetryPlane, &SymmetryPlane::point, &Vec3::z>("z₀"),
    angle<SymmetryPlane, &SymmetryPlane::normal, &Direction::azimuth>("Azimuth"),
    angle<SymmetryPlane, &SymmetryPlane::normal, &Direction::elevation>("Elevation"),
};
constexpr std::array k_wing = {
    field<Wing, &Wing::incidence>("Incidence", ParameterKind::Angle),
    field<Wing, &Wing::span>("Span b", ParameterKind::Length),
    field<Wing, &Wing::rootChord>("Root chord", ParameterKind::Length),
    field<Wing, &Wing::tipChord>("Tip chord", ParameterKind::Length),
    field<Wing, &Wing::sweep>("Sweep", ParameterKind::Angle),
    field<Wing, &Wing::dihedral>("Dihedral", ParameterKind::Angle),
    field<Wing, &Wing::twist>("Twist", ParameterKind::Angle),
    field<Wing, &Wing::bank>("Bank", ParameterKind::Angle),
    field<Wing, &Wing::heading>("Heading", ParameterKind::Angle),
    coordinate<Wing, &Wing::position, &Vec3::x>("x₀"),
    coordinate<Wing, &Wing::position, &Vec3::y>("y₀"),
    coordinate<Wing, &Wing::position, &Vec3::z>("z₀"),
};
constexpr std::array k_body = {
    field<Body, &Body::incidence>("Incidence", ParameterKind::Angle),
    field<Body, &Body::length>("Length", ParameterKind::Length),
    field<Body, &Body::width>("Width", ParameterKind::Length),
    field<Body, &Body::height>("Height", ParameterKind::Length),
    field<Body, &Body::bank>("Bank", ParameterKind::Angle),
    field<Body, &Body::heading>("Heading", ParameterKind::Angle),
    coordinate<Body, &Body::position, &Vec3::x>("x₀"),
    coordinate<Body, &Body::position, &Vec3::y>("y₀"),
    coordinate<Body, &Body::position, &Vec3::z>("z₀"),
    field<Body, &Body::noseShare>("Nose of a fuselage", ParameterKind::Share),
    field<Body, &Body::tailShare>("Tail of a fuselage", ParameterKind::Share),
};
constexpr std::array k_vortexLine = {
    field<VortexLine, &VortexLine::circulation>("Circulation Γ", ParameterKind::Strength),
    coordinate<VortexLine, &VortexLine::position, &Vec3::x>("x₀"),
    coordinate<VortexLine, &VortexLine::position, &Vec3::y>("y₀"),
    coordinate<VortexLine, &VortexLine::position, &Vec3::z>("z₀"),
    angle<VortexLine, &VortexLine::axis, &Direction::azimuth>("Azimuth"),
    angle<VortexLine, &VortexLine::axis, &Direction::elevation>("Elevation"),
};
constexpr std::array k_vortexRing = {
    field<VortexRing, &VortexRing::circulation>("Circulation Γ", ParameterKind::Strength),
    field<VortexRing, &VortexRing::radius>("Radius R", ParameterKind::Length),
    coordinate<VortexRing, &VortexRing::position, &Vec3::x>("x₀"),
    coordinate<VortexRing, &VortexRing::position, &Vec3::y>("y₀"),
    coordinate<VortexRing, &VortexRing::position, &Vec3::z>("z₀"),
    angle<VortexRing, &VortexRing::axis, &Direction::azimuth>("Azimuth"),
    angle<VortexRing, &VortexRing::axis, &Direction::elevation>("Elevation"),
};

} // namespace

std::span<const ElementParameter> elementParameters(ElementKind kind) {
    switch (kind) {
    case ElementKind::Uniform: return k_uniform;
    case ElementKind::Source: return k_source;
    case ElementKind::Doublet: return k_doublet;
    case ElementKind::Wall: return k_wall;
    case ElementKind::Wing: return k_wing;
    case ElementKind::Body: return k_body;
    case ElementKind::VortexLine: return k_vortexLine;
    case ElementKind::VortexRing: return k_vortexRing;
    }
    return {};
}

const ElementParameter* findParameter(const Scene& scene, ParameterRef ref) {
    if (ref.element >= scene.elements.size()) return nullptr;
    const std::span<const ElementParameter> parameters = elementParameters(kindOf(scene.elements[ref.element]));
    return ref.parameter < parameters.size() ? &parameters[ref.parameter] : nullptr;
}

std::string parameterName(const Scene& scene, ParameterRef ref) {
    const ElementParameter* parameter = findParameter(scene, ref);
    if (parameter == nullptr) return "-";
    return std::format("#{} {}: {}", ref.element + 1, kindName(kindOf(scene.elements[ref.element])), parameter->label);
}

std::optional<SceneElement> withParameter(const Scene& scene, ParameterRef ref, double value) {
    const ElementParameter* parameter = findParameter(scene, ref);
    if (parameter == nullptr) return std::nullopt;
    SceneElement element = scene.elements[ref.element];
    parameter->set(element, value);
    if (elementError(element)) return std::nullopt;
    return element;
}

} // namespace pfl::flow3d
