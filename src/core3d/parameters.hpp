// parameters.hpp: the numeric parameters of each kind of 3D element, read and written one at a time, for the
// parameter sweep. The counterpart of core/parameters.hpp. Angles are in radians (the UI shows degrees).
#pragma once

#include "core3d/scene.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <string>

namespace pfl::flow3d {

// What a parameter measures; the UI picks the first range of a sweep and the units from it.
enum class ParameterKind { Speed, Strength, Angle, Position, Length, Share };

struct ElementParameter {
    const char* label; // UTF-8, as in the Elements panel without its unit
    ParameterKind kind;
    double (*get)(const SceneElement&);
    void (*set)(SceneElement&, double);
};

std::span<const ElementParameter> elementParameters(ElementKind kind);

// One parameter of one element of a scene.
struct ParameterRef {
    std::size_t element = 0;
    std::size_t parameter = 0;

    friend bool operator==(const ParameterRef&, const ParameterRef&) = default;
};

// The parameter `ref` points to, or nullptr if the scene has no such element or parameter.
const ElementParameter* findParameter(const Scene& scene, ParameterRef ref);

// E.g. "#2 Wing: Incidence" (element numbers are 1-based, as in the Elements panel).
std::string parameterName(const Scene& scene, ParameterRef ref);

// The element `ref` points to with the parameter set to `value`, or nullopt if `ref` is invalid or the value
// makes the element invalid (see elementError()).
std::optional<SceneElement> withParameter(const Scene& scene, ParameterRef ref, double value);

} // namespace pfl::flow3d
