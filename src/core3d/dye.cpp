#include "core3d/dye.hpp"

#include <algorithm>
#include <cstddef>

namespace pfl::flow3d {

std::vector<Vec3> emitterPositions(const DyeRake& rake) {
    const int n = std::clamp(rake.emitters, 1, k_maxRakeEmitters);
    if (n == 1) return {(rake.start + rake.end) * 0.5};
    std::vector<Vec3> positions;
    positions.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) positions.push_back(rake.start + (rake.end - rake.start) * (static_cast<double>(i) / (n - 1)));
    return positions;
}

std::optional<std::string> dyeRakeError(const DyeRake& rake) {
    if (!isFinite(rake.start) || !isFinite(rake.end)) return "The end points must be finite numbers.";
    if (rake.emitters < 1 || rake.emitters > k_maxRakeEmitters) {
        return "The number of emitters must be between 1 and " + std::to_string(k_maxRakeEmitters) + ".";
    }
    return std::nullopt;
}

} // namespace pfl::flow3d
