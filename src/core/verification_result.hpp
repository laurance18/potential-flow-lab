// verification_result.hpp: what a physics check finds out, the same in both modes (core/verification.hpp,
// core3d/verification.hpp).
#pragma once

#include <string>
#include <vector>

namespace pfl {

// One value set side by side with theory, for display: e.g. "V at (0, 1)", "(2, 0)", "(2, 0)".
struct Comparison {
    std::string quantity;
    std::string program;
    std::string exact;
};

struct VerificationResult {
    bool passed = false;
    double error = 0.0;     // dimensionless; +infinity when the check could not be made
    double tolerance = 0.0; // passes when error <= tolerance
    std::string errorLabel; // what `error` measures, e.g. "max |V − V_exact| / |V_exact|"
    int samples = 0;        // points, grid nodes or values compared
    std::vector<Comparison> comparisons;
    std::string note;       // anything else worth saying (nodes skipped, why it failed)
};

} // namespace pfl
