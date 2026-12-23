// verification.hpp: the 3D mode's physics checks, behind Verify → Physics checks. The counterpart of
// core/verification.hpp, with the same rules: the exact side is written out on its own, not with the code it
// tests, and a tolerance is what the method allows, not what the program happens to achieve. That is about 1e-12
// between closed forms, 1e-4 or so where surfaces and lines are traced, and some 0.5% for a wing cut into panels.
//
// The checks are safe to run on any thread, and the unit tests run every one (tests/test_verification3d.cpp).
// io/verification_checks3d.hpp adds the one that needs the file code.
#pragma once

#include "core/verification_result.hpp"
#include "core3d/scene.hpp"

#include <span>

namespace pfl::flow3d {

struct VerificationCheck {
    const char* group;  // e.g. "Elementary flows"
    const char* title;  // e.g. "Point source"
    const char* theory; // the exact result, in a sentence or two (UTF-8)
    const char* method; // how the program is put to the test
    Scene (*scene)();   // the flow checked, to show in the view
    VerificationResult (*run)();
};

std::span<const VerificationCheck> verificationChecks();

} // namespace pfl::flow3d
