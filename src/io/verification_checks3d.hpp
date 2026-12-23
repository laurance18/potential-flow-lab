// verification_checks3d.hpp: the list of checks that Verify → Physics checks shows in the 3D mode: those of
// core3d/verification.hpp, then the one that needs the file code: save a scene, reopen it and compare.
#pragma once

#include "core3d/verification.hpp"

#include <span>

namespace pfl::flow3d {

std::span<const VerificationCheck> allVerificationChecks();

} // namespace pfl::flow3d
