// The checks behind Verify → Physics checks in the 3D mode must all pass, or the app would show a failure.
#include "io/verification_checks3d.hpp"

#include <doctest/doctest.h>

#include <cmath>
#include <set>
#include <string>

using namespace pfl::flow3d;

TEST_CASE("3D: every physics check in the Verify window passes") {
    for (const VerificationCheck& check : allVerificationChecks()) {
        const pfl::VerificationResult result = check.run();
        INFO(check.group << " / " << check.title << ": error " << result.error << ", tolerance " << result.tolerance << ", " << result.samples << " samples. " << result.note);
        CHECK(result.passed);
        CHECK(std::isfinite(result.error));
        CHECK(result.error <= result.tolerance);
        CHECK(result.samples > 0);
        CHECK_FALSE(result.comparisons.empty());
        CHECK_FALSE(result.errorLabel.empty());
    }
}

TEST_CASE("3D physics checks: unique titles, and every one shows a valid scene") {
    std::set<std::string> titles;
    for (const VerificationCheck& check : allVerificationChecks()) {
        INFO(check.title);
        CHECK(titles.insert(check.title).second);
        const Scene scene = check.scene();
        CHECK_FALSE(scene.elements.empty());
        for (const SceneElement& element : scene.elements) CHECK_FALSE(elementError(element).has_value());
        for (const DyeRake& rake : scene.rakes) CHECK_FALSE(dyeRakeError(rake).has_value());
    }
}
