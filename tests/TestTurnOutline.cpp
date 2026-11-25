#include "support/TurnOutline.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>

using namespace OpenMagnetics;
using Catch::Matchers::WithinAbs;

// ABT #2522: signed_gap is the true surface-to-surface distance of two turn outlines when they are apart (the copper
// overlap judge's penetration_depth only says that they are), and minus the penetration depth when they overlap.
TEST_CASE("Turn outline signed gap: distance when apart, minus the penetration depth when overlapping", "[support][turn-outline][abt-2522]") {
    // Two circles of radius 1 mm, centres 3 mm apart: 1 mm gap; 1.5 mm apart: 0.5 mm overlap.
    CHECK_THAT(signed_gap(circle_outline(0, 0, 1e-3), circle_outline(3e-3, 0, 1e-3)), WithinAbs(1e-3, 1e-15));
    CHECK_THAT(signed_gap(circle_outline(0, 0, 1e-3), circle_outline(1.5e-3, 0, 1e-3)), WithinAbs(-0.5e-3, 1e-15));

    // Foil layers 1.625 mm wide at a 1.625 mm pitch touch (gap 0); at a 2 mm pitch they are 0.375 mm apart.
    auto layer = [](double x) { return rectangle_outline(x, 0, 1.625e-3, 9.7e-3, 0); };
    CHECK_THAT(signed_gap(layer(0), layer(1.625e-3)), WithinAbs(0, 1e-15));
    CHECK_THAT(signed_gap(layer(0), layer(2e-3)), WithinAbs(0.375e-3, 1e-15));
    CHECK_THAT(signed_gap(layer(0), layer(1e-3)), WithinAbs(-0.625e-3, 1e-15));

    // Diagonal separation: corner to corner of two unit squares offset by (2, 2) is sqrt(2).
    CHECK_THAT(signed_gap(rectangle_outline(0, 0, 1, 1, 0), rectangle_outline(2, 2, 1, 1, 0)), WithinAbs(std::sqrt(2.0), 1e-12));
    // A square turned 45 degrees: its corner reaches sqrt(2)/2 along x; a circle of radius 0.5 at x = 2 is
    // 2 - 0.5 - sqrt(2)/2 away.
    CHECK_THAT(signed_gap(rectangle_outline(0, 0, 1, 1, 45), circle_outline(2, 0, 0.5)), WithinAbs(1.5 - std::sqrt(2.0) / 2, 1e-12));
    // A circle facing a square's side, 0.25 apart.
    CHECK_THAT(signed_gap(rectangle_outline(0, 0, 1, 1, 0), circle_outline(1.25, 0, 0.5)), WithinAbs(0.25, 1e-12));
}
