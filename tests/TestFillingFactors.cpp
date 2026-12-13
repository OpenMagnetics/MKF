// ABT #245: areaFillingFactor must be the area fraction and nothing else.
//
// It used to be max(largest per-layer factor, wound area / available area), so a coil
// with one section that could not hold its turns reported 43264% "area fill" for a
// winding whose real areal fill was 2.35%, and the builder printed that as a percentage
// next to a "winding does not fit" banner. The overfill is now reported separately as
// maxLayerFillingFactor and the verdict as windingFits.
#include "constructive_models/Coil.h"
#include "constructive_models/Magnetic.h"
#include "support/Utils.h"
#include "json.hpp"
#include "Fixtures.h"
#include "TestingUtils.h"
#include <source_location>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <fstream>

using json = nlohmann::json;
using namespace MAS;
using namespace OpenMagnetics;

namespace {
// ABT #1596: copied from WebFrontend/tests/fixtures so the smoke test runs in any checkout
// instead of skipping wherever a developer's sibling repo is absent.
const auto kCorruptToroidFixture = OpenMagneticsTesting::get_test_data_path(
    std::source_location::current(), "toroidal_stale_pin_corrupt_t402416.json");
}

TEST_CASE("Test_Filling_Factors_Area_Fraction_Is_Not_An_Overfill_Ratio", "[coil][filling-factor][smoke-test]") {
    settings.reset();
    std::ifstream file(kCorruptToroidFixture);
    REQUIRE(file.good());
    json masJson = json::parse(file);
    json magneticJson = masJson.contains("magnetic") ? masJson["magnetic"] : masJson;

    // As loaded: T 40/24/16 x4 stacks, 21x2 + 21x2, with a corrupted wind whose
    // secondary section spans 0.0048 deg and cannot hold its turns.
    OpenMagnetics::Magnetic corrupted(magneticJson);
    auto corruptedFactors = corrupted.get_mutable_coil().calculate_filling_factor();

    // The verdict is preserved...
    CHECK_FALSE(corruptedFactors.windingFits);
    CHECK(corruptedFactors.maxLayerFillingFactor > 1);
    // ...but the area fraction is an area fraction: this winding is a few percent of
    // the 452 mm2 bore, not several thousand.
    CHECK(corruptedFactors.areaFillingFactor > 0);
    CHECK(corruptedFactors.areaFillingFactor < 1);

    // A clean re-wind of the same magnetic fits and reports single-digit percentages.
    json cleanJson = magneticJson;
    cleanJson["coil"].erase("turnsDescription");
    cleanJson["coil"].erase("layersDescription");
    cleanJson["coil"].erase("sectionsDescription");
    cleanJson["coil"].erase("groupsDescription");
    OpenMagnetics::Magnetic clean(cleanJson);
    auto cleanCoil = clean.get_mutable_coil();
    cleanCoil.wind();
    auto cleanFactors = cleanCoil.calculate_filling_factor();

    CHECK(cleanFactors.windingFits);
    CHECK(cleanFactors.maxLayerFillingFactor <= 1);
    CHECK_THAT(cleanFactors.areaFillingFactor, Catch::Matchers::WithinAbs(0.0235, 0.005));
    CHECK(cleanFactors.contiguousFillingFactor > 0);
    CHECK(cleanFactors.overlappingFillingFactor > 0);
}

// A bobbin may legitimately carry no winding-window `area`: MAS marks it optional on
// windingWindowElement, which requires only width+height (rectangular) or
// angle+radialHeight (round). calculate_filling_factor used to read it as
// `windingWindows[0].get_area().value()`, so such a bobbin threw std::bad_optional_access
// — and because the WASM binding returned a bare what(), the browser JSON.parse'd the
// message and showed
//     SyntaxError: Unexpected token 'b', "bad_optional_access" is not valid JSON
// which names neither the bobbin nor the field.
//
// The fixture is the exact coil the MagneticBuilder sent for WE 744025006, a drumRing
// inductor whose catalogue MAS carries a processedDescription-only bobbin (no
// functionalDescription, so process_bobbin cannot fill the area in either — that is a
// legal bobbin, not a broken one). Its window is 0.3 mm x 2.08 mm with area and shape null.
TEST_CASE("Test_Filling_Factors_Bobbin_Without_Winding_Window_Area", "[coil][filling-factor]") {
    settings.reset();
    json coilJson = OpenMagneticsTesting::fixtures::get_json("coil-drumring-bobbin-without-winding-window-area");

    // Precondition: this is only a regression test while the fixture really omits the area.
    REQUIRE(coilJson["bobbin"]["processedDescription"]["windingWindows"][0]["area"].is_null());

    OpenMagnetics::Coil coil(coilJson, false);
    OpenMagnetics::Coil::FillingFactorsOutput factors;
    REQUIRE_NOTHROW(factors = coil.calculate_filling_factor());

    // The area is derived from the window's own dimensions with the same formula
    // create_quick_bobbin writes: 0.0003 m x 0.00208 m = 6.24e-7 m2. A wrong denominator
    // would still not throw, so pin the value rather than just the absence of a throw.
    const double expectedAvailableArea = 0.0002999999999999999 * 0.0020800000000000003;
    CHECK(factors.areaFillingFactor > 0);
    CHECK(factors.areaFillingFactor < 1);

    // Same coil, area stated explicitly: the derivation must agree with what MKF would
    // have written itself, so both paths give the same answer.
    json statedJson = coilJson;
    statedJson["bobbin"]["processedDescription"]["windingWindows"][0]["area"] = expectedAvailableArea;
    OpenMagnetics::Coil stated(statedJson, false);
    auto statedFactors = stated.calculate_filling_factor();
    CHECK_THAT(factors.areaFillingFactor,
               Catch::Matchers::WithinRel(statedFactors.areaFillingFactor, 1e-12));
}

// A drum's winding must end up ON the former, through the path a user actually travels.
//
// Alf's report was visual: on WE 74402500030, a drumRing whose 0.3 mm window carries one
// 0.191 mm layer, the turns rendered floating in the middle of the window with equal 0.053 mm
// gaps either side, when the drum post's surface is at 0.650 mm. A coil does not levitate off
// the bobbin it is wound on.
//
// The cause was in magnetic_autocomplete (ABT #998): the sections orientation was chosen from
// the CORE TYPE, so every non-two-piece core — drums, rods, molded, and the whole
// piece-and-plate family — was told to wind as a flat spiral. CONTIGUOUS means the turns
// advance RADIALLY, so MKF then took the section's radial position from the turns alignment
// (Coil.cpp:12817) and a CENTERED alignment put the copper mid-window. Every step after the
// orientation was behaving correctly, which is why compaction looked guilty for a while: it
// faithfully shrink-wrapped a section that was already in the wrong place.
//
// This asserts the END-TO-END property rather than any single step, because the intermediate
// contracts are exactly what was misunderstood: MKF is entitled to centre a genuine spiral,
// and a test saying otherwise would pin a contract MKF does not have. Feeding a catalogue
// magnetic that states NO orientation is the point — it exercises the choice the engine makes,
// which is where the defect lived.
TEST_CASE("Test_Drum_Winding_Sits_On_The_Former", "[coil][winding]") {
    settings.reset();
    json magneticJson = OpenMagneticsTesting::fixtures::get_json("magnetic-drumring-74402500030");

    // Precondition: the fixture must NOT state an orientation, or this tests the caller's
    // configuration instead of the engine's choice — and explicit configuration wins.
    REQUIRE(magneticJson["coil"]["bobbin"]["processedDescription"]["windingWindows"][0]
                .contains("sectionsOrientation") == false);

    // Through magnetic_autocomplete, NOT a bare coil.wind(): the orientation is chosen there,
    // so a test that winds the coil directly bypasses the defect entirely. Confirmed by
    // negative control — winding directly passes even with ABT #998 reverted, which is exactly
    // the "green either way" test that proves nothing.
    OpenMagnetics::Magnetic magnetic = OpenMagnetics::magnetic_autocomplete(
        OpenMagnetics::Magnetic(magneticJson));
    auto coil = magnetic.get_mutable_coil();
    REQUIRE(coil.get_turns_description());

    // By VALUE: get_turns_description() returns by value, so a reference bound through it
    // dangles at the end of the full expression (ABT #964, ABT #988).
    auto turns = coil.get_turns_description().value();
    double innermost = std::numeric_limits<double>::max();
    for (const auto& turn : turns) {
        innermost = std::min(innermost, turn.get_coordinates()[0] - turn.get_dimensions().value()[0] / 2);
    }

    // The drum post's surface: bobbin columnWidth, which for a zero-thickness former is the
    // core column half-width. The wire lies on it.
    const double formerSurface = 0.00065;
    CHECK_THAT(innermost, Catch::Matchers::WithinAbs(formerSurface, 1e-6));
}

// A spread section is laid out to the full window height, so its height equals the window's
// up to float representation: 0.0078000000000000005 / 0.0078 = 1.0000000000000002. A strict
// `<= 1` reported that as an overfill and the builder showed "Winding does not fit this core"
// for a coil with 5.8 mm of copper in a 7.8 mm window (user report 2026-10-09, WE 7443634700:
// PQ 20/13.7, 15 turns of 2.4 x 0.35 mm flat wire, no bobbin). The fixture is the coil the
// builder computed, loaded as-is (no re-wind).
TEST_CASE("Test_Filling_Factors_Full_Height_Spread_Section_Fits", "[coil][filling-factor]") {
    settings.reset();
    std::ifstream file(OpenMagneticsTesting::get_test_data_path(
        std::source_location::current(), "pq2013_spread_flat_wire_full_window_height.json"));
    REQUIRE(file.good());
    json masJson = json::parse(file);
    OpenMagnetics::Magnetic magnetic(masJson["magnetic"]);
    auto factors = magnetic.get_mutable_coil().calculate_filling_factor();

    // The stacking dimension is full to the last bit, which is the case under test...
    CHECK(factors.contiguousFillingFactor > 1);
    CHECK_THAT(factors.contiguousFillingFactor, Catch::Matchers::WithinRel(1.0, 1e-12));
    // ...and the copper is nowhere near the window's limits.
    CHECK(factors.maxLayerFillingFactor < 0.8);
    CHECK(factors.areaFillingFactor < 0.5);
    CHECK(factors.windingFits);
}

// ABT #3596: sections that share out the whole window must fit it, whatever the window's last nanometre is. Each
// section's height is rounded to the nearest nm, so they can stack up to half a nm per section past the window; the
// verdict allowed 0.01 nm and said "does not fit" next to a fill of 100 %.
TEST_CASE("Test_Filling_Factors_Sections_Sharing_The_Whole_Window_Fit", "[coil][filling-factor]") {
    settings.reset();
    size_t numberPastTheWindow = 0;
    for (uint8_t interleavingLevel : {uint8_t(1), uint8_t(2)}) {
        for (int nanometres = 0; nanometres < 8; ++nanometres) {
            double windowHeight = 0.01 + nanometres * 1e-9;
            auto coil = OpenMagneticsTesting::get_quick_coil({4, 4}, {1, 1}, windowHeight, 0.003, {0.01, 0, 0}, interleavingLevel,
                                                             WindingOrientation::CONTIGUOUS, WindingOrientation::OVERLAPPING,
                                                             CoilAlignment::SPREAD, CoilAlignment::CENTERED);
            INFO("interleaving " << int(interleavingLevel) << ", window height " << windowHeight * 1e9 << " nm");
            REQUIRE(coil.get_sections_description());
            auto factors = coil.calculate_filling_factor();
            INFO("past the window by " << (factors.contiguousFillingFactor - 1) * windowHeight * 1e9 << " nm");
            CHECK_THAT(factors.contiguousFillingFactor, Catch::Matchers::WithinAbs(1.0, 1e-6));
            CHECK(factors.windingFits);
            if (factors.contiguousFillingFactor > 1 + 1e-8) {
                ++numberPastTheWindow;
            }

            // One section a tenth of a micrometre too tall is a real overfill, and still refused.
            auto sections = coil.get_sections_description().value();
            sections[0].set_dimensions({sections[0].get_dimensions()[0], sections[0].get_dimensions()[1] + 1e-7});
            coil.set_sections_description(sections);
            CHECK_FALSE(coil.calculate_filling_factor().windingFits);
        }
    }
    // Some of these windows must round up, or the test does not reach the case.
    CHECK(numberPastTheWindow > 0);
}
