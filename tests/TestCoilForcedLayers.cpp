// ABT #2899: a user can FORCE how many layers a section is wound in (MAS section.numberLayers), through
// Coil::set_number_layers(n, sectionName). Every wind honours it: wind_by_sections writes it onto the section,
// a drawn rect (apply_custom_section_rects) keeps it, and wind_by_layers lays the section in exactly n layers.
// Alf's decisions (2026-12-04): when n layers do not fit the section, MKF resizes the section to hold them
// within its winding window, and refuses with COIL_FORCED_LAYERS_DO_NOT_FIT only when even the window cannot;
// a forced count works with real winding geometry on.
#include "constructive_models/Magnetic.h"
#include "support/Exceptions.h"
#include "support/Settings.h"
#include "support/Utils.h"
#include "TestingUtils.h"
#include "json.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <string>
#include <vector>

using json = nlohmann::json;
using MAS::CoilAlignment;
using MAS::WindingOrientation;
using OpenMagnetics::ErrorCode;

namespace {

const std::string kSection = "winding 0 section 0";
const double kTolerance = 1e-9;

size_t conduction_layers_of(OpenMagnetics::Coil& coil, const std::string& sectionName) {
    size_t count = 0;
    const auto boundList1 = coil.get_layers_description().value();   // bound: never range over a temporary
    for (const auto& layer : boundList1) {
        if (layer.get_type() == MAS::ElectricalType::CONDUCTION && layer.get_section() == sectionName) {
            count++;
        }
    }
    return count;
}

MAS::Section section_named(OpenMagnetics::Coil& coil, const std::string& sectionName) {
    const auto boundList2 = coil.get_sections_description().value();   // bound: never range over a temporary
    for (const auto& section : boundList2) {
        if (section.get_name() == sectionName) {
            return section;
        }
    }
    FAIL("no section named " << sectionName);
    throw std::runtime_error("unreachable");
}

// Every turn of the section inside the section's rect.
void check_turns_inside_section(OpenMagnetics::Coil& coil, const std::string& sectionName) {
    auto section = section_named(coil, sectionName);
    const double xLow = section.get_coordinates()[0] - section.get_dimensions()[0] / 2;
    const double xHigh = section.get_coordinates()[0] + section.get_dimensions()[0] / 2;
    const double yLow = section.get_coordinates()[1] - section.get_dimensions()[1] / 2;
    const double yHigh = section.get_coordinates()[1] + section.get_dimensions()[1] / 2;
    size_t turnsChecked = 0;
    const auto boundList3 = coil.get_turns_description().value();   // bound: never range over a temporary
    for (const auto& turn : boundList3) {
        if (turn.get_section() != sectionName) {
            continue;
        }
        turnsChecked++;
        const double halfWidth = turn.get_dimensions().value()[0] / 2;
        const double halfHeight = turn.get_dimensions().value()[1] / 2;
        INFO(turn.get_name() << " at " << turn.get_coordinates()[0] << ", " << turn.get_coordinates()[1]);
        CHECK(turn.get_coordinates()[0] - halfWidth >= xLow - kTolerance);
        CHECK(turn.get_coordinates()[0] + halfWidth <= xHigh + kTolerance);
        CHECK(turn.get_coordinates()[1] - halfHeight >= yLow - kTolerance);
        CHECK(turn.get_coordinates()[1] + halfHeight <= yHigh + kTolerance);
    }
    CHECK(turnsChecked > 0);
}

double wire_outer_height(OpenMagnetics::Coil& coil) {
    return coil.get_wires()[0].get_maximum_outer_height();
}

// The x a drawn rect of the given width takes when it sits against the window's inner (column) side.
double against_column(OpenMagnetics::Coil& coil, double width) {
    auto group = coil.get_groups_description().value()[0];
    return group.get_coordinates()[0] - group.get_dimensions()[0] / 2 + width / 2;
}

double winding_window_height(OpenMagnetics::Coil& coil) {
    auto group = coil.get_groups_description().value()[0];
    return group.get_dimensions()[1];
}

OpenMagnetics::Coil etd34_coil(int64_t turns) {
    return OpenMagneticsTesting::get_quick_coil({turns}, {1}, "ETD 34/17/11", 1, WindingOrientation::OVERLAPPING,
                                                WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                CoilAlignment::CENTERED);
}

}  // namespace

#define REQUIRE_APPLIED(coil)                              \
    do {                                                   \
        const bool applied = (coil).apply_custom_section_rects(); \
        INFO((coil).get_last_fit_failure());               \
        REQUIRE(applied);                                  \
    } while (false)

// A forced count the computed section holds: the wind lays exactly that many layers, and the generated section
// carries it as numberLayers. 28 turns of 0.475 mm wire fit one layer of the ETD 34 window, so the engine picks
// one layer by itself; forced to 2 it lays 14 + 14.
TEST_CASE("Test_Coil_Forced_Layers_That_Fit", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    {
        auto coil = etd34_coil(28);
        coil.set_number_layers(1, kSection);
        REQUIRE(coil.wind());
        CHECK(conduction_layers_of(coil, kSection) == 1);
        auto section = section_named(coil, kSection);
        REQUIRE(section.get_number_layers());
        CHECK(section.get_number_layers().value() == 1);
        CHECK(coil.are_turns_inside_winding_window());
    }
    {
        auto coil = etd34_coil(28);
        REQUIRE(coil.wind());
        REQUIRE(conduction_layers_of(coil, kSection) == 1);   // premise: left alone, one layer

        coil.set_number_layers(2, kSection);
        REQUIRE(coil.wind());
        CHECK(conduction_layers_of(coil, kSection) == 2);
        auto section = section_named(coil, kSection);
        REQUIRE(section.get_number_layers());
        CHECK(section.get_number_layers().value() == 2);
        const auto boundList4 = coil.get_layers_description().value();   // bound: never range over a temporary
        for (const auto& layer : boundList4) {
            if (layer.get_type() == MAS::ElectricalType::CONDUCTION && layer.get_section() == kSection) {
                CHECK(coil.get_turns_by_layer(layer.get_name()).size() == 14);
            }
        }
        CHECK(coil.are_turns_inside_winding_window());

        // Forgetting the forced count gives the engine's own choice back.
        coil.clear_number_layers(kSection);
        REQUIRE(coil.wind());
        CHECK(conduction_layers_of(coil, kSection) == 1);
    }
    settings.reset();
}

// Marina's case: a drawn rect too short for 28 turns in one layer. Left alone the engine regroups the turns into
// two layers; forced to one layer the rect grows along the leg to hold the 28 turns, and every turn is inside it.
TEST_CASE("Test_Coil_Forced_Layers_Resize_Drawn_Rect", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto coil = etd34_coil(28);
    REQUIRE(coil.wind());
    auto computed = section_named(coil, kSection);
    const double wireHeight = wire_outer_height(coil);

    // A rect 17 turns tall and 2.2 wires wide, at the top of the window.
    const std::vector<double> drawnDimensions = {2.2 * coil.get_wires()[0].get_maximum_outer_width(), 17.5 * wireHeight};
    const double windowTop = winding_window_height(coil) / 2;   // the group is centred on y = 0
    const std::vector<double> drawnCoordinates = {against_column(coil, drawnDimensions[0]), windowTop - drawnDimensions[1] / 2, 0};

    coil.preload_custom_section_rects({{kSection, {drawnCoordinates, drawnDimensions}}});
    REQUIRE_APPLIED(coil);
    REQUIRE(conduction_layers_of(coil, kSection) == 2);   // premise: the drawn rect regroups the turns

    coil.set_number_layers(1, kSection);
    REQUIRE_APPLIED(coil);
    CHECK(conduction_layers_of(coil, kSection) == 1);
    auto resized = section_named(coil, kSection);
    REQUIRE(resized.get_number_layers());
    CHECK(resized.get_number_layers().value() == 1);
    // Grown along the leg to exactly 28 turns; its width already held one layer and is kept.
    CHECK(std::abs(resized.get_dimensions()[1] - 28 * wireHeight) < 1e-9);
    CHECK(std::abs(resized.get_dimensions()[0] - drawnDimensions[0]) < 1e-12);
    // Moved down just enough to stay inside the window.
    CHECK(resized.get_coordinates()[1] + resized.get_dimensions()[1] / 2 <= windowTop + 1e-9);
    CHECK(std::abs(resized.get_coordinates()[0] - drawnCoordinates[0]) < 1e-12);
    check_turns_inside_section(coil, kSection);
    CHECK(coil.are_turns_inside_winding_window());
    settings.reset();
}

// A forced count even the whole window cannot hold is refused with its code, not regrouped: 60 turns of 0.475 mm
// wire in one layer are taller than the ETD 34 window.
TEST_CASE("Test_Coil_Forced_Layers_Do_Not_Fit_The_Window", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto coil = etd34_coil(60);
    REQUIRE(coil.wind());
    REQUIRE(60 * wire_outer_height(coil) > winding_window_height(coil));   // premise

    coil.set_number_layers(1, kSection);
    try {
        coil.wind();
        FAIL("a section forced to one layer taller than its window was wound");
    }
    catch (const OpenMagnetics::OpenMagneticsException& exception) {
        INFO(exception.what());
        CHECK(exception.code() == ErrorCode::COIL_FORCED_LAYERS_DO_NOT_FIT);
    }
    // Zero layers is not a count.
    try {
        coil.set_number_layers(0, kSection);
        FAIL("zero layers was accepted");
    }
    catch (const OpenMagnetics::OpenMagneticsException& exception) {
        CHECK(exception.code() == ErrorCode::INVALID_COIL_CONFIGURATION);
    }
    settings.reset();
}

// A full wind keeps the forced count, a rect edit after it keeps it, and the next full wind keeps it again.
TEST_CASE("Test_Coil_Forced_Layers_Survive_Wind_And_Rect_Edit", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto coil = etd34_coil(28);
    coil.set_number_layers(1, kSection);
    REQUIRE(coil.wind());
    REQUIRE(conduction_layers_of(coil, kSection) == 1);

    auto wound = section_named(coil, kSection);
    const double wireHeight = wire_outer_height(coil);
    const std::vector<double> drawnDimensions = {wound.get_dimensions()[0] * 2, 17.5 * wireHeight};
    const std::vector<double> drawnCoordinates = {wound.get_coordinates()[0] + wound.get_dimensions()[0] / 2, 0, 0};
    coil.preload_custom_section_rects({{kSection, {drawnCoordinates, drawnDimensions}}});
    REQUIRE_APPLIED(coil);
    CHECK(conduction_layers_of(coil, kSection) == 1);
    auto edited = section_named(coil, kSection);
    REQUIRE(edited.get_number_layers());
    CHECK(edited.get_number_layers().value() == 1);
    check_turns_inside_section(coil, kSection);

    coil.preload_custom_section_rects({});
    REQUIRE(coil.wind());
    CHECK(conduction_layers_of(coil, kSection) == 1);
    REQUIRE(section_named(coil, kSection).get_number_layers());
    CHECK(section_named(coil, kSection).get_number_layers().value() == 1);
    settings.reset();
}

// Real winding geometry on: the connection blocking runs on the forced section (Alf, 2026-12-04), and the
// section is laid in exactly its forced layers, every turn inside the window, no copper overlapping.
TEST_CASE("Test_Coil_Forced_Layers_Real_Winding", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto coil = etd34_coil(28);
    REQUIRE(coil.wind());
    REQUIRE(conduction_layers_of(coil, kSection) == 1);   // premise: left alone, one layer
    coil.set_number_layers(2, kSection);
    REQUIRE(coil.wind());

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagneticsTesting::get_quick_core("ETD 34/17/11", OpenMagneticsTesting::get_residual_gap()));
    magnetic.set_coil(coil);
    settings.set_coil_use_real_winding_geometry(true);
    magnetic = OpenMagnetics::magnetic_autocomplete(magnetic, json{});
    auto& realCoil = magnetic.get_mutable_coil();
    REQUIRE(realCoil.is_real_winding_blocking_applied());
    CHECK(conduction_layers_of(realCoil, kSection) == 2);
    REQUIRE(section_named(realCoil, kSection).get_number_layers());
    CHECK(section_named(realCoil, kSection).get_number_layers().value() == 2);
    CHECK(realCoil.are_turns_inside_winding_window());
    CHECK(realCoil.judge_copper_overlaps().empty());
    settings.reset();
}

// A toroid's ring holds what its circumference holds, so forcing fewer rings than the turns need is refused with
// the code (it used to return false with no reason).
TEST_CASE("Test_Coil_Forced_Layers_Toroid_Refused", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto coil = OpenMagneticsTesting::get_quick_coil({300}, {1}, "T 40/24/16", 1, WindingOrientation::OVERLAPPING,
                                                     WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                     CoilAlignment::CENTERED);
    REQUIRE(coil.wind());
    REQUIRE(conduction_layers_of(coil, kSection) >= 2);   // premise: the turns need more than one ring

    coil.set_number_layers(1, kSection);
    try {
        coil.wind();
        FAIL("a toroid section forced to fewer rings than its turns need was wound");
    }
    catch (const OpenMagnetics::OpenMagneticsException& exception) {
        INFO(exception.what());
        CHECK(exception.code() == ErrorCode::COIL_FORCED_LAYERS_DO_NOT_FIT);
    }
    settings.reset();
}

namespace {

std::vector<MAS::Section> conduction_sections(OpenMagnetics::Coil& coil) {
    std::vector<MAS::Section> found;
    const auto boundList5 = coil.get_sections_description().value();   // bound: never range over a temporary
    for (const auto& section : boundList5) {
        if (section.get_type() == MAS::ElectricalType::CONDUCTION) {
            found.push_back(section);
        }
    }
    return found;
}

OpenMagnetics::Coil t40_coil(int64_t turns) {
    return OpenMagneticsTesting::get_quick_coil({turns}, {1}, "T 40/24/16", 1, WindingOrientation::OVERLAPPING,
                                                WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                CoilAlignment::CENTERED);
}

}  // namespace

// Alf, 2026-12-05: a STORED design keeps the layer count its sections were forced to. A magnetic re-wound by
// magnetic_autocomplete comes back in the engine's own L layers; the same file with its section stating numberLayers
// L + 1 (no set_number_layers on the coil) comes back in L + 1 layers, with real winding off and on.
TEST_CASE("Test_Coil_Forced_Layers_Stored_Design", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto coil = etd34_coil(28);
    REQUIRE(coil.wind());

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagneticsTesting::get_quick_core("ETD 34/17/11", OpenMagneticsTesting::get_residual_gap()));
    magnetic.set_coil(coil);
    json stored;
    to_json(stored, magnetic);
    // Sections only: the layers and turns are the ones a re-wind builds again.
    stored["coil"].erase("layersDescription");
    stored["coil"].erase("turnsDescription");
    stored["coil"]["sectionsDescription"][0].erase("numberLayers");   // written as null when not forced

    auto unforced = OpenMagnetics::magnetic_autocomplete(OpenMagnetics::Magnetic(stored), json{});
    const size_t engineLayers = conduction_layers_of(unforced.get_mutable_coil(), kSection);
    REQUIRE(engineLayers >= 1);   // premise: the engine's own count, which the stored count below differs from

    stored["coil"]["sectionsDescription"][0]["numberLayers"] = engineLayers + 1;
    auto rewound = OpenMagnetics::magnetic_autocomplete(OpenMagnetics::Magnetic(stored), json{});
    CHECK(conduction_layers_of(rewound.get_mutable_coil(), kSection) == engineLayers + 1);
    REQUIRE(section_named(rewound.get_mutable_coil(), kSection).get_number_layers());
    CHECK(section_named(rewound.get_mutable_coil(), kSection).get_number_layers().value() == engineLayers + 1);
    // The stored count holds for that re-wind only: the coil does not keep it as a forced count of its own.
    CHECK(rewound.get_mutable_coil().get_forced_number_layers_per_section().empty());

    // Real winding on: the full re-wind of the stored sections keeps it too.
    settings.set_coil_use_real_winding_geometry(true);
    auto realRewound = OpenMagnetics::magnetic_autocomplete(OpenMagnetics::Magnetic(stored), json{});
    CHECK(conduction_layers_of(realRewound.get_mutable_coil(), kSection) == engineLayers + 1);
    CHECK(realRewound.get_mutable_coil().are_turns_inside_winding_window());
    settings.reset();
}

// Alf, 2026-12-05: a toroid section forced to MORE rings than its turns need is laid in that many rings, its depth
// grown to hold them, the turns shared evenly.
TEST_CASE("Test_Coil_Forced_Layers_Toroid_More_Rings", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto coil = t40_coil(20);
    REQUIRE(coil.wind());
    REQUIRE(conduction_layers_of(coil, kSection) == 1);   // premise: 20 turns take one ring
    const double oneRingDepth = section_named(coil, kSection).get_dimensions()[0];

    coil.set_number_layers(2, kSection);
    REQUIRE(coil.wind());
    CHECK(conduction_layers_of(coil, kSection) == 2);
    const auto boundList6 = coil.get_layers_description().value();   // bound: never range over a temporary
    for (const auto& layer : boundList6) {
        if (layer.get_type() == MAS::ElectricalType::CONDUCTION && layer.get_section() == kSection) {
            CHECK(coil.get_turns_by_layer(layer.get_name()).size() == 10);
        }
    }
    CHECK(section_named(coil, kSection).get_dimensions()[0] > oneRingDepth * 1.5);
    CHECK(coil.are_turns_inside_winding_window());
    settings.reset();
}

// Alf, 2026-12-05: a toroid section too narrow for its turns in the rings it is forced to grows its angle to hold
// them, within the window. Two windings wound side by side (CONTIGUOUS) share the bore; the first one's turns need
// two rings in its share, and forced to one ring its sector widens.
TEST_CASE("Test_Coil_Forced_Layers_Toroid_Grows_Angle", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto make = []() {
        return OpenMagneticsTesting::get_quick_coil({100, 10}, {1, 1}, "T 40/24/16", 1, WindingOrientation::CONTIGUOUS,
                                                    WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                    CoilAlignment::CENTERED);
    };
    auto coil = make();
    REQUIRE(coil.wind());
    REQUIRE(conduction_layers_of(coil, kSection) >= 2);   // premise: its share does not hold 100 turns in one ring
    const double shareAngle = section_named(coil, kSection).get_dimensions()[1];
    INFO("share " << shareAngle << " deg");
    REQUIRE(shareAngle < 300);

    auto forced = make();
    forced.set_number_layers(1, kSection);
    const bool wound = forced.wind();
    INFO(forced.get_last_fit_failure());
    CHECK(wound);
    REQUIRE(forced.get_layers_description());
    CHECK(conduction_layers_of(forced, kSection) == 1);
    auto grown = section_named(forced, kSection);
    INFO("grown " << grown.get_dimensions()[1] << " deg");
    CHECK(grown.get_dimensions()[1] > shareAngle);
    CHECK(grown.get_dimensions()[1] <= 360 + 1e-9);
    settings.reset();
}

// Alf, 2026-12-05: on a rect edit, a section grown for its forced layers that would run into another section is
// refused with its own code, and the coil is left as it was.
TEST_CASE("Test_Coil_Forced_Layers_Overlap_Refused", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto coil = OpenMagneticsTesting::get_quick_coil({14, 14}, {1, 1}, "ETD 34/17/11", 1, WindingOrientation::CONTIGUOUS,
                                                     WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                     CoilAlignment::CENTERED);
    REQUIRE(coil.wind());
    const std::string kSecondSection = conduction_sections(coil)[1].get_name();
    const double wireHeight = wire_outer_height(coil);
    const double wireWidth = coil.get_wires()[0].get_maximum_outer_width();
    const double windowTop = winding_window_height(coil) / 2;
    const double windowBottom = -windowTop;
    REQUIRE(winding_window_height(coil) > 23 * wireHeight);   // premise: room for 14 + 8 turns one above the other
    REQUIRE(wireWidth * 2 <= 2.2 * wireWidth);                 // premise: the drawn rects hold two layers
    const double x = against_column(coil, 2.2 * wireWidth);

    // The first section 8 turns tall at the top (its 14 turns in 2 layers when not forced); the second 8 turns
    // tall, right below it.
    const std::vector<double> firstDimensions = {2.2 * wireWidth, 8 * wireHeight};
    const std::vector<double> firstCoordinates = {x, windowTop - firstDimensions[1] / 2, 0};
    const std::vector<double> secondDimensions = {2.2 * wireWidth, 8 * wireHeight};
    const std::vector<double> touchingCoordinates = {x, windowTop - firstDimensions[1] - secondDimensions[1] / 2, 0};
    const std::vector<double> bottomCoordinates = {x, windowBottom + secondDimensions[1] / 2, 0};

    // Premise: with the second section at the bottom, the first grows to one layer of 14 turns freely.
    coil.preload_custom_section_rects({{kSection, {firstCoordinates, firstDimensions}},
                                       {kSecondSection, {bottomCoordinates, secondDimensions}}});
    coil.set_number_layers(1, kSection);
    REQUIRE_APPLIED(coil);
    REQUIRE(conduction_layers_of(coil, kSection) == 1);

    // The second section right below the first: the first cannot grow without running into it.
    coil.clear_number_layers();
    coil.preload_custom_section_rects({{kSection, {firstCoordinates, firstDimensions}},
                                       {kSecondSection, {touchingCoordinates, secondDimensions}}});
    REQUIRE_APPLIED(coil);
    const auto sectionsBefore = coil.get_sections_description().value();
    const auto turnsBefore = coil.get_turns_description().value();
    coil.set_number_layers(1, kSection);
    try {
        coil.apply_custom_section_rects();
        FAIL("a section grown into its neighbour was accepted");
    }
    catch (const OpenMagnetics::OpenMagneticsException& exception) {
        INFO(exception.what());
        CHECK(exception.code() == ErrorCode::COIL_FORCED_LAYERS_OVERLAP_SECTION);
    }
    // Nothing moved.
    const auto sectionsAfter = coil.get_sections_description().value();
    REQUIRE(sectionsAfter.size() == sectionsBefore.size());
    for (size_t index = 0; index < sectionsAfter.size(); ++index) {
        CHECK(sectionsAfter[index].get_coordinates() == sectionsBefore[index].get_coordinates());
        CHECK(sectionsAfter[index].get_dimensions() == sectionsBefore[index].get_dimensions());
    }
    CHECK(coil.get_turns_description().value().size() == turnsBefore.size());
    settings.reset();
}

namespace {

OpenMagnetics::Coil etd34_three_windings() {
    return OpenMagneticsTesting::get_quick_coil({10, 10, 10}, {1, 1, 1}, "ETD 34/17/11", 1, WindingOrientation::OVERLAPPING,
                                                WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                CoilAlignment::CENTERED);
}

// No two conduction sections of the coil overlap: their rects (radial x angular for a toroid) are disjoint.
void check_sections_do_not_overlap(OpenMagnetics::Coil& coil) {
    const auto sections = conduction_sections(coil);
    REQUIRE(sections.size() >= 2);
    for (size_t first = 0; first < sections.size(); ++first) {
        for (size_t second = first + 1; second < sections.size(); ++second) {
            const bool polar = sections[first].get_coordinate_system() &&
                               sections[first].get_coordinate_system().value() == MAS::CoordinateSystem::POLAR;
            bool apart = false;
            for (size_t axis = 0; axis < 2; ++axis) {
                double distance = std::abs(sections[first].get_coordinates()[axis] - sections[second].get_coordinates()[axis]);
                if (polar && axis == 1) {
                    distance = std::fmod(distance, 360.0);
                    distance = std::min(distance, 360.0 - distance);
                }
                const double reach = (sections[first].get_dimensions()[axis] + sections[second].get_dimensions()[axis]) / 2;
                if (distance >= reach - 1e-9 * std::max(1.0, reach)) {
                    apart = true;
                }
            }
            INFO(sections[first].get_name() << " and " << sections[second].get_name());
            CHECK(apart);
        }
    }
}

}  // namespace

// Alf, 2026-12-05: on a full wind, forced sections that grow take their room from the UNFORCED sections. Three
// windings side by side across the ETD 34 window; the first two are forced to one layer more than their share holds.
// They get the width their layers need, the third (unforced) one is narrowed, and nothing overlaps or leaves the
// window.
// What this test does NOT guard (Alf, 2026-12-06, ABT #2899): it shows the full-wind result is correct, but not that
// the rectangular sharing (share_rectangular_window_with_forced_sections) ran. With that sharing switched off it
// passes identically, because in an OVERLAPPING group an unforced section's width is spare room (its layer count comes
// from the height) and the wind's compaction ends at the same geometry. The design is kept as it is by Alf's choice.
TEST_CASE("Test_Coil_Forced_Layers_Full_Wind_Take_Room_From_Unforced", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto coil = etd34_three_windings();
    REQUIRE(coil.wind());
    REQUIRE(conduction_sections(coil).size() == 3);   // premise: one section per winding
    const double wireWidth = coil.get_wires()[0].get_maximum_outer_width();
    const double windowWidth = coil.get_groups_description().value()[0].get_dimensions()[0];
    // The wind shares the window's width between the three equal windings: at most a third each.
    const double evenShare = windowWidth / 3;
    const size_t forcedLayers = size_t(std::floor(evenShare / wireWidth + 1e-9)) + 1;   // one more than a third holds
    INFO("window " << windowWidth * 1e3 << " mm, wire " << wireWidth * 1e3 << " mm, forced to " << forcedLayers << " layers");
    // Premises: the two forced sections need more than their shares, and leave the third room for one layer.
    REQUIRE(forcedLayers * wireWidth > evenShare);
    REQUIRE(2 * forcedLayers * wireWidth + wireWidth < windowWidth);
    REQUIRE(forcedLayers <= 10);

    const auto names = conduction_sections(coil);
    const std::string first = names[0].get_name();
    const std::string second = names[1].get_name();
    const std::string third = names[2].get_name();
    coil.set_number_layers(forcedLayers, first);
    coil.set_number_layers(forcedLayers, second);
    const bool wound = coil.wind();
    INFO(coil.get_last_fit_failure());
    REQUIRE(wound);
    CHECK(conduction_layers_of(coil, first) == forcedLayers);
    CHECK(conduction_layers_of(coil, second) == forcedLayers);
    CHECK(section_named(coil, first).get_number_layers().value() == forcedLayers);
    CHECK(section_named(coil, second).get_number_layers().value() == forcedLayers);
    // The unforced section has what the forced ones leave, no more.
    CHECK(section_named(coil, third).get_dimensions()[0] <= windowWidth - 2 * forcedLayers * wireWidth + 1e-9);
    CHECK(conduction_layers_of(coil, third) >= 1);
    check_sections_do_not_overlap(coil);
    double stacked = 0;
    const auto boundSections1 = coil.get_sections_description().value();   // bound: never range over a temporary
    for (const auto& section : boundSections1) {
        stacked += section.get_dimensions()[0];
    }
    CHECK(stacked <= windowWidth * (1 + 1e-9));
    for (const auto& name : {first, second, third}) {
        check_turns_inside_section(coil, name);
    }
    CHECK(coil.are_turns_inside_winding_window());
    CHECK(coil.are_sections_and_layers_fitting());
    settings.reset();
}

// Alf, 2026-12-05: when the forced sections alone need more than the window, the full wind refuses with
// COIL_FORCED_LAYERS_DO_NOT_FIT, even though each of them on its own would fit the window.
TEST_CASE("Test_Coil_Forced_Layers_Full_Wind_Forced_Sections_Exceed_The_Window", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto coil = etd34_three_windings();
    REQUIRE(coil.wind());
    const auto sections = conduction_sections(coil);
    REQUIRE(sections.size() == 3);
    const double wireWidth = coil.get_wires()[0].get_maximum_outer_width();
    const double windowWidth = coil.get_groups_description().value()[0].get_dimensions()[0];
    const size_t forcedLayers = size_t(std::ceil(0.55 * windowWidth / wireWidth));
    INFO("forced to " << forcedLayers << " layers of " << wireWidth * 1e3 << " mm, window " << windowWidth * 1e3 << " mm");
    REQUIRE(2 * forcedLayers * wireWidth > windowWidth);   // premise: together they exceed the window...
    REQUIRE(forcedLayers * wireWidth <= windowWidth);      // ...each on its own fits it
    REQUIRE(forcedLayers <= 10);

    coil.set_number_layers(forcedLayers, sections[0].get_name());
    coil.set_number_layers(forcedLayers, sections[1].get_name());
    try {
        coil.wind();
        FAIL("forced sections that together exceed the window were wound");
    }
    catch (const OpenMagnetics::OpenMagneticsException& exception) {
        INFO(exception.what());
        CHECK(exception.code() == ErrorCode::COIL_FORCED_LAYERS_DO_NOT_FIT);
    }
    settings.reset();
}

// Alf, 2026-12-05: a toroid whose two equal windings sit side by side (CONTIGUOUS): the section forced to one ring,
// which its half of the bore cannot hold, takes the angle its ring needs from the unforced one, and the two sectors
// do not overlap.
TEST_CASE("Test_Coil_Forced_Layers_Toroid_Contiguous_Takes_Angle_From_Unforced", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto make = []() {
        return OpenMagneticsTesting::get_quick_coil({100, 100}, {1, 1}, "T 40/24/16", 1, WindingOrientation::CONTIGUOUS,
                                                    WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                    CoilAlignment::CENTERED);
    };
    auto coil = make();
    REQUIRE(coil.wind());
    REQUIRE(conduction_layers_of(coil, kSection) >= 2);   // premise: its half of the bore does not hold 100 turns in one ring
    const auto shares = conduction_sections(coil);
    REQUIRE(shares.size() == 2);
    const double secondShare = 180;   // the two equal windings share the bore: at most half each

    auto forced = make();
    forced.set_number_layers(1, kSection);
    const bool wound = forced.wind();
    INFO(forced.get_last_fit_failure());
    REQUIRE(wound);
    CHECK(conduction_layers_of(forced, kSection) == 1);
    const auto sections = conduction_sections(forced);
    REQUIRE(sections.size() == 2);
    INFO("first " << sections[0].get_dimensions()[1] << " deg, second " << sections[1].get_dimensions()[1] << " deg");
    CHECK(sections[0].get_dimensions()[1] > shares[0].get_dimensions()[1]);
    CHECK(sections[1].get_dimensions()[1] < secondShare);
    CHECK(conduction_layers_of(forced, sections[1].get_name()) >= 1);
    check_sections_do_not_overlap(forced);
    CHECK(forced.are_turns_inside_winding_window());
    settings.reset();
}

// Alf, 2026-12-05: a toroid whose windings are stacked radially (OVERLAPPING): the section forced to more rings
// than its turns need is as deep as those rings, and the section below it starts deeper instead of overlapping it.
TEST_CASE("Test_Coil_Forced_Layers_Toroid_Overlapping_Pushes_The_Next_Section", "[constructive-model][coil][abt-2899]") {
    settings.reset();
    auto make = []() {
        return OpenMagneticsTesting::get_quick_coil({20, 20}, {1, 1}, "T 40/24/16", 1, WindingOrientation::OVERLAPPING,
                                                    WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                    CoilAlignment::CENTERED);
    };
    auto coil = make();
    REQUIRE(coil.wind());
    REQUIRE(conduction_layers_of(coil, kSection) == 1);   // premise: 20 turns take one ring

    auto forced = make();
    forced.set_number_layers(2, kSection);
    const bool wound = forced.wind();
    INFO(forced.get_last_fit_failure());
    REQUIRE(wound);
    CHECK(conduction_layers_of(forced, kSection) == 2);
    const auto sections = conduction_sections(forced);
    REQUIRE(sections.size() == 2);
    INFO(sections[0].get_name() << " " << sections[0].get_coordinates()[0] << " +- " << sections[0].get_dimensions()[0] / 2 << ", "
         << sections[1].get_name() << " " << sections[1].get_coordinates()[0] << " +- " << sections[1].get_dimensions()[0] / 2);
    check_sections_do_not_overlap(forced);
    CHECK(forced.are_turns_inside_winding_window());
    settings.reset();
}
