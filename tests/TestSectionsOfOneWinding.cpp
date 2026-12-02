// ABT #2740: one winding split into several sections (sector / sectionalized winding), the interleaving
// pattern repeating winding 0, e.g. {0, 0, 0}. A user asked for it on toroids to cut self-capacitance and the
// voltage between neighbouring turns; it applies to toroids (sectors round the ring) and to bobbins (sections
// along the window). It goes through the same section code as multi-winding interleaving: get_ordered_sections
// counts every occurrence of an index in the pattern as one section of that winding.
#include "constructive_models/Magnetic.h"
#include "support/Settings.h"
#include "support/Utils.h"
#include "TestingUtils.h"
#include "json.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <vector>

using json = nlohmann::json;
using MAS::CoilAlignment;
using MAS::WindingOrientation;

namespace {

// Turns of the winding each conduction section carries, from its parallelsProportion, in wound order.
std::vector<double> turns_per_section(OpenMagnetics::Coil& coil) {
    std::vector<double> turns;
    for (auto& section : coil.get_sections_description_conduction()) {
        REQUIRE(section.get_partial_windings().size() == 1);
        auto partialWinding = section.get_partial_windings()[0];
        auto numberTurns = coil.get_winding_by_name(partialWinding.get_winding()).get_number_turns();
        double sectionTurns = 0;
        for (auto proportion : partialWinding.get_parallels_proportion()) {
            sectionTurns += proportion * double(numberTurns);
        }
        turns.push_back(sectionTurns);
    }
    return turns;
}

// Turns each conduction section holds in the wound turns description, in wound order (lead endings not counted).
// Under real winding these are what the winder laid, crossing stations included.
std::vector<size_t> wound_turns_per_section(OpenMagnetics::Coil& coil) {
    std::map<std::string, size_t> perSection;
    const auto turns = coil.get_turns_description().value();
    for (auto& turn : turns) {
        if (turn.get_name().find("_ending") != std::string::npos) {
            continue;
        }
        perSection[turn.get_section().value()]++;
    }
    std::vector<size_t> result;
    for (auto& section : coil.get_sections_description_conduction()) {
        result.push_back(perSection[section.get_name()]);
    }
    return result;
}

// The sections are in series in order: every turn of section k comes before every turn of section k + 1.
void check_sections_in_series_in_order(OpenMagnetics::Coil& coil) {
    auto sections = coil.get_sections_description_conduction();
    std::map<std::string, size_t> sectionOrder;
    for (size_t k = 0; k < sections.size(); ++k) {
        sectionOrder[sections[k].get_name()] = k;
    }
    std::vector<int64_t> lowest(sections.size(), std::numeric_limits<int64_t>::max());
    std::vector<int64_t> highest(sections.size(), std::numeric_limits<int64_t>::lowest());
    auto turns = coil.get_turns_description().value();
    for (auto& turn : turns) {
        const auto& name = turn.get_name();
        const auto at = name.rfind(" turn ");
        REQUIRE(at != std::string::npos);
        auto index = name.substr(at + 6);
        const auto suffix = index.find("_ending");
        if (suffix != std::string::npos) {
            index = index.substr(0, suffix);
        }
        const auto k = sectionOrder.at(turn.get_section().value());
        lowest[k] = std::min<int64_t>(lowest[k], std::stoll(index));
        highest[k] = std::max<int64_t>(highest[k], std::stoll(index));
    }
    for (size_t k = 1; k < sections.size(); ++k) {
        INFO("section " << k - 1 << " ends at turn " << highest[k - 1] << ", section " << k << " starts at turn " << lowest[k]);
        CHECK(highest[k - 1] < lowest[k]);
    }
}

OpenMagnetics::Magnetic real_winding_of(const std::string& shape, OpenMagnetics::Coil coil) {
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagneticsTesting::get_quick_core(
        shape, shape.rfind("T ", 0) == 0 ? json::array() : OpenMagneticsTesting::get_residual_gap()));
    magnetic.set_coil(coil);
    settings.set_coil_use_real_winding_geometry(true);
    return OpenMagnetics::magnetic_autocomplete(magnetic, json{});
}

}  // namespace

// Toroid, contiguous sections: three sectors of one 31-turn winding round the ring.
TEST_CASE("Test_Coil_Sections_Of_One_Winding_Toroid", "[constructive-model][coil][abt2740]") {
    settings.reset();
    // The pattern the web sends ({0, 0, 0} once) and the form magnetic_autocomplete derives from stored
    // sections ({0} three times) are the same split.
    for (auto [pattern, repetitions] : {std::pair{std::vector<size_t>{0, 0, 0}, size_t(1)},
                                        std::pair{std::vector<size_t>{0}, size_t(3)}}) {
        INFO("pattern size " << pattern.size() << " x " << repetitions);
        auto coil = OpenMagneticsTesting::get_quick_coil({31}, {1}, "T 40/24/16", 1, WindingOrientation::CONTIGUOUS,
                                                         WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                         CoilAlignment::CENTERED);
        REQUIRE(coil.wind(pattern, repetitions));

        auto turns = turns_per_section(coil);
        REQUIRE(turns.size() == 3);
        // 31 = 11 + 10 + 10: the remainder goes to the first section.
        CHECK(std::abs(turns[0] - 11) < 1e-9);
        CHECK(std::abs(turns[1] - 10) < 1e-9);
        CHECK(std::abs(turns[2] - 10) < 1e-9);
        // Three sectors, one after the other round the ring.
        auto sections = coil.get_sections_description_conduction();
        CHECK(sections[0].get_coordinates()[1] < sections[1].get_coordinates()[1]);
        CHECK(sections[1].get_coordinates()[1] < sections[2].get_coordinates()[1]);
        CHECK(coil.are_turns_inside_winding_window());
        check_sections_in_series_in_order(coil);
    }

    auto coil = OpenMagneticsTesting::get_quick_coil({31}, {1}, "T 40/24/16", 1, WindingOrientation::CONTIGUOUS,
                                                     WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                     CoilAlignment::CENTERED);
    REQUIRE(coil.wind({0, 0, 0}, 1));
    auto magnetic = real_winding_of("T 40/24/16", coil);
    auto& realCoil = magnetic.get_mutable_coil();
    REQUIRE(realCoil.is_real_winding_blocking_applied());
    auto turns = turns_per_section(realCoil);
    REQUIRE(turns.size() == 3);
    CHECK(std::abs(turns[0] - 11) < 1e-9);
    CHECK(std::abs(turns[1] - 10) < 1e-9);
    CHECK(std::abs(turns[2] - 10) < 1e-9);
    CHECK(realCoil.are_turns_inside_winding_window());
    CHECK(realCoil.judge_copper_overlaps().empty());
    check_sections_in_series_in_order(realCoil);
    settings.reset();
}

// Bobbin, contiguous sections: three sections of one 31-turn winding along an ETD window.
TEST_CASE("Test_Coil_Sections_Of_One_Winding_Bobbin", "[constructive-model][coil][abt2740]") {
    settings.reset();
    auto coil = OpenMagneticsTesting::get_quick_coil({31}, {1}, "ETD 34/17/11", 1, WindingOrientation::CONTIGUOUS,
                                                     WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                     CoilAlignment::CENTERED);
    REQUIRE(coil.wind({0, 0, 0}, 1));

    auto turns = turns_per_section(coil);
    REQUIRE(turns.size() == 3);
    CHECK(std::abs(turns[0] - 11) < 1e-9);
    CHECK(std::abs(turns[1] - 10) < 1e-9);
    CHECK(std::abs(turns[2] - 10) < 1e-9);
    // Three sections stacked along the window height, in wound order from the top.
    auto sections = coil.get_sections_description_conduction();
    CHECK(sections[0].get_coordinates()[1] > sections[1].get_coordinates()[1]);
    CHECK(sections[1].get_coordinates()[1] > sections[2].get_coordinates()[1]);
    CHECK(coil.are_turns_inside_winding_window());
    check_sections_in_series_in_order(coil);

    // Real winding keeps three sections, every turn, and the even split (Alf, 2026-12-02: "even split for
    // all coils"). Before, the blocking re-split (Coil::redistribute_section_turns_for_blocking) filled the
    // interior sections' layers and the outermost took the rest: 10/9/14 wound turns, the last section on
    // two layers.
    auto magnetic = real_winding_of("ETD 34/17/11", coil);
    auto& realCoil = magnetic.get_mutable_coil();
    REQUIRE(realCoil.is_real_winding_blocking_applied());
    auto realTurns = turns_per_section(realCoil);
    REQUIRE(realTurns.size() == 3);
    CHECK(std::abs(realTurns[0] + realTurns[1] + realTurns[2] - 31) < 1e-9);
    CHECK(wound_turns_per_section(realCoil) == std::vector<size_t>{11, 10, 10});
    CHECK(realCoil.are_turns_inside_winding_window());
    CHECK(realCoil.judge_copper_overlaps().empty());
    check_sections_in_series_in_order(realCoil);
    settings.reset();
}

// Bobbin, overlapping layers: three sections of one 31-turn winding on ETD 34. One layer of the ETD window holds
// more than a third of the turns, so filling whole layers gave 29/1/1 under real winding; the sections stay
// even instead (ABT #2740).
TEST_CASE("Test_Coil_Sections_Of_One_Winding_Bobbin_Overlapping_Even", "[constructive-model][coil][abt2740]") {
    settings.reset();
    auto coil = OpenMagneticsTesting::get_quick_coil({31}, {1}, "ETD 34/17/11", 1, WindingOrientation::OVERLAPPING,
                                                     WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                     CoilAlignment::CENTERED);
    REQUIRE(coil.wind({0, 0, 0}, 1));
    auto magnetic = real_winding_of("ETD 34/17/11", coil);
    auto& realCoil = magnetic.get_mutable_coil();
    REQUIRE(realCoil.is_real_winding_blocking_applied());
    CHECK(wound_turns_per_section(realCoil) == std::vector<size_t>{11, 10, 10});
    CHECK(realCoil.are_turns_inside_winding_window());
    CHECK(realCoil.judge_copper_overlaps().empty());
    check_sections_in_series_in_order(realCoil);
    settings.reset();
}

// The same rule holds for windings interleaved with others, with no special case for one winding: two 31-turn
// windings interleaved [0, 1, 0, 1] on ETD 34 wind 16/15 per winding in both orientations (before: 13/18
// contiguous, 30/1 overlapping).
TEST_CASE("Test_Coil_Sections_Interleaved_Two_Windings_Even", "[constructive-model][coil][abt2740]") {
    for (auto orientation : {WindingOrientation::CONTIGUOUS, WindingOrientation::OVERLAPPING}) {
        INFO((orientation == WindingOrientation::CONTIGUOUS ? "contiguous" : "overlapping"));
        settings.reset();
        auto coil = OpenMagneticsTesting::get_quick_coil({31, 31}, {1, 1}, "ETD 34/17/11", 1, orientation,
                                                         WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                         CoilAlignment::CENTERED);
        REQUIRE(coil.wind({0, 1, 0, 1}, 1));
        auto magnetic = real_winding_of("ETD 34/17/11", coil);
        auto& realCoil = magnetic.get_mutable_coil();
        REQUIRE(realCoil.is_real_winding_blocking_applied());
        CHECK(wound_turns_per_section(realCoil) == std::vector<size_t>{16, 16, 15, 15});
        CHECK(realCoil.are_turns_inside_winding_window());
        CHECK(realCoil.judge_copper_overlaps().empty());
    }
    settings.reset();
}
