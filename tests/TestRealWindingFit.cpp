// Real-winding fit: what MKF says about a design must hold once it is drawn for real (ABT #2893, #3665, #2896; Alf, 2026-12-13:
// "all the shapes that don't fit the winding in the core, redo them and make sure they fit first, before trying to mesh").
//
// Fixtures, approved by Alf on 2026-12-15 (widget), each a design MKF's own adviser made for the MVB++ adviser sweep, unchanged:
// - realwinding_fit_pm_round_ride.json: PM 62/49 transformer, round wire. The Secondary's turns ride over the Primary's return
//   and run into the core's legs (1.18 mm deep). MKF called it fitting: it did not know the legs of a PM core.
// - realwinding_fit_hs_litz_ride.json: HS 30/19 transformer, litz. The same by 0.09 mm, against the walls of an HS core.
// - realwinding_fit_p_round_slot.json: P 59/36 inductor, round wire, advised with real winding before the fix: its two leads
//   are 9.98 mm wide side by side and the pot core's wire slot is 8 mm.
// - realwinding_fit_er_litz_layers.json: ER 49/27/17 inductor, litz 2.11245 mm, two layers in contact. Its second layer was
//   rounded 0.52 nm into the first, and the drawing refused it.
// - realwinding_fit_spec_inductor.json: the inductor requirements of the sweep (its "inputs"), for the two adviser tests.
// - realwinding_fit_e25_litz_centre_tap.json (ABT #3667): E 25/13/11, Primary 28 x 5, secondaries 2 x 1 of litz 840x0.045
//   wound together, as the Magnetic Adviser returned it on the LLC design of ABT #3536 (its magnetic, unchanged).
#include "advisers/MagneticAdviser.h"
#include "constructive_models/Coil.h"
#include "constructive_models/Magnetic.h"
#include "processors/Inputs.h"
#include "processors/ResultsAnalyzer.h"
#include "support/RideOverCoreRefusal.h"
#include "support/Settings.h"
#include "support/Utils.h"
#include "TestingUtils.h"

#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <cmath>
#include <magic_enum.hpp>
#include <fstream>
#include <map>
#include <source_location>

namespace real_winding_fit_suite {

using namespace MAS;
using namespace OpenMagnetics;

namespace {

json load_fixture(const std::string& name) {
    std::ifstream file(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), name));
    REQUIRE(file.good());
    return json::parse(file);
}

struct RealWindingScope {
    RealWindingScope() {
        Settings::GetInstance().reset();
        Settings::GetInstance().set_coil_use_real_winding_geometry(true);
    }
    ~RealWindingScope() { Settings::GetInstance().reset(); }
};

}  // namespace

TEST_CASE("Real winding: turns that ride over a return into the legs of a PM or HS core do not fit, and are reported",
          "[constructive-model][coil][real-winding-fit][abt2893]") {
    // ABT #4076: the HS coil meets the core only where the whole face half is displaced (RideShape::HALF_TURN).
    for (const auto& [file, shape] : {std::pair<std::string, RideShape>{"realwinding_fit_pm_round_ride.json", RideShape::LOCAL_BUMP},
                                      {"realwinding_fit_hs_litz_ride.json", RideShape::HALF_TURN}}) {
        CAPTURE(file);
        RealWindingScope realWinding;
        Settings::GetInstance().set_coil_ride_shape(shape);
        const auto fixture = load_fixture(file);
        auto magnetic = magnetic_autocomplete(OpenMagnetics::Magnetic(fixture.at("magnetic")));
        REQUIRE(magnetic.get_mutable_coil().is_real_winding_blocking_applied());
        const auto judgement = judge_ride_over_core(magnetic.get_mutable_coil());
        CAPTURE(judgement.reason);
        CHECK(judgement.verdict == RideOverCoreVerdict::MEETS_CORE);
        const auto findings = ResultsAnalyzer::analyze_ride_over_core(magnetic);
        REQUIRE(findings.size() == 1);
        CHECK(findings.front().code == ResultFindingCode::TURN_RIDE_MEETS_CORE);
        CHECK(real_winding_refusal(magnetic).has_value());
    }
}

TEST_CASE("Real winding: an HS coil whose turns bulge only at the returns fits its core, its leads at their turns' own heights",
          "[constructive-model][coil][real-winding-fit][ride-outline][abt4076]") {
    RealWindingScope realWinding;
    REQUIRE(Settings::GetInstance().get_coil_ride_shape() == RideShape::LOCAL_BUMP);
    auto magnetic = magnetic_autocomplete(OpenMagnetics::Magnetic(load_fixture("realwinding_fit_hs_litz_ride.json").at("magnetic")));
    auto& coil = magnetic.get_mutable_coil();
    REQUIRE(coil.is_real_winding_blocking_applied());
    CHECK(judge_ride_over_core(coil).verdict != RideOverCoreVerdict::MEETS_CORE);
    CHECK(ResultsAnalyzer::analyze_ride_over_core(magnetic).empty());
    CHECK(!real_winding_refusal(magnetic).has_value());

    // Every lead of a lifted layer stands where its turn's even climb round the finished outline has it: the outline is one for
    // the whole layer, level under all its leads, so the parallels stay a wire apart all the way round.
    const auto layout = coil.get_connection_layout();
    const auto turns = coil.get_turns_description().value();
    size_t judged = 0;
    for (const auto& route : layout.routes) {
        const bool entrance = route.kind == ConnectionKind::TERMINAL_ENTRANCE;
        if ((!entrance && route.kind != ConnectionKind::TERMINAL_EXIT) || !route.exitSlot || route.rowEndX || route.waypoints.size() != 2 ||
            route.waypoints[0][1] != route.waypoints[1][1] || !layout.rideOutlines.count(route.side)) {
            continue;
        }
        const double radius = (entrance ? route.waypoints.back() : route.waypoints.front())[0];
        const auto& outline = layout.rideOutlines.at(route.side).at(radius);
        if (!outline.lifted()) {
            continue;
        }
        const auto attach = std::find_if(turns.begin(), turns.end(), [&](const auto& turn) {
            return turn.get_name() == (entrance ? route.toTurn : route.fromTurn); });
        REQUIRE(attach != turns.end());
        const auto same = [&](const auto& turn) { return turn.get_winding() == attach->get_winding() && turn.get_parallel() == attach->get_parallel(); };
        double advance = 0;
        if (entrance) {
            const auto next = std::find_if(attach + 1, turns.end(), same);
            REQUIRE(next != turns.end());
            advance = next->get_coordinates()[1] - attach->get_coordinates()[1];
        }
        else {
            const auto previous = std::find_if(std::make_reverse_iterator(attach), turns.rend(), same);
            REQUIRE(previous != turns.rend());
            advance = attach->get_coordinates()[1] - previous->get_coordinates()[1];
        }
        const double share = (outline.at_x(route.exitSlot.value()).along - outline.crossing()) / outline.length();
        CAPTURE(route.winding, route.parallel, entrance);
        CHECK(std::abs(route.waypoints.front()[1] - (attach->get_coordinates()[1] - advance * share)) < 2e-9);
        ++judged;
    }
    CHECK(judged >= 2);
}

TEST_CASE("Real winding: a pot core's design is wound for the adviser's check with the wire slot it leaves through",
          "[constructive-model][coil][real-winding-fit][abt3665]") {
    RealWindingScope realWinding;
    const auto fixture = load_fixture("realwinding_fit_p_round_slot.json");
    // The stored design, wound again as the adviser's check winds it (real_winding_refusal).
    OpenMagnetics::Magnetic magnetic(fixture.at("magnetic"));
    REQUIRE(wind_magnetic_coil_as_described(magnetic));
    size_t tooWide = 0;
    const auto layout = magnetic.get_mutable_coil().get_connection_layout();
    for (const auto& route : layout.routes) {
        for (const auto& finding : route.findings) {
            tooWide += finding.kind == LeadFindingKind::LEADS_WIDER_THAN_CORE_SLOT;
        }
    }
    CHECK(tooWide > 0);
    CHECK(real_winding_refusal(OpenMagnetics::Magnetic(fixture.at("magnetic"))).has_value());
}

TEST_CASE("Real winding: a layer of wire is never rounded into the layer beneath it",
          "[constructive-model][coil][real-winding-fit][abt2896]") {
    RealWindingScope realWinding;
    const auto fixture = load_fixture("realwinding_fit_er_litz_layers.json");
    auto magnetic = magnetic_autocomplete(OpenMagnetics::Magnetic(fixture.at("magnetic")));
    auto& coil = magnetic.get_mutable_coil();
    const double width = coil.get_wires().at(0).get_maximum_outer_width();
    std::map<std::string, double> layerRadius;
    const auto turns = coil.get_turns_description().value();   // bound: never range over a temporary
    for (const auto& turn : turns) {
        layerRadius[turn.get_layer().value()] = turn.get_coordinates()[0];
    }
    REQUIRE(layerRadius.size() == 2);
    const double step = std::abs(layerRadius.rbegin()->second - layerRadius.begin()->second);
    CAPTURE(step, width);
    CHECK(step >= width);   // exact: the layers touch, they never interpenetrate
    CHECK(step - width < 1e-9);   // and the step is the wire, rounded up to the next nm at most
}

TEST_CASE("Real winding: the adviser keeps a core whose coil fits in the wire type asked for, and does not drop it over the stand-in coil",
          "[advisers][real-winding-fit][abt3665]") {
    const auto spec = load_fixture("realwinding_fit_spec_inductor.json");
    // DS: the coil stage's trial coil tried round wire only and dropped the core. HS: the stand-in coil's 37 strands stood 0.342 mm
    // tall in one steep turn and fitted by their 0.334 mm thickness, so it ran 2.9 um into the flange and every HS core was dropped.
    for (const auto& [family, expected] : std::vector<std::pair<std::string, CoreShapeFamily>>{{"DS", CoreShapeFamily::DS}, {"HS", CoreShapeFamily::HS}}) {
        CAPTURE(family);
        RealWindingScope realWinding;
        OpenMagnetics::Inputs inputs(spec.at("inputs"));
        MagneticAdviser adviser;
        adviser.set_application(MagneticApplication::POWER);
        adviser.set_core_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
        AdviserConstraints constraints;
        constraints.shapeFamily.allowed = {family};
        constraints.wireType.allowed = {"RECTANGULAR"};
        auto results = adviser.get_advised_magnetic(inputs, size_t(1), nullptr, constraints);
        REQUIRE(results.size() == 1);
        auto& advised = results.front().first.get_mutable_magnetic();
        CHECK(advised.get_mutable_core().get_shape_family() == expected);
        CHECK(advised.get_mutable_coil().get_wire_type(0) == WireType::RECTANGULAR);
    }
}

TEST_CASE("Real winding: compacting a coil after its wind leaves the layout the wind compacted and finished as it is",
          "[constructive-model][coil][real-winding-fit][abt-3667]") {
    // ABT #3667: the coil adviser compacts the coil it wound with its leads planned (delimit_and_compact) and hands that coil
    // over; real_winding_refusal and every consumer wind it again from its stored form. The wind's last pass
    // (fund_terminal_bends_against_sibling_wraps) widens the litz bundles so the secondaries' leads clear their sibling's
    // copper; the compaction after the wind laid the turns again by its own rules (align_blocked_layer_turns) without that
    // pass, undoing it: 102 turns moved by up to 0.34 um and two LANES_DO_NOT_FIT findings of 0.22 um appeared on the coil
    // in memory, none on the stored form wound again.
    RealWindingScope realWinding;
    const auto fixture = load_fixture("realwinding_fit_e25_litz_centre_tap.json");
    // The stored form wound again, as real_winding_refusal winds it.
    json coilJson = fixture.at("magnetic").at("coil");
    coilJson.erase("layersDescription");
    OpenMagnetics::Magnetic magnetic(fixture.at("magnetic"));
    magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
    REQUIRE(wind_magnetic_coil_as_described(magnetic));
    auto& coil = magnetic.get_mutable_coil();
    auto leadFindings = [&]() {
        std::vector<std::string> witnesses;
        for (const auto& route : coil.get_connection_layout().routes) {
            for (const auto& finding : route.findings) {
                witnesses.push_back(std::string(magic_enum::enum_name(finding.kind)) + ": " + finding.witness);
            }
        }
        return witnesses;
    };
    const auto woundFindings = leadFindings();
    for (const auto& witness : woundFindings) {
        UNSCOPED_INFO(witness);
    }
    REQUIRE(woundFindings.empty());   // the premise: the stored form, wound again, fits
    const auto woundTurns = coil.get_turns_description().value();

    // What the coil adviser does to the coil before it hands it over.
    coil.delimit_and_compact();

    const auto compactedFindings = leadFindings();
    for (const auto& witness : compactedFindings) {
        UNSCOPED_INFO(witness);
    }
    CHECK(compactedFindings.empty());
    const auto compactedTurns = coil.get_turns_description().value();
    REQUIRE(compactedTurns.size() == woundTurns.size());
    double largestMove = 0;
    std::string movedTurn;
    for (size_t turnIndex = 0; turnIndex < woundTurns.size(); ++turnIndex) {
        const auto& before = woundTurns[turnIndex].get_coordinates();
        const auto& after = compactedTurns[turnIndex].get_coordinates();
        const double move = std::hypot(after[0] - before[0], after[1] - before[1]);
        if (move > largestMove) {
            largestMove = move;
            movedTurn = woundTurns[turnIndex].get_name();
        }
    }
    CAPTURE(movedTurn, largestMove);
    CHECK(largestMove < 1e-9);   // the wind had compacted it already: compacting again lays every turn where it was
    CHECK_FALSE(real_winding_refusal(magnetic).has_value());
}

TEST_CASE("Real winding: returns that reach too far round the column make the coil unfit, with the reason as an enum",
          "[constructive-model][coil][real-winding-fit][abt4204][smoke-test]") {
    // ETD 29/16/10, 4 turns x 6 parallels of round 2.00 mm (made up for this test, approved by Alf on 2026-12-27). The six returns lie
    // side by side further round the column than a turn can ride over. It was a std::runtime_error out of Coil::wind(), which the
    // advisers do not take for a candidate that does not fit: one such candidate ended their whole run.
    const RealWindingScope scope;
    for (const auto shape : {RideShape::LOCAL_BUMP, RideShape::HALF_TURN}) {
        INFO("ride shape " << magic_enum::enum_name(shape));
        Settings::GetInstance().set_coil_ride_shape(shape);
        const auto core = OpenMagneticsTesting::get_quick_core("ETD 29/16/10", json::array(), 1, "Dummy");
        json bobbinJson;
        to_json(bobbinJson, OpenMagnetics::Bobbin::create_quick_bobbin(core, false));
        json coilJson;
        coilJson["bobbin"] = bobbinJson;
        coilJson["functionalDescription"] = json::array({{{"name", "winding 0"}, {"numberTurns", 4}, {"numberParallels", 6},
                                                          {"isolationSide", "primary"}, {"wire", "Round 2.00 - Grade 1"}}});
        OpenMagnetics::Coil coil(coilJson, false);
        bool fits = true;
        REQUIRE_NOTHROW(fits = coil.wind());
        CHECK_FALSE(fits);
        REQUIRE(coil.get_winding_refusal_reason());
        CHECK(coil.get_winding_refusal_reason().value() == WindingRefusalReason::RETURN_TOO_FAR_ROUND);
        CHECK_FALSE(coil.get_last_fit_failure().empty());
        CHECK_FALSE(coil.get_turns_description());   // nothing of an earlier pass is left to be read as this coil's
    }
}

}  // namespace real_winding_fit_suite
