// KH<->MKF integration test — exercises the KirchhoffBridge across EVERY Kirchhoff topology.
//
// When MKF's converter_models were deleted, their per-topology tests went with them (the converter physics
// is now SPICE-gated inside Kirchhoff). What MKF must still guarantee is that the INTEGRATION works: for
// every topology, KH designs the converter and MKF gets a well-formed magnetic Inputs to feed the adviser.
// That is this test — one case per topology, driving the two bridge entry points:
//     design_converter_tas(topology, spec)  -> the assembled TAS
//     design_requirements_from_tas(tas)      -> the adviser's OpenMagnetics::Inputs
// plus a simulate_tas() smoke on a couple of them (proves the ngspice-via-KH path MKF now relies on).
//
// It needs no core/material DB (it stops at the magnetic Inputs), so it is fast.

#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <string>
#include <vector>

#include "converter_models/KirchhoffBridge.h"   // design_converter_tas / design_requirements_from_tas / simulate_tas
#include "processors/Inputs.h"
#include "advisers/MagneticAdviser.h"           // get_advised_magnetic — the end-to-end target
#include "support/Utils.h"                       // clear_databases

using json = nlohmann::json;
using namespace OpenMagnetics;

namespace {

// A DC converter design spec (the same shape KH's own requirement fixtures use).
json dc_spec(double vin, double vout, double power, double fsw) {
    json s;
    s["designRequirements"]["efficiency"] = 1.0;
    s["designRequirements"]["inputVoltage"] = {{"minimum", vin * 0.9}, {"nominal", vin}, {"maximum", vin * 1.1}};
    s["designRequirements"]["switchingFrequency"]["nominal"] = fsw;
    s["designRequirements"]["outputs"] = json::array({ {{"name", "out"}, {"voltage", {{"nominal", vout}}}} });
    s["operatingPoints"] = json::array({ {{"inputVoltage", vin}, {"outputs", json::array({{{"power", power}}})}} });
    return s;
}

// A dual-output DC spec (isolated_buck / isolated_buck_boost: primary buck rail + isolated secondary).
json dual_output_spec(double vin, double vpri, double ppri, double vsec, double psec, double fsw) {
    json s;
    s["designRequirements"]["efficiency"] = 1.0;
    s["designRequirements"]["inputVoltage"] = {{"minimum", vin * 0.9}, {"nominal", vin}, {"maximum", vin * 1.1}};
    s["designRequirements"]["switchingFrequency"]["nominal"] = fsw;
    s["designRequirements"]["outputs"] = json::array({
        {{"name", "pri"}, {"voltage", {{"nominal", vpri}}}},
        {{"name", "sec"}, {"voltage", {{"nominal", vsec}}}}});
    s["operatingPoints"] = json::array({ {{"inputVoltage", vin},
        {"outputs", json::array({ {{"power", ppri}}, {{"power", psec}} })}} });
    return s;
}

// An AC-input PFC spec (single- or three-phase).
json ac_spec(const std::string& inputType, double vrms, double vout, double power, double fline, double fsw) {
    json s;
    s["designRequirements"]["efficiency"] = 1.0;
    s["designRequirements"]["inputType"] = inputType;
    s["designRequirements"]["inputVoltage"]["nominal"] = vrms;
    s["designRequirements"]["lineFrequency"]["nominal"] = fline;
    s["designRequirements"]["switchingFrequency"]["nominal"] = fsw;
    s["designRequirements"]["outputs"] = json::array({ {{"name", "out"}, {"voltage", {{"nominal", vout}}}} });
    s["operatingPoints"] = json::array({ {{"inputVoltage", vrms}, {"outputs", json::array({{{"power", power}}})}} });
    return s;
}

struct Case { std::string topology; json spec; };

// One representative operating point per topology (KH's own requirement fixtures).
std::vector<Case> all_topologies() {
    return {
        {"buck",                 dc_spec(12,   5,   2,    500e3)},
        {"boost",                dc_spec(5,    9,   2,    400e3)},
        {"flyback",              dc_spec(24,   6,   0.2,  250e3)},
        {"forward",              dc_spec(48,   5,   10,   200e3)},
        {"two_switch_forward",   dc_spec(48,   12,  8,    250e3)},
        {"acf",                  dc_spec(48,   3.3, 30,   250e3)},   // active-clamp forward
        {"push_pull",            dc_spec(5,    3.3, 0.35, 410e3)},
        {"sepic",                dc_spec(5,    12,  0.5,  600e3)},
        {"cuk",                  dc_spec(25,   25,  1,    100e3)},
        {"zeta",                 dc_spec(12,   5,   1,    600e3)},
        {"fsbb",                 dc_spec(24,   12,  8,    350e3)},
        {"isolated_buck",        dual_output_spec(24, 12, 1.0, 5,  0.5, 350e3)},
        {"isolated_buck_boost",  dual_output_spec(12, 5,  0.5, 12, 0.5, 250e3)},
        {"weinberg",             dc_spec(50,   150, 10,   50e3)},
        {"psfb",                 dc_spec(400,  12,  50,   100e3)},
        {"pshb",                 dc_spec(400,  12,  50,   100e3)},
        {"ahb",                  dc_spec(100,  5,   20,   200e3)},
        {"dab",                  dc_spec(800,  500, 20,   100e3)},
        {"llc",                  dc_spec(400,  12,  10,   100e3)},
        {"cllc",                 dc_spec(400,  48,  10,   200e3)},
        {"clllc",                dc_spec(400,  48,  20,   100e3)},
        {"src",                  dc_spec(400,  48,  10,   110e3)},
        {"pfc",                  ac_spec("acSinglePhase", 230, 400, 100, 50, 20e3)},
        {"vienna",               ac_spec("acThreePhase",  230, 800, 300, 50, 40e3)},
    };
}

// Assert the bridge produced a well-formed magnetic Inputs the adviser can consume.
void check_inputs(const OpenMagnetics::Inputs& inputs, const std::string& topology) {
    INFO("topology: " << topology);
    const auto& ops = inputs.get_operating_points();
    REQUIRE_FALSE(ops.empty());
    const auto& excs = ops.at(0).get_excitations_per_winding();
    REQUIRE_FALSE(excs.empty());
    // the main winding must carry a processed current (what the loss/coil filters key off)
    REQUIRE(excs.at(0).get_current().has_value());
    REQUIRE(excs.at(0).get_current()->get_processed().has_value());
}

}  // namespace

TEST_CASE("Kirchhoff bridge designs every topology into an adviser-ready Inputs", "[kirchhoff][bridge][integration]" "[smoke-test]") {
    for (const auto& c : all_topologies()) {
        DYNAMIC_SECTION("topology = " << c.topology) {
            json tas = design_converter_tas(c.topology, c.spec);          // KH designs the converter
            REQUIRE(tas.contains("topology"));
            REQUIRE(tas.at("topology").contains("stages"));

            OpenMagnetics::Inputs inputs = design_requirements_from_tas(tas);            // MKF gets the magnetic Inputs
            check_inputs(inputs, c.topology);
        }
    }
}

TEST_CASE("Kirchhoff bridge -> MagneticAdviser: converter to advised magnetic (end to end)",
          "[kirchhoff][bridge][adviser][slow]") {
    // Restores the full converter->advised-magnetic path the deleted TestMagneticAdviser exercised: KH
    // designs the converter, MKF extracts the magnetic Inputs, and the MagneticAdviser designs a real
    // magnetic against the catalog. Slow (searches cores), so a representative pair (one non-isolated
    // inductor, one isolated transformer).
    const std::vector<Case> cases = {
        {"buck",    dc_spec(24, 12, 60, 100000)},
        {"flyback", dc_spec(48, 12, 30, 100000)},
    };
    for (const auto& c : cases) {
        DYNAMIC_SECTION("advise " << c.topology) {
            clear_databases();
            json tas = design_converter_tas(c.topology, c.spec);
            OpenMagnetics::Inputs inputs = design_requirements_from_tas(tas);
            inputs.process();   // fill waveforms/harmonics the adviser's filters need (the legacy flow did this)

            OpenMagnetics::MagneticAdviser adviser;
            auto results = adviser.get_advised_magnetic(inputs, 1);
            INFO("topology: " << c.topology);
            REQUIRE_FALSE(results.empty());          // a real magnetic was designed for the KH converter
            CHECK(results.at(0).second > 0.0);       // it has a positive score
        }
    }
}

TEST_CASE("Kirchhoff bridge simulates through KH's ngspice", "[kirchhoff][bridge][ngspice][heavy]") {
    // The ngspice-via-KH path MKF now relies on (its own ngspice was removed). Smoke a couple of topologies.
    for (const std::string topo : {"buck", "llc"}) {
        DYNAMIC_SECTION("simulate " << topo) {
            json tas = design_converter_tas(topo, topo == "buck" ? dc_spec(12, 5, 2, 500e3)
                                                                 : dc_spec(400, 12, 10, 100e3));
            json result = simulate_tas(tas, json{{"origin", "REQUIREMENTS"}});
            // success=false is acceptable ONLY if KH was built without libngspice; here it is built with it.
            INFO("simulate result: " << result.dump());
            REQUIRE(result.contains("success"));
            CHECK(result.at("success").get<bool>());
            if (result.at("success").get<bool>())
                CHECK(result.at("points").get<size_t>() > 1000);
        }
    }
}

// ABT #2733: Kirchhoff returns a refusal as "Exception: " + {"error":{"code","codeNumber","message","data"}}. The
// bridge put that raw envelope into its exception text; it now throws ConverterDesignRefusedException with
// Kirchhoff's sentence as the message and its code, number and data as fields. Asserts the codes, not the text.
TEST_CASE("Kirchhoff bridge: a coded refusal arrives as ConverterDesignRefusedException with Kirchhoff's code",
          "[kirchhoff][bridge][abt-2733]" "[smoke-test]") {
    // Single-switch forward, 1:1 demag winding (reset limit D <= 1/2), Np/Ns pinned for D = 0.55 at 36 V.
    const double vinMin = 36.0, vo = 12.0, vd = 0.7;
    const double n = 0.55 * vinMin / (vo + vd);
    json s;
    s["designRequirements"]["inputVoltage"] = {{"minimum", vinMin}, {"maximum", 72.0}};
    s["designRequirements"]["switchingFrequency"]["nominal"] = 200e3;
    s["designRequirements"]["efficiency"] = 0.92;
    s["designRequirements"]["outputs"] = json::array({{{"name", "out"}, {"voltage", {{"nominal", vo}}}, {"regulation", "voltage"}}});
    s["designRequirements"]["turnsRatios"] = json::array({json{{"nominal", 1.0}}, json{{"nominal", n}}});
    s["designRequirements"]["magnetizingInductance"]["nominal"] = 200e-6;
    s["operatingPoints"] = json::array({{{"name", "op"}, {"inputVoltage", vinMin}, {"ambientTemperature", 25.0},
                                         {"outputs", json::array({{{"name", "out"}, {"power", vo * 3.0}}})}}});
    s["config"]["diodeVoltageDrop"] = vd;

    bool thrown = false;
    try {
        design_converter_tas("forward", s);
    }
    catch (const ConverterDesignRefusedException& e) {
        thrown = true;
        CHECK(e.code() == ErrorCode::CONVERTER_DESIGN_REFUSED);
        CHECK(e.kirchhoff_code() == "FORWARD_DUTY_ABOVE_RESET_LIMIT");
        CHECK(e.kirchhoff_code_number() > 0);
        const json data = json::parse(e.kirchhoff_data());
        CHECK(data.at("required").get<double>() > data.at("limit").get<double>());
        CHECK(data.at("maximumTurnsRatio").get<double>() < n);
        const std::string text = e.what();
        CHECK(text.find("{\"error\"") == std::string::npos);
        CHECK(text.find("codeNumber") == std::string::npos);
    }
    CHECK(thrown);
}
