// ngspice inductor export against MKF's own models (ABT #2522).
//
// The exported subcircuit must reproduce what MKF computes for the same magnetic, or the export throws:
//  - the saturating magnetizing inductance follows MKF's DC-bias model
//    (Sweeper::sweep_magnetizing_inductance_over_dc_bias), not a generic L0/(1+(I/Isat)^2) law;
//  - the winding AC-resistance ladder is fitted to MKF's resistance sweep and emitted;
//  - the core-loss network is fitted as the PARALLEL resistance that dissipates MKF's core loss and is
//    emitted in parallel with Lmag.
// The fixture is a Kool Mu 60 powder toroid, a single-winding choke whose permeability rolls off with bias.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <optional>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include "processors/CircuitSimulatorInterface.h"
#include "processors/CircuitSimulatorExporterHelpers.h"
#include "processors/Sweeper.h"
#include "physical_models/StrayCapacitance.h"
#include "physical_models/Impedance.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/WindingLosses.h"
#include "support/Exceptions.h"
#include "support/Settings.h"
#include "TestingUtils.h"

// Kirchhoff's in-process libngspice runner, compiled into the test binary by
// tests/KirchhoffNgspiceRunnerShim.cpp.
#include "NgspiceRunner.hpp"

using namespace OpenMagnetics;

namespace {

const double temperature = 25.0;

OpenMagnetics::Magnetic make_powder_choke() {
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("T 40/24/16", json::array(), {30}, 1, "Kool Mµ 60");
    auto coil = magnetic.get_coil();
    coil.wind();
    magnetic.set_coil(coil);
    return magnetic;
}

class SaturationSetting {
  public:
    explicit SaturationSetting(bool value) : _previous(settings.get_circuit_simulator_include_saturation()) {
        settings.set_circuit_simulator_include_saturation(value);
    }
    ~SaturationSetting() { settings.set_circuit_simulator_include_saturation(_previous); }
  private:
    bool _previous;
};

std::string export_ngspice(const OpenMagnetics::Magnetic& magnetic) {
    SaturationSetting saturation(true);
    return CircuitSimulatorExporterNgspiceModel().export_magnetic_as_subcircuit(magnetic, defaults.measurementFrequency, temperature);
}

// The (flux linkage, current) pairs of the emitted "I='pwl(V(Lmag_flux_1), l0,i0 ,l1,i1 ...)'" source.
std::vector<std::pair<double, double>> parse_pwl_pairs(const std::string& subcircuit) {
    auto start = subcircuit.find("pwl(V(Lmag_flux_1)");
    REQUIRE(start != std::string::npos);
    auto end = subcircuit.find(")'", start);
    REQUIRE(end != std::string::npos);
    std::string body = subcircuit.substr(start + std::string("pwl(V(Lmag_flux_1)").size(), end - start);
    std::string clean;
    for (size_t i = 0; i < body.size(); ++i) {
        if (body[i] == '\n') {
            if (i + 1 < body.size() && body[i + 1] == '+') {
                ++i;
            }
            clean += ' ';
            continue;
        }
        clean += body[i];
    }
    std::vector<double> values;
    std::stringstream stream(clean);
    std::string token;
    while (std::getline(stream, token, ',')) {
        if (token.find_first_not_of(" ") == std::string::npos) {
            continue;
        }
        values.push_back(std::stod(token));
    }
    REQUIRE(values.size() % 2 == 0);
    std::vector<std::pair<double, double>> pairs;
    for (size_t i = 0; i + 1 < values.size(); i += 2) {
        pairs.push_back({values[i], values[i + 1]});
    }
    return pairs;
}

// dlambda/dI of the table segment that holds `current`.
double table_incremental_inductance(const std::vector<std::pair<double, double>>& pairs, double current) {
    for (size_t k = 0; k + 1 < pairs.size(); ++k) {
        if (current >= pairs[k].second && current < pairs[k + 1].second) {
            return (pairs[k + 1].first - pairs[k].first) / (pairs[k + 1].second - pairs[k].second);
        }
    }
    FAIL("current " << current << " A lies outside the exported table");
    return 0;
}

double sweep_inductance_at(const OpenMagnetics::Magnetic& magnetic, double current) {
    auto curve = Sweeper::sweep_magnetizing_inductance_over_dc_bias(magnetic, 0.0, current, 11, temperature);
    return curve.get_y_points().back();
}

std::string subcircuit_name(const std::string& subcircuit) {
    std::smatch match;
    REQUIRE(std::regex_search(subcircuit, match, std::regex(R"(\.subckt\s+(\S+))")));
    return match[1];
}

}  // namespace

TEST_CASE("ngspice saturating inductor: the exported L(I) is MKF's DC-bias curve", "[circuit][export][saturation][abt-2522]") {
    auto magnetic = make_powder_choke();
    auto subcircuit = export_ngspice(magnetic);
    // The generic law of the old export is gone.
    CHECK(subcircuit.find("Lmag_1_Isat") == std::string::npos);
    auto pairs = parse_pwl_pairs(subcircuit);
    REQUIRE(pairs.size() > 10);

    double saturationCurrent = magnetic.calculate_saturation_current(temperature, true);
    REQUIRE(saturationCurrent > 0);
    for (double fraction : {0.1, 0.3, 0.6, 0.9, 1.2}) {
        double current = fraction * saturationCurrent;
        double expected = sweep_inductance_at(magnetic, current);
        double exported = table_incremental_inductance(pairs, current);
        INFO("I = " << current << " A: export " << exported << " H, MKF DC-bias sweep " << expected << " H");
        CHECK(std::fabs(exported / expected - 1) < 0.02);
    }
    // Odd symmetry: the negative half mirrors the positive one.
    CHECK(pairs.front().first == -pairs.back().first);
    CHECK(pairs.front().second == -pairs.back().second);
}

TEST_CASE("ngspice saturating inductor: the emitted deck runs in ngspice and follows MKF's DC-bias curve", "[circuit][export][saturation][ngspice][abt-2522]") {
    auto magnetic = make_powder_choke();
    auto subcircuit = export_ngspice(magnetic);
    auto name = subcircuit_name(subcircuit);
    double saturationCurrent = magnetic.calculate_saturation_current(temperature, true);
    auto curve = CircuitSimulatorExporter::calculate_flux_linkage_curve(magnetic, temperature);

    // Constant voltage across the winding: the flux linkage ramps linearly, the current follows lambda(I).
    // Drive it to 1.5 Isat in 20 us, fast enough that the winding resistance drops a negligible part of the
    // voltage; the flux node integrates the voltage on the magnetizing branch itself in any case.
    double targetCurrent = 1.5 * saturationCurrent;
    size_t k = 0;
    while (curve.currents[k] < targetCurrent) {
        ++k;
    }
    double targetFluxLinkage = curve.fluxLinkages[k];
    double rampTime = 20e-6;
    double voltage = targetFluxLinkage / rampTime;

    std::string deck = "* ABT #2522 saturating inductor ramp\n" + subcircuit + "\n";
    deck += "Vdrive in 0 PWL(0 0 10n " + std::to_string(voltage) + ")\n";
    deck += "X1 in 0 " + name + "\n";
    deck += ".options reltol=1e-4\n";
    deck += ".tran 20n " + std::to_string(1.1 * rampTime) + " 0 20n\n";
    deck += ".end\n";
    auto result = Kirchhoff::run_ngspice_in_process(deck);
    INFO("ngspice error: " << result.error);
    REQUIRE(result.success);

    auto fluxIt = result.vectors.find("x1.lmag_flux_1");
    if (fluxIt == result.vectors.end()) {
        fluxIt = result.vectors.find("v(x1.lmag_flux_1)");
    }
    auto currentIt = result.vectors.find("vdrive#branch");
    if (currentIt == result.vectors.end()) {
        currentIt = result.vectors.find("i(vdrive)");
    }
    std::string available;
    for (const auto& [vectorName, samples] : result.vectors) {
        available += vectorName + " ";
    }
    INFO("vectors: " << available);
    REQUIRE(fluxIt != result.vectors.end());
    REQUIRE(currentIt != result.vectors.end());
    const auto& fluxLinkage = fluxIt->second;
    std::vector<double> current;
    for (auto value : currentIt->second) {
        current.push_back(-value);  // the source's branch current flows into its + node
    }
    REQUIRE(fluxLinkage.size() == current.size());
    REQUIRE(*std::max_element(current.begin(), current.end()) > 1.2 * saturationCurrent);

    // Incremental inductance d(lambda)/dI from the simulated waveform, between samples spanning +-2 % of I.
    for (double fraction : {0.2, 0.5, 0.8, 1.1}) {
        double centre = fraction * saturationCurrent;
        size_t lower = 0, upper = 0;
        for (size_t i = 0; i < current.size(); ++i) {
            if (current[i] <= 0.98 * centre) lower = i;
            if (current[i] >= 1.02 * centre) { upper = i; break; }
        }
        REQUIRE(upper > lower);
        double simulated = (fluxLinkage[upper] - fluxLinkage[lower]) / (current[upper] - current[lower]);
        double expected = sweep_inductance_at(magnetic, 0.5 * (current[upper] + current[lower]));
        INFO("I = " << centre << " A: ngspice " << simulated << " H, MKF DC-bias sweep " << expected << " H");
        CHECK(std::fabs(simulated / expected - 1) < 0.02);
    }
}

TEST_CASE("ngspice export: the winding AC-resistance ladder and the core-loss network are emitted", "[circuit][export][core-losses][abt-2522]") {
    auto magnetic = make_powder_choke();
    auto subcircuit = export_ngspice(magnetic);
    CHECK(subcircuit.find("Lladder1_0 ") != std::string::npos);
    CHECK(subcircuit.find("Core-loss network fitted over") != std::string::npos);
    // The default topology is Rosano (Rcore_s1 .. Ccore_s3); Ridley emits Rcore1 .. Lcore3.
    CHECK((subcircuit.find("Rcore_s1 ") != std::string::npos || subcircuit.find("Lcore1 ") != std::string::npos));
}

TEST_CASE("ngspice export: the winding ladder reproduces MKF's AC-resistance sweep", "[circuit][export][abt-2522]") {
    auto magnetic = make_powder_choke();
    auto coefficients = CircuitSimulatorExporter::calculate_ac_resistance_coefficients_per_winding(magnetic, temperature);
    REQUIRE(coefficients.size() == 1);
    REQUIRE(coefficients[0].size() == 10);
    // The ladder is fitted up to the material's data limit (ABT #2522, 3b), so it is checked over that span.
    double stop = CircuitSimulatorExporter::capped_sweep_stop(magnetic, 0.1, 1e7);
    auto sweep = Sweeper().sweep_winding_resistance_over_frequency(magnetic, 0.1, stop, 40, 0, temperature);
    double dcResistance = sweep.get_y_points().front();
    double meanError = 0;
    for (size_t i = 0; i < sweep.get_x_points().size(); ++i) {
        double modeled = CircuitSimulatorExporter::ladder_model(coefficients[0].data(), sweep.get_x_points()[i], dcResistance);
        meanError += std::fabs(modeled / sweep.get_y_points()[i] - 1);
    }
    meanError /= sweep.get_x_points().size();
    INFO("mean ladder error " << 100 * meanError << " %");
    CHECK(meanError < 0.05);
    // Rdc at DC, more than Rdc at 1 MHz: the ladder carries the skin and proximity rise.
    CHECK(CircuitSimulatorExporter::ladder_model(coefficients[0].data(), 1e6, dcResistance) > 1.5 * dcResistance);
}

TEST_CASE("ngspice export: the core network in parallel with Lmag dissipates MKF's core loss", "[circuit][export][core-losses][abt-2522]") {
    auto magnetic = make_powder_choke();
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::RIDLEY);
    REQUIRE(network.coefficients.size() == 7);
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));

    // The series-resistance fit placed in parallel shorts Lmag: the check refuses it.
    CoreShuntNetwork seriesNetwork;
    seriesNetwork.topology = CoreLossTopology::RIDLEY;
    seriesNetwork.coefficients = CircuitSimulatorExporter::calculate_core_resistance_coefficients(magnetic, temperature, CoreLossTopology::RIDLEY);
    REQUIRE(seriesNetwork.coefficients.size() == 7);
    CHECK_THROWS_AS(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, seriesNetwork), CalculationException);
}

namespace {

OpenMagnetics::Magnetic make_wound(const std::string& shape, json gapping, int64_t turns, const std::string& material) {
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic(shape, gapping, {turns}, 1, material);
    auto coil = magnetic.get_coil();
    coil.wind();
    magnetic.set_coil(coil);
    return magnetic;
}

struct CoreNetworkTarget {
    std::vector<double> frequencies;
    std::vector<double> seriesResistances;
    std::vector<double> targetInductances;
    double magnetizingInductance;
};

// What calculate_core_shunt_network and check_core_shunt_network fit and check against.
CoreNetworkTarget core_network_target(OpenMagnetics::Magnetic magnetic) {
    auto [fitStart, fitStop] = CircuitSimulatorExporter::core_resistance_fit_window(magnetic);
    auto sweep = Sweeper().sweep_core_resistance_over_frequency(magnetic, fitStart, fitStop, 20, temperature);
    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    double inductance = resolve_dimensional_values(MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(core, coil).get_magnetizing_inductance());
    auto targets = CircuitSimulatorExporter::core_network_target_inductances(magnetic, sweep.get_x_points(), inductance, temperature);
    return {sweep.get_x_points(), sweep.get_y_points(), targets, inductance};
}

}  // namespace

TEST_CASE("ngspice export: a powder whose mu' rolls off is accepted within the 5 % inductance tolerance", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision (2026-11-23): the inductance tolerance is 5 % (was 2 %). MPP 300 on T 40/24/16 with 30 turns:
    // mu' falls about 8 % over 1 kHz - 300 kHz, and the Rosano network that reproduces the loss keeps a worst
    // inductance error between 2 % and 5 %.
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "MPP 300");
    auto target = core_network_target(magnetic);
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    auto errors = CircuitSimulatorExporter::core_shunt_network_errors(network, target.frequencies, target.seriesResistances,
                                                                      target.magnetizingInductance, target.targetInductances);
    INFO("mean resistance error " << 100 * errors.meanResistanceError << " %, worst inductance error " << 100 * errors.worstReactanceError << " % at " << errors.worstFrequency << " Hz");
    REQUIRE(errors.worstReactanceError > 0.02);
    CHECK(errors.worstReactanceError <= 0.05);
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));
}

namespace {

// A synthetic material for the round-6 tests (Alf's approval of 2026-11-23: a NEW test with its own inline
// Steinmetz material): the Kool Mu 60 powder choke (T 40/24/16, 30 turns) with its material inlined and its loss
// data replaced by ONE Steinmetz range, P_v = k f B^2 (alpha 1, beta 2, no temperature dependence), over
// 10 Hz - 10 MHz. At a fixed current B does not depend on f, so MKF's core series resistance is exactly
// proportional to f and the quality factor w L / R_s is the same at every frequency (k = 1000: Q = 42): a
// constant-Q loss over six decades, the shape of the X-SMC powders over a wider span.
OpenMagnetics::Magnetic make_synthetic_constant_q_choke() {
    auto magnetic = make_powder_choke();
    auto core = magnetic.get_core();
    json material;
    to_json(material, core.resolve_material());
    material["name"] = "Synthetic constant-Q Steinmetz (ABT #2522 test)";
    json range = {{"minimumFrequency", 10.0}, {"maximumFrequency", 1e7}, {"k", 1000.0}, {"alpha", 1.0}, {"beta", 2.0},
                  {"ct0", 1.0}, {"ct1", 0.0}, {"ct2", 0.0}};
    material["volumetricLosses"]["default"] = json::array({json{{"method", "steinmetz"}, {"ranges", json::array({range})}}});
    material["recommendations"]["maximumFrequency"] = 1e7;
    auto functionalDescription = core.get_functional_description();
    functionalDescription.set_material(CoreMaterial(material));
    core.set_functional_description(functionalDescription);
    magnetic.set_core(core);
    return magnetic;
}

}  // namespace

TEST_CASE("ngspice export: the core network target is the causal inductance of MKF's core loss", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision (2026-11-23, after round 5): the inductance the network must reproduce follows from the loss by
    // Kramers-Kronig, not from mu'. For an ungapped core the branch is the core's complex inductance a - j b, with
    // b = R_s / w, and the local relation da / d ln w = -(2/pi) b. With R_s proportional to f, b is constant and
    //   L_t(f) = Lmag - (2/pi) (R_s(f0) / w0) ln(f / f0),
    // anchored at Lmag at the window start.
    auto magnetic = make_synthetic_constant_q_choke();
    auto target = core_network_target(magnetic);
    const auto& frequencies = target.frequencies;
    REQUIRE(frequencies.front() == 10.0);
    REQUIRE(frequencies.back() == 1e7);
    double resistancePerHertz = target.seriesResistances.front() / frequencies.front();
    for (size_t i = 0; i < frequencies.size(); ++i) {
        REQUIRE(std::fabs(target.seriesResistances[i] / frequencies[i] / resistancePerHertz - 1) < 1e-9);
    }
    double lossInductance = target.seriesResistances.front() / (2 * std::numbers::pi * frequencies.front());
    for (size_t i = 0; i < frequencies.size(); ++i) {
        double expected = target.magnetizingInductance - (2 / std::numbers::pi) * lossInductance * std::log(frequencies[i] / frequencies.front());
        INFO("f = " << frequencies[i] << " Hz: L_t " << target.targetInductances[i] << " H, expected " << expected << " H");
        CHECK(std::fabs(target.targetInductances[i] / expected - 1) < 1e-9);
    }
    // The premise: a loss with Q = 42 over six decades lowers the causal inductance by about a fifth, far more than the
    // 5 % the export tolerates, so a target that ignored the loss could not be met by any passive network.
    INFO("L_t at 10 MHz / Lmag = " << target.targetInductances.back() / target.magnetizingInductance);
    REQUIRE(1 - target.targetInductances.back() / target.magnetizingInductance > 0.15);
}

TEST_CASE("ngspice export: more stages than the historical network follow a constant-Q loss over six decades", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision (2026-11-23, round 5): the network gets as many stages as the window needs. The historical
    // networks (Rosano: one RL cell and its RLC stage; Ridley: three RL stages) cannot follow R_s ~ f over six
    // decades within the export's tolerances; the search adds stages until one does.
    auto magnetic = make_synthetic_constant_q_choke();
    auto target = core_network_target(magnetic);
    for (auto topology : {CoreLossTopology::ROSANO, CoreLossTopology::RIDLEY}) {
        size_t historicalStages = topology == CoreLossTopology::ROSANO ? 2 : 3;
        auto search = CircuitSimulatorExporter::search_core_shunt_network(target.frequencies, target.seriesResistances, target.magnetizingInductance,
                                                                          target.targetInductances, topology);
        REQUIRE(!search.stageCounts.empty());
        std::ostringstream trace;
        for (size_t i = 0; i < search.stageCounts.size(); ++i) {
            trace << search.stageCounts[i] << " stages: " << search.scores[i] << "; ";
        }
        INFO((topology == CoreLossTopology::ROSANO ? "Rosano " : "Ridley ") << trace.str());
        REQUIRE(search.stageCounts.front() == historicalStages);
        CHECK(search.scores.front() > 1);  // the historical network misses the tolerances
        CHECK(search.meetsTolerances);
        CHECK(search.stageCounts.back() > historicalStages);
        auto errors = CircuitSimulatorExporter::core_shunt_network_errors(search.network, target.frequencies, target.seriesResistances,
                                                                          target.magnetizingInductance, target.targetInductances);
        CHECK(errors.meanResistanceError <= 0.10);
        CHECK(errors.worstReactanceError <= 0.05);
    }
    // The exporter's own path finds the same network and its check accepts it.
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));
}

TEST_CASE("ngspice export: the stage search stops once one more stage no longer improves the fit", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision (2026-11-23, round 6): a core that cannot be exported throws quickly instead of fitting every stage
    // count up to the cap. The synthetic constant-Q loss with a CONSTANT inductance as target is not causal (that loss
    // must lower L by about a fifth over the window), so no passive network meets both: the combined score stalls and
    // the search stops at the first stage count that improves it by less than 1 %.
    auto magnetic = make_synthetic_constant_q_choke();
    auto target = core_network_target(magnetic);
    std::vector<double> constantInductances(target.frequencies.size(), target.magnetizingInductance);
    size_t cap = static_cast<size_t>(std::ceil(std::log10(target.frequencies.back() / target.frequencies.front()))) + 1;
    for (auto topology : {CoreLossTopology::ROSANO, CoreLossTopology::RIDLEY}) {
        auto search = CircuitSimulatorExporter::search_core_shunt_network(target.frequencies, target.seriesResistances, target.magnetizingInductance,
                                                                          constantInductances, topology);
        REQUIRE(search.stageCounts.size() >= 2);
        std::ostringstream trace;
        for (size_t i = 0; i < search.stageCounts.size(); ++i) {
            trace << search.stageCounts[i] << " stages: " << search.scores[i] << "; ";
        }
        INFO((topology == CoreLossTopology::ROSANO ? "Rosano " : "Ridley ") << trace.str() << " cap " << cap << " stages");
        CHECK(!search.meetsTolerances);
        CHECK(search.stageCounts.back() < cap);
        double bestBefore = *std::min_element(search.scores.begin(), search.scores.end() - 1);
        CHECK(search.scores.back() >= 0.99 * bestBefore);
    }
}

TEST_CASE("ngspice export: a gap that leaves the core too small a share of the reluctance to dissipate MKF's core loss throws", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision (2026-11-23, round 6): the gap is lossless; only the core's share of the reluctance carries the
    // loss. ETD 39 in 3C97 with a 1 mm gap and 30 turns: the core is under 4 % of the reluctance, so Lmag's loss must
    // come from a core whose own Q is about 1 near 1.4 MHz; past that no core inductance in series with the gap
    // dissipates MKF's Steinmetz R_s, and the export throws instead of emitting a network that would.
    auto magnetic = make_wound("ETD 39", OpenMagneticsTesting::get_ground_gap(0.001), 30, "3C97");
    auto [fitStart, fitStop] = CircuitSimulatorExporter::core_resistance_fit_window(magnetic);
    auto sweep = Sweeper().sweep_core_resistance_over_frequency(magnetic, fitStart, fitStop, 20, temperature);
    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    double inductance = resolve_dimensional_values(MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(core, coil).get_magnetizing_inductance());
    auto branch = Impedance().build_magnetizing_branch_model(magnetic, temperature);
    REQUIRE(branch.tanks.size() == 1);
    double coreShare = 1 - inductance * branch.tanks[0].gapReluctanceRatio / branch.tanks[0].inductance;
    INFO("core share of the reluctance " << coreShare);
    REQUIRE(coreShare < 0.05);
    CHECK_THROWS_WITH(CircuitSimulatorExporter::core_network_target_inductances(magnetic, sweep.get_x_points(), sweep.get_y_points(), inductance, temperature),
                      Catch::Matchers::ContainsSubstring("shunts it too much"));
    SaturationSetting saturation(true);
    CHECK_THROWS_WITH(CircuitSimulatorExporterNgspiceModel().export_magnetic_as_subcircuit(magnetic, 100000, temperature),
                      Catch::Matchers::ContainsSubstring("shunts it too much"));
}

TEST_CASE("circuit export: unemittable networks throw instead of being dropped", "[circuit][export][abt-2522]") {
    // A core-ladder stage that cannot be emitted used to end the ladder silently.
    CHECK_THROWS_AS(emit_core_ladder_spice({1.0, 0.0, 1.0, 1e-3, 1.0, 1e-3, 0.5}, 1), CalculationException);
    CHECK_THROWS_AS(emit_core_ladder_spice({1.0, 1e-3, std::nan(""), 1e-3, 1.0, 1e-3, 0.5}, 1), CalculationException);
    CHECK_THROWS_AS(emit_core_rosano_spice({1.0, 1.0, -1e-3, 1.0, 1e-3, 1e-9}, 1), CalculationException);
    CHECK_THROWS_AS(emit_core_ladder_spice({-1.0, 1e-3, 1.0, 1e-3, 1.0, 1e-3, 0.5}, 1), CalculationException);
    CHECK_THROWS_AS(CircuitSimulatorExporter::calculate_flux_linkage_curve(make_powder_choke(), temperature, 2), InvalidInputException);
}

namespace {

class CoreLossTopologySetting {
  public:
    explicit CoreLossTopologySetting(CoreLossTopology value) : _previous(settings.get_circuit_simulator_core_loss_topology()) {
        settings.set_circuit_simulator_core_loss_topology(static_cast<int>(value));
    }
    ~CoreLossTopologySetting() { settings.set_circuit_simulator_core_loss_topology(_previous); }
  private:
    int _previous;
};

}  // namespace

TEST_CASE("ngspice export: the Rosano RLC stage's capacitor is bounded to the fit window", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision (2026-11-23, round 8): the RLC stage Lc || (Rc + 1/(j w Cc)) may only hold a capacitor that matters in
    // the fit window, Cc <= 1 / (0.01 w_min Rc) (its reactance at least 1 % of Rc at the window's lowest frequency), i.e.
    // Cc Rc w_min <= 100. The unbounded log-space fit drove Cc to 7e3-9e5 F on Edge and X-SMC designs, and those decks
    // stalled ngspice at t ~ 1e-11 s. New inline fixture (round 8): the core and turns of the PV boost Edge 60 design,
    // P 70/14.5 with residual gaps and 21 turns in Edge 60, where the unbounded fit put Cc at 1.43 F (Cc Rc w_min 5e8).
    CoreLossTopologySetting topologySetting(CoreLossTopology::ROSANO);
    auto magnetic = make_wound("P 70/14.5", OpenMagneticsTesting::get_residual_gap(), 21, "Edge 60");
    auto [fitStart, fitStop] = CircuitSimulatorExporter::core_resistance_fit_window(magnetic);
    double minimumAngularFrequency = 2 * std::numbers::pi * fitStart;
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    std::ostringstream elements;
    for (auto element : network.coefficients) {
        elements << element << " ";
    }
    INFO("window " << fitStart << " Hz to " << fitStop << " Hz, network " << elements.str());
    REQUIRE(!network.coefficients.empty());
    if (network.coefficients.size() % 2 == 0) {
        // An RLC stage: its capacitor within the bound.
        double capacitance = network.coefficients.back();
        double armResistance = network.coefficients[network.coefficients.size() - 3];
        INFO("Cc " << capacitance << " F, Rc " << armResistance << " Ohm, Cc Rc w_min " << capacitance * armResistance * minimumAngularFrequency);
        CHECK(capacitance * armResistance * minimumAngularFrequency <= 100 * (1 + 1e-9));
    }
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));

    // A fit whose capacitor sits at the bound is the RL network [R1, R2, L1, ..., R(n+1), Ln]: emitted without a
    // capacitor, the last RL cell closing to P1-, and the impedance the check uses is the emitted one.
    std::vector<double> rlNetwork = {1.0, 10.0, 1e-3, 100.0, 2e-3};
    auto deck = emit_core_rosano_spice(rlNetwork, 1);
    CHECK(deck.find("Ccore") == std::string::npos);
    CHECK_THAT(deck, Catch::Matchers::ContainsSubstring("Rcore_s3 Node_core_s2 P1- "));
    CHECK_THAT(deck, Catch::Matchers::ContainsSubstring("Lcore_s3 Node_core_s2 P1- "));
    double frequency = 5e3;
    double w = 2 * std::numbers::pi * frequency;
    auto parallel = [](std::complex<double> a, std::complex<double> b) { return a * b / (a + b); };
    auto expected = std::complex<double>(1.0, 0) + parallel(std::complex<double>(10.0, 0), std::complex<double>(0, w * 1e-3)) +
                    parallel(std::complex<double>(100.0, 0), std::complex<double>(0, w * 2e-3));
    auto impedance = CircuitSimulatorExporter::core_shunt_network_impedance(CoreShuntNetwork{CoreLossTopology::ROSANO, rlNetwork}, frequency);
    CHECK(std::abs(impedance - expected) < 1e-12 * std::abs(expected));
}

namespace {

// The powder choke with its material inlined and every declared frequency range removed, then (when given)
// recommendations.maximumFrequency set to `maximumFrequency`.
OpenMagnetics::Magnetic make_powder_choke_with_frequency_range(std::optional<double> maximumFrequency) {
    auto magnetic = make_powder_choke();
    auto core = magnetic.get_core();
    auto material = core.resolve_material();
    REQUIRE(!material.get_permeability().get_complex());
    auto methods = Core::get_available_core_losses_methods(material);
    REQUIRE(std::find(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::STEINMETZ) == methods.end());
    auto recommendations = material.get_recommendations().value_or(CoreMaterialRecommendations());
    recommendations.set_maximum_frequency(maximumFrequency);
    material.set_recommendations(recommendations);
    auto functionalDescription = core.get_functional_description();
    functionalDescription.set_material(material);
    core.set_functional_description(functionalDescription);
    magnetic.set_core(core);
    return magnetic;
}

}  // namespace

TEST_CASE("circuit export: the sweeps stop at the material's declared frequency limit", "[circuit][export][abt-2522]") {
    // A powder whose only declared range is recommendations.maximumFrequency = 123 kHz.
    auto magnetic = make_powder_choke_with_frequency_range(123e3);
    CHECK(CircuitSimulatorExporter::material_data_maximum_frequency(magnetic) == 123e3);
    CHECK(CircuitSimulatorExporter::capped_sweep_stop(magnetic, 0.1, 1e7) == 123e3);
    CHECK(CircuitSimulatorExporter::capped_sweep_stop(magnetic, 0.1, 1e5) == 1e5);
    CHECK_THROWS_AS(CircuitSimulatorExporter::capped_sweep_stop(magnetic, 200e3, 1e7), MaterialException);
    // The non-Steinmetz core window (1 kHz - 300 kHz) is cut at the limit too.
    CHECK(CircuitSimulatorExporter::core_resistance_fit_window(magnetic).second == 123e3);

    // The material's catalogue limit (Kool Mu 60 declares recommendations.maximumFrequency) caps the 10 MHz sweep.
    auto catalogue = make_powder_choke();
    auto catalogueMaterial = catalogue.get_core().resolve_material();
    REQUIRE(catalogueMaterial.get_recommendations());
    REQUIRE(catalogueMaterial.get_recommendations()->get_maximum_frequency());
    double catalogueLimit = catalogueMaterial.get_recommendations()->get_maximum_frequency().value();
    REQUIRE(catalogueLimit < 1e7);
    CHECK(CircuitSimulatorExporter::capped_sweep_stop(catalogue, 0.1, 1e7) == catalogueLimit);
}

TEST_CASE("circuit export: a material with no declared frequency range throws", "[circuit][export][abt-2522]") {
    auto magnetic = make_powder_choke_with_frequency_range(std::nullopt);
    CHECK_THROWS_AS(CircuitSimulatorExporter::material_data_maximum_frequency(magnetic), MaterialException);
    CHECK_THROWS_WITH(export_ngspice(magnetic), Catch::Matchers::ContainsSubstring("has no declared frequency range"));
}

TEST_CASE("ngspice export: a frequency above the material's data limit throws", "[circuit][export][abt-2522]") {
    auto magnetic = make_powder_choke_with_frequency_range(123e3);
    SaturationSetting saturation(true);
    CHECK_THROWS_AS(CircuitSimulatorExporterNgspiceModel().export_magnetic_as_subcircuit(magnetic, 200e3, temperature), MaterialException);
}

TEST_CASE("stray capacitance: a toroid row of flat wire takes the conductor's extent along the row", "[stray-capacitance][abt-2522]") {
    // Edge-wound strip on a toroid: 2.5 x 0.9 mm conductor, 48 turns on T 34/21.8/15. Its area-equivalent circle
    // (1.70 mm) is wider than the bore pitch, so the turn-to-core row sum refused the coil as overlapping.
    auto wire = find_wire_by_name("Rectangular 2.50x0.90 - Grade 1");
    REQUIRE(wire.get_type() == WireType::RECTANGULAR);
    auto coil = OpenMagneticsTesting::get_quick_coil({48}, {1}, "T 34/21.8/15", 1, WindingOrientation::OVERLAPPING,
                                                      WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED,
                                                      CoilAlignment::CENTERED, {wire});
    auto core = OpenMagneticsTesting::get_quick_core("T 34/21.8/15", json::array(), 1, "Edge 40");
    coil.wind();
    REQUIRE(coil.get_turns_description());
    REQUIRE(coil.get_turns_description()->size() == 48);
    StrayCapacitanceOutput output;
    REQUIRE_NOTHROW(output = StrayCapacitance().calculate_capacitance(coil, core));
    auto among = output.get_capacitance_among_windings().value();
    auto name = coil.get_functional_description()[0].get_name();
    double selfCapacitance = among[name][name];
    INFO("self capacitance " << selfCapacitance * 1e12 << " pF");
    CHECK(std::isfinite(selfCapacitance));
    CHECK(selfCapacitance > 0);
}


namespace {

std::string export_ltspice(const OpenMagnetics::Magnetic& magnetic) {
    SaturationSetting saturation(true);
    return CircuitSimulatorExporterLtspiceModel().export_magnetic_as_subcircuit(magnetic, defaults.measurementFrequency, temperature);
}

// The (flux linkage, current) pairs of a "<function>(V(Lmag_flux_1), l0,i0 ,l1,i1 ...)" table, up to its closing parenthesis.
std::vector<std::pair<double, double>> parse_table_pairs(const std::string& subcircuit, const std::string& function) {
    std::string opening = function + "(V(Lmag_flux_1)";
    auto start = subcircuit.find(opening);
    REQUIRE(start != std::string::npos);
    start += opening.size();
    auto end = subcircuit.find(")", start);
    REQUIRE(end != std::string::npos);
    std::string body = subcircuit.substr(start, end - start);
    std::string clean;
    for (size_t i = 0; i < body.size(); ++i) {
        if (body[i] == '\n') {
            if (i + 1 < body.size() && body[i + 1] == '+') {
                ++i;
            }
            clean += ' ';
            continue;
        }
        clean += body[i];
    }
    std::vector<double> values;
    std::stringstream stream(clean);
    std::string token;
    while (std::getline(stream, token, ',')) {
        if (token.find_first_not_of(" ") == std::string::npos) {
            continue;
        }
        values.push_back(std::stod(token));
    }
    REQUIRE(values.size() % 2 == 0);
    std::vector<std::pair<double, double>> pairs;
    for (size_t i = 0; i + 1 < values.size(); i += 2) {
        pairs.push_back({values[i], values[i + 1]});
    }
    return pairs;
}

// The subcircuit without the saturating inductor's B-source (its first line and its "+" continuation lines) and
// without the comment lines that name the dialect's table function.
std::vector<std::string> lines_outside_the_saturating_source(const std::string& subcircuit) {
    std::vector<std::string> kept;
    std::stringstream stream(subcircuit);
    std::string line;
    bool insideSource = false;
    while (std::getline(stream, line)) {
        if (line.rfind("Bind_", 0) == 0) {
            insideSource = true;
            continue;
        }
        if (insideSource && line.rfind("+", 0) == 0) {
            continue;
        }
        insideSource = false;
        if (line.rfind("* Saturating magnetizing inductance", 0) == 0 || line.rfind("* Past +-", 0) == 0) {
            continue;
        }
        kept.push_back(line);
    }
    return kept;
}

}  // namespace

// ABT #2522: the LTspice export had its own physics (a lambda_sat*tanh(I/I_sat) + L_gap*I law from B_sat and I_sat,
// the historical series core-resistance fit, silent DC-resistance fall-backs). It is now the ngspice model written in
// LTspice's dialect: the same DC-bias flux-linkage table, the same winding network and core network, element for
// element. LTspice's table() holds its end values outside the table, so the export writes ngspice's linear end
// extrapolation out explicitly.
TEST_CASE("LTspice export: the same model as the ngspice export, in LTspice's dialect", "[circuit][export][saturation][ltspice][abt-2522]") {
    auto magnetic = make_powder_choke();
    auto ngspice = export_ngspice(magnetic);
    auto ltspice = export_ltspice(magnetic);

    CHECK(ltspice.find("tanh") == std::string::npos);
    CHECK(ltspice.find("Lambda_sat_") == std::string::npos);
    CHECK(ltspice.find("pwl(") == std::string::npos);
    // LTspice expressions are not quoted: no apostrophe in any element or expression line. Comment lines ("*") are
    // prose and may carry one (e.g. "MKF's DC-bias model"). Assertion narrowed to element/expression lines with
    // Alf's approval, 2026-11-24 (ABT #2522); the design and every other check are unchanged.
    {
        std::stringstream stream(ltspice);
        std::string line;
        while (std::getline(stream, line)) {
            auto first = line.find_first_not_of(" \t");
            if (first == std::string::npos || line[first] == '*') {
                continue;
            }
            INFO("LTspice line: " << line);
            CHECK(line.find("'") == std::string::npos);
        }
    }

    // The same flux-linkage table, value for value (both printed round-trip exact).
    auto ngspicePairs = parse_table_pairs(ngspice, "pwl");
    auto ltspicePairs = parse_table_pairs(ltspice, "table");
    REQUIRE(ngspicePairs.size() > 10);
    REQUIRE(ltspicePairs.size() == ngspicePairs.size());
    for (size_t k = 0; k < ngspicePairs.size(); ++k) {
        CHECK(ltspicePairs[k].first == ngspicePairs[k].first);
        CHECK(ltspicePairs[k].second == ngspicePairs[k].second);
    }

    // The explicit end extrapolation is pwl()'s: past +-lambda_N the current grows with the last segment's slope.
    std::smatch match;
    REQUIRE(std::regex_search(ltspice, match, std::regex(
        R"(\+ \+\(max\(V\(Lmag_flux_1\)-(\S+?),0\)\+min\(V\(Lmag_flux_1\)\+(\S+?),0\)\)/(\S+))")));
    double endFluxPositive = std::stod(match[1]);
    double endFluxNegative = std::stod(match[2]);
    double endInductance = std::stod(match[3]);
    size_t n = ngspicePairs.size();
    CHECK(endFluxPositive == ngspicePairs.back().first);
    CHECK(endFluxNegative == ngspicePairs.back().first);
    double lastSlope = (ngspicePairs[n - 1].first - ngspicePairs[n - 2].first) / (ngspicePairs[n - 1].second - ngspicePairs[n - 2].second);
    CHECK_THAT(endInductance, Catch::Matchers::WithinRel(lastSlope, 1e-12));

    // Everything else -- winding network, core network, stray capacitance, parameters -- is the same text.
    auto ngspiceRest = lines_outside_the_saturating_source(ngspice);
    auto ltspiceRest = lines_outside_the_saturating_source(ltspice);
    REQUIRE(ngspiceRest.size() == ltspiceRest.size());
    for (size_t k = 0; k < ngspiceRest.size(); ++k) {
        INFO("line " << k);
        CHECK(ltspiceRest[k] == ngspiceRest[k]);
    }
    CHECK(ltspice.find("Lladder1_0") != std::string::npos);
    CHECK(ltspice.find("Core-loss network fitted over") != std::string::npos);

    // Without saturation a single-winding magnetic's two exports are identical.
    SaturationSetting linear(false);
    CHECK(CircuitSimulatorExporterLtspiceModel().export_magnetic_as_subcircuit(magnetic, defaults.measurementFrequency, temperature) ==
          CircuitSimulatorExporterNgspiceModel().export_magnetic_as_subcircuit(magnetic, defaults.measurementFrequency, temperature));
}

TEST_CASE("LTspice export: a frequency above the material's data limit throws, as in ngspice", "[circuit][export][ltspice][abt-2522]") {
    auto magnetic = make_powder_choke_with_frequency_range(123e3);
    SaturationSetting saturation(true);
    CHECK_THROWS_AS(CircuitSimulatorExporterLtspiceModel().export_magnetic_as_subcircuit(magnetic, 200e3, temperature), MaterialException);
}

// ABT #2522 round 9: the winding ladder is fitted in parameters that keep every trial positive and inside the settling
// bound. Fitted in R and L directly, levmar stalled on ladder_model's 1e30 wall and a litz winding whose resistance rises
// ~100x below the top of the sweep was refused ("the best fit misses MKF's resistance sweep by a mean 30 %").
TEST_CASE("Winding ladder fits a litz winding whose AC resistance rises 100x", "[circuit][export][ladder][abt-2522]") {
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("P 70/14.5", json::array(), {21}, 1, "Kool Mµ 60");
    auto litz = find_wire_by_name("Litz 20x0.5 - Grade 1 - Single Served");
    magnetic.set_coil(OpenMagnetics::Coil::create_quick_coil("P 70/14.5", {21}, {1}, {litz}));
    double stop = CircuitSimulatorExporter::capped_sweep_stop(magnetic, 0.1, 1e7);
    auto sweep = Sweeper().sweep_winding_resistance_over_frequency(magnetic, 0.1, stop, 40, 0, temperature);
    auto resistances = sweep.get_y_points();
    auto frequencies = sweep.get_x_points();
    // The premise: the resistance rises by well over an order of magnitude inside the sweep.
    INFO("R(" << frequencies.back() << " Hz) / Rdc = " << resistances.back() / resistances.front());
    REQUIRE(resistances.back() > 50 * resistances.front());

    auto coefficients = CircuitSimulatorExporter::calculate_ac_resistance_coefficients_per_winding(magnetic, temperature);
    REQUIRE(coefficients.size() == 1);
    REQUIRE(coefficients[0].size() == 10);
    double meanError = 0;
    for (size_t index = 0; index < frequencies.size(); ++index) {
        double modeled = CircuitSimulatorExporter::ladder_model(coefficients[0].data(), frequencies[index], resistances.front());
        meanError += std::fabs(modeled / resistances[index] - 1) / frequencies.size();
    }
    INFO("mean ladder error " << 100 * meanError << " %");
    CHECK(meanError < 0.01);
    for (size_t stage = 0; stage < 5; ++stage) {
        CHECK(coefficients[0][2 * stage] > 0);
        CHECK(coefficients[0][2 * stage + 1] / coefficients[0][2 * stage] <= 1e-4);
    }
}

TEST_CASE("Winding ladder: no rung carries an inductance comparable to the magnetizing inductance", "[circuit][export][ladder][abt-2522]") {
    // Catalogue analogue of a PFC choke (EQ 50/32/15, High Flux 60, rectangular wire) on which the Re(Z)-only ladder
    // fit drove the rungs to R ~ 1e6..1e17 Ohm with L = R * tau: with 43 turns the first rung, in series with the
    // winding on the DC path, became 83 H against a magnetizing inductance of about 0.6 mH (the study's 46-turn
    // stored design: 156 H). Fitting Re and Im of the winding impedance pins every L to the causal inductance of
    // MKF's resistance sweep: about 1.5 % of L(0 A) here.
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("EQ 50/32/15", json::array(), {43}, 1, "High Flux 60");
    auto wire = find_wire_by_name("Rectangular 2x1.18 - Grade 1");
    magnetic.set_coil(OpenMagnetics::Coil::create_quick_coil("EQ 50/32/15", {43}, {1}, {wire}));

    double magnetizingInductance = Sweeper::sweep_magnetizing_inductance_over_dc_bias(magnetic, 0.0, 1.0, 2, temperature).get_y_points().front();
    REQUIRE(magnetizingInductance > 0);

    auto coefficients = CircuitSimulatorExporter::calculate_ac_resistance_coefficients_per_winding(magnetic, temperature);
    REQUIRE(coefficients.size() == 1);
    REQUIRE(coefficients[0].size() == 10);
    // At DC the first rung's L shorts the rest of the ladder: it is the whole ladder's series inductance, and the
    // largest inductance the ladder adds to the winding at any frequency (Im(Z)/w falls from L1 as the rungs open).
    // The deeper rungs' L act only behind L1's shunt and are not bounded here.
    double firstRungInductance = coefficients[0][1];
    std::ostringstream rungs;
    for (size_t stage = 0; stage < 5; ++stage) {
        rungs << " [R " << coefficients[0][2 * stage] << " Ohm, L " << coefficients[0][2 * stage + 1] << " H]";
    }
    INFO("L1 = " << firstRungInductance << " H, L(0 A) = " << magnetizingInductance << " H; rungs" << rungs.str());
    CHECK(firstRungInductance < 0.05 * magnetizingInductance);

    // The ladder still reproduces MKF's resistance sweep.
    double stop = CircuitSimulatorExporter::capped_sweep_stop(magnetic, 0.1, 1e7);
    auto sweep = Sweeper().sweep_winding_resistance_over_frequency(magnetic, 0.1, stop, 40, 0, temperature);
    double meanError = 0;
    for (size_t index = 0; index < sweep.get_x_points().size(); ++index) {
        double modeled = CircuitSimulatorExporter::ladder_model(coefficients[0].data(), sweep.get_x_points()[index], sweep.get_y_points().front());
        meanError += std::fabs(modeled / sweep.get_y_points()[index] - 1) / sweep.get_x_points().size();
    }
    INFO("mean ladder error " << 100 * meanError << " %");
    CHECK(meanError < 0.05);
}

TEST_CASE("Winding ladder emitter: the emitted rungs carry the given values, and the ladder ends at a rung that is a short", "[circuit][export][ladder][abt-2522]") {
    // The emitter fed given ladder coefficients ([R1, L1, ..., R5, L5] of ladder_model). The fit leaves rungs of 1e-18 ..
    // 1e-55 H when MKF's resistance sweep needs fewer stages: such a rung is a short over the whole fit window and shorts
    // the ladder behind it. A 12-decimal print emitted them as exactly 0 H, which LTspice integrates to NaN (1e-30 H rungs
    // gave NaN or kA currents). The emitted ladder must carry the given values exactly (round-trip print) and end at the
    // shorting rung, with a netlist comment. Rungs 0..2 and Rdc are those of the study's pv-lcl-choke-4k6 X-SMC27a export
    // (litz, rung 2 L = 2.05e-26 H); rungs 3 and 4 stand behind the short.
    const double dcResistance = 0.044222;
    const double topAngularFrequency = 2 * std::numbers::pi * 1e6;
    const std::vector<double> collapsed = {0.30321412827423944, 3.0321402339127102e-05, 29.836187317160611, 0.0029836187083188189,
                                           2983.6187, 2.046254375702625e-26, 2.9836e5, 0.29836, 2.9836e7, 29.836};
    // A ladder with no short whose rung 1 is smaller than a 12-decimal print can hold, but not a short over the window.
    std::vector<double> small = collapsed;
    small[3] = 3.7e-13;
    small[5] = 0.29836e-1;
    // The premises: rung 2 of the first ladder is a short over the window, rung 1 of the second is not, and prints as 0
    // with 12 decimals.
    REQUIRE(topAngularFrequency * collapsed[5] < windingLadderShortFraction * dcResistance);
    REQUIRE(topAngularFrequency * small[3] > windingLadderShortFraction * dcResistance);
    REQUIRE(small[3] < 5e-13);

    for (auto [coefficients, shortingRung] : {std::pair{collapsed, size_t{2}}, std::pair{small, size_t{5}}}) {
        auto ladder = emit_winding_ladder_spice(coefficients, "1", "P1+", topAngularFrequency, dcResistance);
        INFO(ladder);
        CHECK(ladder.find("Rdc1 P1+ Node_Lladder_1_0 {Rdc_1_Value}\n") != std::string::npos);
        bool commented = ladder.find("* Winding 1 AC-resistance ladder: rung 2 (L = 2.046254375702625e-26 H) is a short over the fit window; the ladder ends there\n") != std::string::npos;
        CHECK(commented == (shortingRung == 2));
        for (size_t stage = 0; stage < 5; ++stage) {
            for (auto [element, offset] : {std::pair{std::string("Lladder1_"), size_t{1}}, std::pair{std::string("Rladder1_"), size_t{0}}}) {
                std::smatch match;
                std::string name = element + std::to_string(stage);
                bool emitted = std::regex_search(ladder, match, std::regex("(^|\\n)" + name + " (\\S+) (\\S+) (\\S+)\\n"));
                INFO(name);
                if (stage >= shortingRung) {
                    CHECK(!emitted);
                    continue;
                }
                REQUIRE(emitted);
                double value = std::stod(match[4]);
                double given = coefficients[2 * stage + offset];
                INFO("emitted " << match[4] << ", given " << given);
                CHECK(value == given);
                // The last emitted rung's resistor closes on the magnetizing node.
                if (offset == 0) {
                    CHECK(match[3] == (stage + 1 == shortingRung ? std::string("Node_R_Lmag_1") : "Node_Lladder_1_" + std::to_string(stage + 1)));
                }
            }
        }
    }
    // Coefficients that are not [R, L] pairs are refused.
    CHECK_THROWS_AS(emit_winding_ladder_spice({1.0, 1e-3, 2.0}, "1", "P1+", topAngularFrequency, dcResistance), CalculationException);
}

namespace {
// Residual model of the Levenberg-Marquardt test below: x_i = p_0 + p_1 * t_i, t_i = i.
void straight_line_model(double* p, double* x, int, int n, void*) {
    for (int i = 0; i < n; ++i) {
        x[i] = p[0] + p[1] * i;
    }
}
}

TEST_CASE("Levenberg-Marquardt: a parameter on a log scale that sits at 1e-16 is still fitted", "[circuit][export][ladder][abt-2522]") {
    // The winding ladder fits log R and logit tau; every stage whose settling time starts at half the bound starts at
    // logit 0 and, after a first step, sat at ~1e-16. Differentiated with a step relative to |p| (h ~ 1e-24) its
    // residuals did not move in double precision, its Jacobian column was zero and the parameter froze: two rev9
    // designs (dc-choke-30A Edge 26, pv-lcl-choke-4k6 Edge 40) ended every start at a non-minimum and the export
    // refused them. The ladder fit differentiates with a unit floor (LevmarDifferenceStep::RELATIVE_WITH_UNIT_FLOOR).
    const int numberPoints = 8;
    std::vector<double> targets(numberPoints);
    for (int i = 0; i < numberPoints; ++i) {
        targets[i] = 1.0 + 0.5 * i;
    }
    double opts[5] = {1e-3, 1e-25, 1e-25, 1e-25, 1e-19};
    double info[10];

    double floored[2] = {1e-16, 3.0};
    OpenMagnetics::eigen_levmar_dif(straight_line_model, floored, targets.data(), 2, numberPoints, 10000, opts, info, NULL, NULL, NULL,
                                    OpenMagnetics::LevmarDifferenceStep::RELATIVE_WITH_UNIT_FLOOR);
    INFO("unit floor: p = " << floored[0] << ", " << floored[1]);
    CHECK_THAT(floored[0], Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK_THAT(floored[1], Catch::Matchers::WithinAbs(0.5, 1e-9));

    // The premise: Eigen's relative step leaves the same start's first parameter where it was.
    double relative[2] = {1e-16, 3.0};
    OpenMagnetics::eigen_levmar_dif(straight_line_model, relative, targets.data(), 2, numberPoints, 10000, opts, info, NULL, NULL, NULL,
                                    OpenMagnetics::LevmarDifferenceStep::RELATIVE);
    INFO("relative: p = " << relative[0] << ", " << relative[1]);
    CHECK(std::fabs(relative[0] - 1.0) > 0.1);
}

TEST_CASE("Winding ladder fits a toroid of flat wire whose resistance rises from tens of hertz", "[circuit][export][ladder][abt-2522]") {
    // Catalogue analogue of the study's pv-lcl-choke-4k6 Edge 40 (T 103/56/18, 121 turns of 6.3 x 1 mm flat wire): MKF's
    // resistance sweep rises from ~20 Hz to 91x R_dc at 2 MHz. The fit's stage started at logit 0 froze there (see the
    // Levenberg-Marquardt test above) and every start ended at a mean 5.11 % on Re(Z) (8.4 % on Im(Z)/w), so the export
    // refused it. Differentiated with a unit floor the same fit reaches about 1 % / 1.6 %.
    auto core = OpenMagnetics::Core::create_quick_core("T 103/56/18", "Edge 40", {}, 1);
    auto wire = find_wire_by_name("Rectangular 6.30x1 - Grade 1");
    auto coil = OpenMagnetics::Coil::create_quick_coil("T 103/56/18", {121}, {1}, {wire}, WindingOrientation::OVERLAPPING,
                                                       WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    std::vector<std::vector<double>> coefficients;
    REQUIRE_NOTHROW(coefficients = CircuitSimulatorExporter::calculate_ac_resistance_coefficients_per_winding(magnetic, temperature));
    REQUIRE(coefficients.size() == 1);
    REQUIRE(coefficients[0].size() == 10);

    double stop = CircuitSimulatorExporter::capped_sweep_stop(magnetic, 0.1, 1e7);
    auto sweep = Sweeper().sweep_winding_resistance_over_frequency(magnetic, 0.1, stop, 40, 0, temperature);
    // The premise: the resistance rises well below the ladder's lowest corner (1.6 kHz) and by decades over the sweep.
    REQUIRE(sweep.get_y_points()[17] > 1.01 * sweep.get_y_points().front());
    REQUIRE(sweep.get_x_points()[17] < 200);
    REQUIRE(sweep.get_y_points().back() > 50 * sweep.get_y_points().front());
    double meanError = 0;
    for (size_t index = 0; index < sweep.get_x_points().size(); ++index) {
        double modeled = CircuitSimulatorExporter::ladder_model(coefficients[0].data(), sweep.get_x_points()[index], sweep.get_y_points().front());
        meanError += std::fabs(modeled / sweep.get_y_points()[index] - 1) / sweep.get_x_points().size();
    }
    INFO("mean ladder error " << 100 * meanError << " %");
    CHECK(meanError < 0.02);
}
