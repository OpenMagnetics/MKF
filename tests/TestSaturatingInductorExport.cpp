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
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/catch_approx.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <optional>
#include <regex>
#include <sstream>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>

#include "processors/CircuitSimulatorInterface.h"
#include "processors/CircuitSimulatorExporterHelpers.h"
#include "processors/Sweeper.h"
#include "physical_models/StrayCapacitance.h"
#include "physical_models/Impedance.h"
#include "physical_models/ComplexPermeability.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/WindingLosses.h"
#include "support/Exceptions.h"
#include "support/Settings.h"
#include "support/Utils.h"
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
    INFO("deck:\n" << deck);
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
    seriesNetwork.plan = network.plan;  // the material's own plan (ABT #2522: the check refuses a network claiming another)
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
    // Both halves of the target from the causal branch of the sweep's loss (Alf, 2026-11-27): its series resistance
    // R_s = Re Z and its inductance L_t = Im Z / w, never the sweep's R_s,in paired with the branch's L_t.
    auto branch = CircuitSimulatorExporter::core_network_target_branch(magnetic, sweep.get_x_points(), sweep.get_y_points(), inductance, temperature);
    return {sweep.get_x_points(), branch.seriesResistances, branch.inductances, inductance};
}

}  // namespace

TEST_CASE("ngspice export: a powder whose mu' rolls off is accepted within the 5 % inductance tolerance", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision (2026-11-23): the inductance tolerance is 5 % (was 2 %). MPP 300 on T 40/24/16 with 30 turns:
    // mu' falls about 8 % over 1 kHz - 300 kHz, and the Rosano network that reproduces the loss keeps a worst
    // inductance error between 2 % and 5 %.
    // MPP 300's Magnetics loss law has b = 2.103 (not a square law), so its network is fitted at a reference flux and
    // the export has no default for one (Alf, 2026-11-26). The design has no operating point here; Alf's decision of
    // 2026-11-26 passes an explicit, stated caller flux of 50 mT. The design is unchanged.
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "MPP 300");
    auto target = core_network_target(magnetic);
    // Alf's decision of 2026-11-27: the stated caller flux is the flux the test judges at, MKF's flux density for the
    // sweep's own excitation (Sweeper::sweep_core_resistance_over_frequency: a sinusoidal 1 A rms magnetizing current
    // through Lmag, CoreLossesModel::get_core_losses_series_resistance), not 50 mT.
    auto sweepExcitation = OpenMagnetics::Inputs::process_operating_point(
        OpenMagnetics::Inputs::create_operating_point_with_sinusoidal_current_mask(target.frequencies.front(), target.magnetizingInductance, temperature, {}, {std::sqrt(2.0)}),
        target.magnetizingInductance);
    double judgedFlux = CircuitSimulatorExporter::core_loss_reference_flux(magnetic, sweepExcitation, std::nullopt).value().magneticFluxDensityAcPeak;
    INFO("caller flux " << judgedFlux << " T");
    auto reference = CircuitSimulatorExporter::core_loss_reference_flux(magnetic, std::nullopt, judgedFlux);
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO, reference);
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
    // Kramers-Kronig, not from mu'. Since Alf's decision of 2026-11-27 Kramers-Kronig acts on the branch's reluctance
    // (core_network_target_branch): with y = R_s / (w Lmag^2) (R''/N^2) and x = R'/N^2, dx / d ln w = (2/pi) y where R_s is
    // proportional to f (q = 0). Here y is constant, so
    //   x(f) = 1/Lmag + (2/pi) y ln(f / f0),  L_t(f) = x / (x^2 + y^2),
    // anchored at x = 1/Lmag at the window start (Alf, 2026-11-27: this test asserts that exact closed form at 1e-9; it
    // asserted the series form before, L_t = Lmag - (2/pi) (R_s(f0) / w0) ln(f / f0)). The design is unchanged.
    auto magnetic = make_synthetic_constant_q_choke();
    auto target = core_network_target(magnetic);
    const auto& frequencies = target.frequencies;
    REQUIRE(frequencies.front() == 10.0);
    REQUIRE(frequencies.back() == 1e7);
    // R_s is the INPUT of the branch, MKF's loss sweep R_s,in, taken straight from the sweep (Alf, 2026-11-28): the
    // helper returns the branch's own R_s = Re Z, which is not proportional to f.
    auto [fitStart, fitStop] = CircuitSimulatorExporter::core_resistance_fit_window(magnetic);
    auto sweep = Sweeper().sweep_core_resistance_over_frequency(magnetic, fitStart, fitStop, 20, temperature);
    const auto inputResistances = sweep.get_y_points();
    REQUIRE(sweep.get_x_points() == frequencies);
    double resistancePerHertz = inputResistances.front() / frequencies.front();
    for (size_t i = 0; i < frequencies.size(); ++i) {
        REQUIRE(std::fabs(inputResistances[i] / frequencies[i] / resistancePerHertz - 1) < 1e-9);
    }
    double y = inputResistances.front() / (2 * std::numbers::pi * frequencies.front() * std::pow(target.magnetizingInductance, 2));
    for (size_t i = 0; i < frequencies.size(); ++i) {
        double x = 1 / target.magnetizingInductance + (2 / std::numbers::pi) * y * std::log(frequencies[i] / frequencies.front());
        double expected = x / (x * x + y * y);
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

TEST_CASE("ngspice export: a tabulated mu'' of 0 is no loss, and the core network window starts at the first measured one", "[circuit][export][core-losses][abt-2522]") {
    // ABT #2522: Mix 40 tabulates mu'' = 0 at 10, 20 and 40 kHz (below the measurement's resolution) and its first loss,
    // 2.24, at 100 kHz. The window used to start at the first INTERPOLATED loss (40.6 kHz), where the table's straight
    // line from 0 to 2.24 made R_s rise as f^4.6, which no network in parallel with Lmag follows (an RL network's
    // conductance does not rise with frequency): the export threw (worst inductance error 7.6 %, or a fitted element of 0).
    // The window now starts at the first tabulated loss, and the network meets the export's tolerances.
    auto magnetic = make_wound("ETD 39", OpenMagneticsTesting::get_residual_gap(), 20, "Mix 40");
    auto plan = CircuitSimulatorExporter::core_loss_network_plan(magnetic, std::nullopt);
    REQUIRE(plan.source == CoreLossNetworkSource::COMPLEX_PERMEABILITY);
    auto branch = CircuitSimulatorExporter::core_loss_branch(magnetic, temperature, plan);
    CHECK(branch.windowStart == Catch::Approx(100000.0).epsilon(1e-12));
    CoreShuntNetwork network;
    REQUIRE_NOTHROW(network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO));
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));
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
    // Edge 60's Magnetics loss law has b = 2.263 (not a square law), so its network is fitted at a reference flux and
    // the export has no default for one (Alf, 2026-11-26). The design has no operating point here; Alf's decision of
    // 2026-11-26 passes an explicit, stated caller flux of 50 mT. The design is unchanged.
    auto reference = CircuitSimulatorExporter::core_loss_reference_flux(magnetic, std::nullopt, 0.05);
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO, reference);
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

TEST_CASE("Small-signal core network: Lmag in parallel with it reproduces the series resistance of the tabulated mu''", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision (2026-11-25): the linear core network is fitted to the material's complex permeability, with no
    // operating point. ETD 39 in 3C97 with a 1 mm gap and 20 turns. The branch is checked against the series form
    // computed here by hand from ComplexPermeability and the branch's reluctance split,
    // Z = j w L0 mu / (1 + mu g), mu = mu' - j mu'', L0 = N^2/R_core(mu=1), g = R_gap/R_core(mu=1),
    // and the emitted network (Lmag in parallel with it) must meet R_s within the 10 % mean tolerance over the window.
    auto magnetic = make_wound("ETD 39", OpenMagneticsTesting::get_ground_gap(0.001), 20, "3C97");
    REQUIRE(CircuitSimulatorExporter::has_small_signal_core_data(magnetic));
    auto branch = CircuitSimulatorExporter::small_signal_core_branch(magnetic, temperature);
    auto material = magnetic.get_core().resolve_material();
    auto tank = Impedance().build_magnetizing_branch_model(magnetic, temperature).tanks.at(0);
    auto [tableMinimum, tableMaximum] = ComplexPermeability().get_frequency_range(material);
    INFO("window " << branch.windowStart << " Hz to " << branch.windowStop << " Hz, anchor scale " << branch.anchorScale);
    CHECK(branch.windowStart >= tableMinimum);
    CHECK(branch.windowStop <= tableMaximum);
    CHECK(branch.windowStop > 10 * branch.windowStart);
    CHECK_THAT(branch.anchorScale, Catch::Matchers::WithinRel(1.0, 0.05));
    for (size_t index = 0; index < branch.frequencies.size(); ++index) {
        double frequency = branch.frequencies[index];
        auto [real, imaginary] = ComplexPermeability().get_tabulated_complex_permeability(material, frequency);
        std::complex<double> mu(real, -imaginary);
        auto z = std::complex<double>(0, 2 * std::numbers::pi * frequency * tank.inductance) * mu / (1.0 + mu * tank.gapReluctanceRatio) * branch.anchorScale;
        INFO("f " << frequency << " Hz: mu' " << real << ", mu'' " << imaginary);
        CHECK_THAT(branch.seriesResistances[index], Catch::Matchers::WithinRel(z.real(), 1e-9));
        CHECK_THAT(branch.inductances[index], Catch::Matchers::WithinRel(z.imag() / (2 * std::numbers::pi * frequency), 1e-9));
    }
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    CHECK(network.plan.source == CoreLossNetworkSource::COMPLEX_PERMEABILITY);
    CHECK(network.plan.status == CoreLossNetworkStatus::FITTED);
    CHECK(network.windowStart == branch.windowStart);
    CHECK(network.windowStop == branch.windowStop);
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));
    auto errors = CircuitSimulatorExporter::core_shunt_network_errors(network, branch.frequencies, branch.seriesResistances, branch.magnetizingInductance, branch.inductances);
    INFO("mean R_s error " << 100 * errors.meanResistanceError << " %, worst L error " << 100 * errors.worstReactanceError << " %");
    CHECK(errors.meanResistanceError <= 0.10);
    CHECK(errors.worstReactanceError <= 0.05);
    auto ngspice = CircuitSimulatorExporterNgspiceModel().export_magnetic_as_subcircuit(magnetic, 100000, temperature);
    CHECK_THAT(ngspice, Catch::Matchers::ContainsSubstring("(CoreLossNetworkSource::COMPLEX_PERMEABILITY, CoreLossNetworkStatus::FITTED, material 3C97)"));
}

TEST_CASE("Small-signal core network: a ferrite's window ends before mu' rises towards its resonance", "[circuit][export][core-losses][abt-2522]") {
    // 3C97's mu' rises from 3186 at 100 kHz to 4246 at 1 MHz and changes sign above 2.2 MHz. An RL(C) network in
    // parallel with Lmag cannot raise the inductance, so with a residual gap (the core carries the whole reluctance)
    // the window stops where the branch inductance first exceeds its start value by the 5 % tolerance.
    auto magnetic = make_wound("ETD 39", OpenMagneticsTesting::get_residual_gap(), 20, "3C97");
    auto branch = CircuitSimulatorExporter::small_signal_core_branch(magnetic, temperature);
    INFO("window " << branch.windowStart << " Hz to " << branch.windowStop << " Hz");
    CHECK(branch.windowStop < 1e6);
    for (auto inductance : branch.inductances) {
        CHECK(inductance <= 1.05 * branch.inductances.front());
    }
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));
}

TEST_CASE("Core-loss network: a material without tabulated complex permeability takes its network from its Magnetics square law, with its typed source", "[circuit][export][core-losses][abt-2522]") {
    // Agent 5's test (2026-11-25) asserted NO_SMALL_SIGNAL_DATA for this design; Alf's design of 2026-11-26 gives a
    // material without small-signal data a network from its loss formula. Same design (T 40/24/16, 30 turns, Kool Mu 60):
    // its Magnetics flux exponent is within 0.05 of 2, so the network is a square law and needs no flux.
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "Kool Mµ 60");
    REQUIRE(!magnetic.get_core().resolve_material().get_permeability().get_complex());
    CHECK(!CircuitSimulatorExporter::has_small_signal_core_data(magnetic));
    CHECK_THROWS_AS(CircuitSimulatorExporter::small_signal_core_branch(magnetic, temperature), MaterialDataMissingException);
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    CHECK(network.plan.source == CoreLossNetworkSource::MAGNETICS_SQUARE_LAW);
    CHECK(network.plan.status == CoreLossNetworkStatus::FITTED);
    CHECK(!network.coefficients.empty());
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));
    CoreShuntNetwork forged = network;
    forged.coefficients = {1.0, 1.0, 1e-3};
    CHECK_THROWS_AS(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, forged), CalculationException);
    const std::string statusLine = "(CoreLossNetworkSource::MAGNETICS_SQUARE_LAW, CoreLossNetworkStatus::FITTED, material Kool Mµ 60)";
    for (auto dialect : {CircuitSimulatorExporterModels::NGSPICE, CircuitSimulatorExporterModels::LTSPICE}) {
        auto netlist = CircuitSimulatorExporter(dialect).export_magnetic_as_subcircuit(magnetic, 100000, temperature);
        CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring(statusLine));
        CHECK(netlist.find("Rcore") != std::string::npos);
    }
    auto nl5 = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NL5).export_magnetic_as_subcircuit(magnetic, 100000, temperature);
    CHECK_THAT(nl5, Catch::Matchers::ContainsSubstring(statusLine));
    CHECK_THAT(nl5, Catch::Matchers::ContainsSubstring("BehaviouralCoreLossStatus::UNSUPPORTED_BY_SIMULATOR"));
    CHECK(nl5.find("Rcore") != std::string::npos);
}

// ---------------------------------------------------------------------------------------------------------------
// ABT #2522, Alf's decisions of 2026-11-26: the core-loss reference flux (no default), the one-frequency loss factor,
// the exact eddy networks, and the behavioural element that NL5 cannot carry.
namespace {

OperatingPoint sinusoidal_operating_point(const OpenMagnetics::Magnetic& magnetic, double frequency, double currentPeakToPeak, double dcCurrent = 0) {
    double inductance = resolve_dimensional_values(MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(magnetic).get_magnetizing_inductance());
    return OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency, inductance, temperature, WaveformLabel::SINUSOIDAL, currentPeakToPeak, 0.5, dcCurrent)
        .get_operating_points()[0];
}

// MKF's volumetric core loss (W/m3) of `model` for the sinusoidal current whose flux, as MKF computes it, has an AC peak
// of fluxDensityPeak at f (the loss-factor model prices the magnetizing current, so the excitation carries MKF's own
// flux density and magnetizing current). The current is scaled from MKF's flux at 1 A peak-to-peak (a linear core at
// these fluxes); the flux of the scaled point is returned with the loss, so the comparison is at MKF's own flux.
std::pair<double, double> mkf_volumetric_losses_for_flux(const OpenMagnetics::Magnetic& magnetic, CoreLossesModels model, double frequency, double fluxDensityPeak) {
    auto acPeak = [&](double currentPeakToPeak) {
        OperatingPoint operatingPoint = sinusoidal_operating_point(magnetic, frequency, currentPeakToPeak);
        auto [inductanceOutput, fluxDensity] = MagnetizingInductance().calculate_inductance_and_magnetic_flux_density(magnetic, &operatingPoint);
        auto excitation = operatingPoint.get_excitations_per_winding()[0];
        excitation.set_magnetic_flux_density(fluxDensity);
        excitation.set_magnetizing_current(excitation.get_current().value());
        return std::pair{fluxDensity.get_processed()->get_peak().value() - fluxDensity.get_processed()->get_offset(), excitation};
    };
    double perAmpere = acPeak(1.0).first;
    auto [flux, excitation] = acPeak(fluxDensityPeak / perAmpere);
    auto losses = CoreLossesModel::factory(model)->get_core_losses(magnetic.get_core(), excitation, temperature);
    return {losses.get_volumetric_losses().value(), flux};
}

// The core loss of an exported ngspice subcircuit (one winding) under a sinusoidal flux of about fluxDensityPeak at f:
// mean of v(magnetizing node, P1-) times the drive current over the last of 8 periods (Lmag is lossless, so that is the
// power of the core network and the behavioural element). Returns {volumetric loss W/m3, the simulated B peak T}.
std::pair<double, double> ngspice_core_volumetric_losses(const OpenMagnetics::Magnetic& magnetic, const std::string& subcircuit, double frequency, double fluxDensityPeak) {
    auto core = magnetic.get_core();
    auto effective = core.get_processed_description()->get_effective_parameters();
    double numberTurns = static_cast<double>(magnetic.get_coil().get_functional_description()[0].get_number_turns());
    double omega = 2 * std::numbers::pi * frequency;
    double voltagePeak = fluxDensityPeak * numberTurns * effective.get_effective_area() * omega;
    std::string name = subcircuit.substr(subcircuit.find(".subckt ") + 8);
    name = name.substr(0, name.find_first_of(" \n"));
    const size_t periods = 8;
    const size_t pointsPerPeriod = 400;
    double period = 1 / frequency;
    std::string deck = "* ABT #2522 core-loss check\n" + subcircuit + "\n";
    deck += "Vdrive in 0 SIN(0 " + std::to_string(voltagePeak) + " " + std::to_string(frequency) + " 0 0 90)\n";
    deck += "X1 in 0 " + name + "\n";
    deck += ".options reltol=1e-5\n";
    // std::to_string prints 6 decimals: a 25 ns step would read "0.000000" (ngspice then never ends). Full precision.
    auto exact = [](double value) { std::ostringstream text; text << std::setprecision(17) << value; return text.str(); };
    // UIC: start from zero inductor currents and a zero flux node. Without it ngspice solves the DC point at t = 0, where the
    // cosine drive is at its peak and Lmag is a short: Vpk / Rdc (hundreds of A) then stays in the inductor for the whole run
    // (L/R >> 8 periods), its Rdc drop offsets the magnetizing node by -Vpk and the power integral reads that DC term.
    deck += ".tran " + exact(period / pointsPerPeriod) + " " + exact(periods * period) + " 0 " + exact(period / pointsPerPeriod) + " uic\n";
    deck += ".end\n";
    INFO("deck:\n" << deck);
    auto result = Kirchhoff::run_ngspice_in_process(deck);
    INFO("ngspice error: " << result.error);
    REQUIRE(result.success);
    auto find = [&](std::initializer_list<const char*> names) {
        for (auto vectorName : names) {
            auto it = result.vectors.find(vectorName);
            if (it != result.vectors.end()) return it->second;
        }
        std::string available;
        for (const auto& [vectorName, samples] : result.vectors) available += vectorName + " ";
        INFO("vectors: " << available);
        FAIL("vector not found");
        return std::vector<double>{};
    };
    auto time = result.time;  // the runner returns the time axis apart from the vectors
    auto node = find({"x1.node_r_lmag_1", "v(x1.node_r_lmag_1)"});
    auto current = find({"vdrive#branch", "i(vdrive)"});
    REQUIRE(time.size() == node.size());
    REQUIRE(time.size() == current.size());
    double start = (periods - 1) * period;
    double energy = 0;
    double voltageMaximum = 0;
    for (size_t i = 1; i < time.size(); ++i) {
        if (time[i - 1] < start) continue;
        double dt = time[i] - time[i - 1];
        double p0 = node[i - 1] * -current[i - 1];
        double p1 = node[i] * -current[i];
        energy += 0.5 * (p0 + p1) * dt;
        voltageMaximum = std::max(voltageMaximum, std::fabs(node[i]));
    }
    double power = energy / period;
    double simulatedFlux = voltageMaximum / (omega * numberTurns * effective.get_effective_area());
    return {power / effective.get_effective_volume(), simulatedFlux};
}

}  // namespace

TEST_CASE("Core-loss reference flux: a Magnetics law far from B^2 needs the design's flux, and never takes a default", "[circuit][export][core-losses][abt-2522]") {
    // Kool Mu MAX 60: Magnetics b = 2.072, |b - 2| > 0.05, so R_s depends on B: without an operating point or a flux
    // the export throws MISSING_CORE_LOSS_REFERENCE_FLUX (Alf, 2026-11-26: no global default).
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "Kool Mµ MAX 60");
    try {
        CircuitSimulatorExporter::core_loss_network_plan(magnetic);
        FAIL("the plan of a non-square Magnetics law was built without a reference flux");
    }
    catch (const MissingCoreLossReferenceFluxException& error) {
        CHECK(error.code() == ErrorCode::MISSING_CORE_LOSS_REFERENCE_FLUX);
    }
    CHECK_THROWS_AS(CircuitSimulatorExporter(CircuitSimulatorExporterModels::NGSPICE).export_magnetic_as_subcircuit(magnetic, 100000, temperature),
                    MissingCoreLossReferenceFluxException);

    auto operatingPoint = sinusoidal_operating_point(magnetic, 100000, 2.0);
    auto reference = CircuitSimulatorExporter::core_loss_reference_flux(magnetic, operatingPoint, std::nullopt);
    REQUIRE(reference);
    CHECK(reference->origin == CoreLossReferenceFluxOrigin::OPERATING_POINT);
    OperatingPoint evaluated = operatingPoint;
    auto flux = MagnetizingInductance().calculate_inductance_and_magnetic_flux_density(magnetic, &evaluated).second;
    CHECK_THAT(reference->magneticFluxDensityAcPeak, Catch::Matchers::WithinRel(flux.get_processed()->get_peak().value() - flux.get_processed()->get_offset(), 1e-12));
    CHECK_THAT(reference->frequency.value(), Catch::Matchers::WithinRel(100000.0, 1e-12));

    auto plan = CircuitSimulatorExporter::core_loss_network_plan(magnetic, reference);
    CHECK(plan.source == CoreLossNetworkSource::MAGNETICS_AT_REFERENCE_FLUX);
    CHECK(plan.referenceFluxDensity.value() == reference->magneticFluxDensityAcPeak);
    // R_s at the reference flux carries MKF's Magnetics loss there: the branch is its parallel inductance L_p = N^2 / R' in
    // parallel with R_p = (w B N A_e)^2 / (2 P_v V_e), the resistor that dissipates P_v V_e at the flux, so
    // R_s = Re(j w L_p || R_p) exactly (Alf, 2026-11-27, reluctance-form target; it asserted the low-loss
    // R_s = 2 P_v V_e L^2 / (B N A_e)^2 before). L_p is read from the branch (the causal R', Lmag at the window start), so
    // the assertion checks that the branch's parallel conductance is 1 / R_p. The design is unchanged.
    auto branch = CircuitSimulatorExporter::core_loss_branch(magnetic, temperature, plan);
    auto effective = magnetic.get_core().get_processed_description()->get_effective_parameters();
    double B = reference->magneticFluxDensityAcPeak;
    for (size_t i = 0; i < branch.frequencies.size(); ++i) {
        double pv = CoreLossesProprietaryModel::get_volumetric_losses_parts(magnetic.get_core().resolve_material(), branch.frequencies[i], B, B).total;
        double w = 2 * std::numbers::pi * branch.frequencies[i];
        double parallelResistance = std::pow(w * B * 30 * effective.get_effective_area(), 2) / (2 * pv * effective.get_effective_volume());
        auto admittance = 1.0 / std::complex<double>(branch.seriesResistances[i], w * branch.inductances[i]);
        double parallelInductance = -1.0 / (w * admittance.imag());
        auto expected = 1.0 / (1.0 / std::complex<double>(0, w * parallelInductance) + 1.0 / parallelResistance);
        CHECK_THAT(branch.seriesResistances[i], Catch::Matchers::WithinRel(expected.real(), 1e-9));
    }
    auto netlist = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NGSPICE).export_magnetic_as_subcircuit(magnetic, 100000, temperature, std::nullopt, std::nullopt,
                                                                                                                   CircuitSimulatorExporterCurveFittingModes::LADDER, operatingPoint);
    CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring("CoreLossReferenceFluxOrigin::OPERATING_POINT"));
    CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring("CoreLossNetworkSource::MAGNETICS_AT_REFERENCE_FLUX"));
    CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring("at 10 mT"));
    CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring("DC bias B_dc"));

    auto caller = CircuitSimulatorExporter::core_loss_reference_flux(magnetic, std::nullopt, 0.08);
    CHECK(caller->origin == CoreLossReferenceFluxOrigin::CALLER);
    CHECK(caller->magneticFluxDensityAcPeak == 0.08);
    auto byCaller = CircuitSimulatorExporter(CircuitSimulatorExporterModels::LTSPICE).export_magnetic_as_subcircuit(magnetic, 100000, temperature, std::nullopt, std::nullopt,
                                                                                                                  CircuitSimulatorExporterCurveFittingModes::LADDER, std::nullopt, 0.08);
    CHECK_THAT(byCaller, Catch::Matchers::ContainsSubstring("CoreLossReferenceFluxOrigin::CALLER"));
    CHECK_THROWS_AS(CircuitSimulatorExporter::core_loss_reference_flux(magnetic, operatingPoint, 0.08), InvalidInputException);
    CHECK_THROWS_AS(CircuitSimulatorExporter::core_loss_reference_flux(magnetic, std::nullopt, -0.08), InvalidInputException);
}

TEST_CASE("Core-loss reference flux: a line-cycle operating point gives the switching ripple at the line-current peak", "[circuit][export][core-losses][abt-2522]") {
    // Alf, 2026-11-26: for a line-frequency operating point (an active front end's 50 Hz line current with its switching
    // ripple) the reference is half the switching ripple's peak-to-peak flux at the line-current peak, at the DC-biased
    // permeability, at that cycle's switching frequency; not the line envelope. Kool Mu MAX 60, T 40/24/16, 30 turns
    // (the reference-flux test's design), carrying one 50 Hz period of a 4 A peak sine with a 1 A peak-to-peak triangular
    // ripple in each of its 256 cycles (12.8 kHz), 16384 samples.
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "Kool Mµ MAX 60");
    const double lineFrequency = 50;
    const size_t samples = 16384;
    const size_t samplesPerCycle = 64;
    json time = json::array(), data = json::array();
    for (size_t k = 0; k < samples; ++k) {
        double instant = static_cast<double>(k) / (static_cast<double>(samples) * lineFrequency);
        double phase = static_cast<double>(k % samplesPerCycle) / static_cast<double>(samplesPerCycle);
        time.push_back(instant);
        data.push_back(4.0 * std::sin(2 * std::numbers::pi * lineFrequency * instant) + 1.0 * (phase < 0.5 ? -0.5 + 2 * phase : 1.5 - 2 * phase));
    }
    OperatingPoint operatingPoint(json{{"name", "active front end"}, {"conditions", {{"ambientTemperature", temperature}}},
                                       {"excitationsPerWinding", {{{"name", "Primary"}, {"frequency", lineFrequency},
                                                                   {"current", {{"waveform", {{"time", time}, {"data", data}}}}}}}}});
    auto reference = CircuitSimulatorExporter::core_loss_reference_flux(magnetic, operatingPoint, std::nullopt);
    REQUIRE(reference);
    CHECK(reference->origin == CoreLossReferenceFluxOrigin::OPERATING_POINT);
    REQUIRE(reference->lineFrequency);
    CHECK(reference->lineFrequency.value() == lineFrequency);
    CHECK_THAT(reference->frequency.value(), Catch::Matchers::WithinRel(lineFrequency * samples / samplesPerCycle, 1e-6));

    // MKF's flux for the operating point; the switching cycle at the line-current peak (samples 4064-4127, the cycle that
    // holds the sine's crest at sample 4096) and the whole record's AC amplitude (the line envelope, the old reference).
    OperatingPoint evaluated = operatingPoint;
    auto flux = MagnetizingInductance().calculate_inductance_and_magnetic_flux_density(magnetic, &evaluated).second;
    auto fluxData = flux.get_waveform()->get_data();
    REQUIRE(fluxData.size() >= samples);
    size_t crest = samples / 4;
    size_t cycleStart = crest - crest % samplesPerCycle;
    auto [cycleMinimum, cycleMaximum] = std::minmax_element(fluxData.begin() + static_cast<std::ptrdiff_t>(cycleStart),
                                                            fluxData.begin() + static_cast<std::ptrdiff_t>(cycleStart + samplesPerCycle + 1));
    double rippleHalfPeakToPeak = (*cycleMaximum - *cycleMinimum) / 2;
    double envelope = flux.get_processed()->get_peak().value() - flux.get_processed()->get_offset();
    INFO("reference " << reference->magneticFluxDensityAcPeak * 1000 << " mT at " << reference->frequency.value() << " Hz, DC bias " <<
         reference->magneticFluxDensityDcBias.value() * 1000 << " mT; ripple at the crest " << rippleHalfPeakToPeak * 1000 << " mT, line envelope " << envelope * 1000 << " mT");
    CHECK_THAT(reference->magneticFluxDensityAcPeak, Catch::Matchers::WithinRel(rippleHalfPeakToPeak, 0.02));
    CHECK(reference->magneticFluxDensityAcPeak < 0.2 * envelope);
    CHECK_THAT(reference->magneticFluxDensityDcBias.value(), Catch::Matchers::WithinRel((*cycleMaximum + *cycleMinimum) / 2, 0.02));

    auto netlist = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NGSPICE).export_magnetic_as_subcircuit(magnetic, 100000, temperature, std::nullopt, std::nullopt,
                                                                                                                   CircuitSimulatorExporterCurveFittingModes::LADDER, operatingPoint);
    CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring("line-cycle operating point: switching ripple (half peak-to-peak) at the line-current peak, switching frequency 12800"));
    CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring("line frequency 50"));
}

TEST_CASE("Core-loss network: a square law needs no flux, and uses the design's when given", "[circuit][export][core-losses][abt-2522]") {
    // Kool Mu 60: Magnetics b = 1.988. Without a reference R_s is read at 1 T (b taken as 2, stated); with one at its flux.
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "Kool Mµ 60");
    auto plan = CircuitSimulatorExporter::core_loss_network_plan(magnetic);
    CHECK(plan.source == CoreLossNetworkSource::MAGNETICS_SQUARE_LAW);
    CHECK(plan.referenceFluxDensity.value() == 1.0);
    CHECK(!plan.reference);
    auto reference = CircuitSimulatorExporter::core_loss_reference_flux(magnetic, std::nullopt, 0.05);
    auto withReference = CircuitSimulatorExporter::core_loss_network_plan(magnetic, reference);
    CHECK(withReference.referenceFluxDensity.value() == 0.05);
    auto netlist = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NGSPICE).export_magnetic_as_subcircuit(magnetic, 100000, temperature);
    CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring("Core-loss reference flux: none given"));
    CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring("the law taken as exactly B^2"));
}

TEST_CASE("Core-loss network: POCO's eddy term is an exact, flux-free network and its hysteresis term the behavioural element", "[circuit][export][core-losses][abt-2522]") {
    // NPF 60 (POCO a (10B)^b f + c (10 B f/1000)^2 in mW/cm3): the eddy term 0.1 c B^2 f^2 W/m3 gives R_s = 0.2 c f^2 V_e L^2/(N A_e)^2,
    // independent of B; the hysteresis term is an exact power law in B, so neither needs a flux for its coefficients.
    // The element's sign(V) smoothing voltage V0 does (Alf, 2026-11-26: 1 % of the design's peak winding voltage), so an
    // export that emits the element without a flux throws MISSING_CORE_LOSS_REFERENCE_FLUX.
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "NPF 60");
    auto plan = CircuitSimulatorExporter::core_loss_network_plan(magnetic);
    REQUIRE(plan.source == CoreLossNetworkSource::POCO_EDDY);
    auto branch = CircuitSimulatorExporter::core_loss_branch(magnetic, temperature, plan);
    auto effective = magnetic.get_core().get_processed_description()->get_effective_parameters();
    double c = 0;
    const auto volumetricLosses = magnetic.get_core().resolve_material().get_volumetric_losses();
    for (const auto& entry : volumetricLosses.at("default")) {
        if (std::holds_alternative<CoreLossesMethodData>(entry) && std::get<CoreLossesMethodData>(entry).get_method() == VolumetricCoreLossesMethodType::POCO) {
            c = std::get<CoreLossesMethodData>(entry).get_c().value();
        }
    }
    REQUIRE(c > 0);
    // The eddy term is one constant resistor in parallel with Lmag: N^2 A_e^2 w^2 B^2 / (2 R_p) = 0.1 c B^2 f^2 V_e gives
    // R_p = (2 pi N A_e)^2 / (0.2 c V_e), and the branch's series resistance is exactly R_s = Re(j w Lmag || R_p) (Alf, 2026-11-27,
    // reluctance-form target; it asserted the low-loss R_s = (w Lmag)^2 / R_p before). The design is unchanged.
    double eddyResistance = std::pow(2 * std::numbers::pi * 30 * effective.get_effective_area(), 2) / (0.2 * c * effective.get_effective_volume());
    for (size_t i = 0; i < branch.frequencies.size(); ++i) {
        double w = 2 * std::numbers::pi * branch.frequencies[i];
        auto z = 1.0 / (1.0 / std::complex<double>(0, w * branch.magnetizingInductance) + 1.0 / eddyResistance);
        CHECK_THAT(branch.seriesResistances[i], Catch::Matchers::WithinRel(z.real(), 1e-9));
    }
    auto hysteresis = CircuitSimulatorExporter::calculate_gse_core_loss_params(magnetic, 100000, temperature, GseCoreLossPart::HYSTERESIS);
    CHECK(hysteresis.is_valid());
    CHECK(!hysteresis.smoothingVoltage);
    try {
        CircuitSimulatorExporter::calculate_core_loss_model(magnetic, 100000, temperature, CoreLossTopology::ROSANO);
        FAIL("the behavioural element was planned without a flux for its smoothing voltage");
    }
    catch (const MissingCoreLossReferenceFluxException& error) {
        CHECK(error.code() == ErrorCode::MISSING_CORE_LOSS_REFERENCE_FLUX);
    }
    auto model = CircuitSimulatorExporter::calculate_core_loss_model(magnetic, 100000, temperature, CoreLossTopology::ROSANO,
                                                                     CircuitSimulatorExporter::core_loss_reference_flux(magnetic, std::nullopt, 0.05));
    CHECK(model.emitNetwork);
    CHECK(model.behaviouralStatus == BehaviouralCoreLossStatus::HYSTERESIS_PART);
    CHECK(model.behavioural.part == GseCoreLossPart::HYSTERESIS);
    CHECK(model.behavioural.method == VolumetricCoreLossesMethodType::POCO);
    CHECK_THAT(model.behavioural.alpha, Catch::Matchers::WithinRel(1.0, 1e-6));
    REQUIRE(model.behavioural.smoothingVoltage);
    CHECK_THAT(model.behavioural.smoothingVoltage.value(), Catch::Matchers::WithinRel(0.01 * 30 * effective.get_effective_area() * 2 * std::numbers::pi * 100000 * 0.05, 1e-12));
    auto nl5 = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NL5).export_magnetic_as_subcircuit(magnetic, 100000, temperature);
    CHECK_THAT(nl5, Catch::Matchers::ContainsSubstring("BehaviouralCoreLossStatus::UNSUPPORTED_BY_SIMULATOR"));
    CHECK_THAT(nl5, Catch::Matchers::ContainsSubstring("the hysteresis part is missing"));
}

TEST_CASE("Core-loss network: the Micrometals hysteresis term is not a power law in B and needs the design's flux", "[circuit][export][core-losses][abt-2522]") {
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "Mix 52");
    REQUIRE(!CircuitSimulatorExporter::has_small_signal_core_data(magnetic));
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    CHECK(network.plan.source == CoreLossNetworkSource::MICROMETALS_EDDY);
    CHECK_THROWS_AS(CircuitSimulatorExporter::calculate_core_loss_model(magnetic, 100000, temperature, CoreLossTopology::ROSANO), MissingCoreLossReferenceFluxException);
    // Since the element's smoothing voltage V0 needs a flux for every material (Alf, 2026-11-26), the model throws for POCO's
    // exact power law too; the element's own coefficients are where the Micrometals form differs: they need the flux.
    CHECK_THROWS_AS(CircuitSimulatorExporter::calculate_gse_core_loss_params(magnetic, 100000, temperature, GseCoreLossPart::HYSTERESIS), MissingCoreLossReferenceFluxException);
    auto reference = CircuitSimulatorExporter::core_loss_reference_flux(magnetic, std::nullopt, 0.05);
    auto model = CircuitSimulatorExporter::calculate_core_loss_model(magnetic, 100000, temperature, CoreLossTopology::ROSANO, reference);
    CHECK(model.behaviouralStatus == BehaviouralCoreLossStatus::HYSTERESIS_PART);
    CHECK(model.behavioural.referenceFluxDensity == 0.05);
}

TEST_CASE("Core-loss network: a loss factor at one frequency is one parallel resistor matching its loss there", "[circuit][export][core-losses][abt-2522]") {
    // 3E25: loss factor at 100 kHz only, no other loss form (Alf, 2026-11-26: FITTED_ONE_FREQUENCY, valid near 100 kHz).
    auto magnetic = make_wound("T 40/24/16", json::array(), 10, "3E25");
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    REQUIRE(network.plan.status == CoreLossNetworkStatus::FITTED_ONE_FREQUENCY);
    CHECK(network.plan.source == CoreLossNetworkSource::LOSS_FACTOR);
    REQUIRE(network.coefficients.size() == 1);
    CHECK(network.windowStart == 100000);
    auto branch = CircuitSimulatorExporter::core_loss_branch(magnetic, temperature, network.plan);
    std::complex<double> lmag(0, 2 * std::numbers::pi * 100000 * branch.magnetizingInductance);
    std::complex<double> rp(network.coefficients[0], 0);
    auto z = lmag * rp / (lmag + rp);
    CHECK_THAT(z.real(), Catch::Matchers::WithinRel(branch.seriesResistances[0], 1e-9));
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));
    CoreShuntNetwork forged = network;
    forged.coefficients = {network.coefficients[0] * 1.01};
    CHECK_THROWS_AS(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, forged), CalculationException);
    auto netlist = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NGSPICE).export_magnetic_as_subcircuit(magnetic, 100000, temperature);
    CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring("Rcore_p Node_R_Lmag_1 P1-"));
    CHECK_THAT(netlist, Catch::Matchers::ContainsSubstring("valid near that frequency only"));
    auto nl5 = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NL5).export_magnetic_as_subcircuit(magnetic, 100000, temperature);
    CHECK_THAT(nl5, Catch::Matchers::ContainsSubstring("Rcore_p"));
}

TEST_CASE("Core-loss network: Roshen coefficients alone are an unsupported loss form, with its typed status", "[circuit][export][core-losses][abt-2522]") {
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "DN150H");
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    CHECK(network.plan.source == CoreLossNetworkSource::NONE);
    CHECK(network.plan.status == CoreLossNetworkStatus::UNSUPPORTED_LOSS_FORM);
    CHECK(network.coefficients.empty());
}

TEST_CASE("Core-loss network in ngspice: the simulated core loss follows MKF's at two flux levels, one material per source", "[circuit][export][core-losses][abt-2522][ngspice]") {
    // A sinusoidal voltage at f across the exported subcircuit; the power of the core elements (v of the magnetizing
    // node times the winding current, Lmag being lossless) against MKF's loss model at the simulated flux.
    struct Case { std::string material; int64_t turns; CoreLossesModels model; double frequency; bool needsReference; double tolerance; };
    std::vector<Case> cases = {
        {"NPF 60", 30, CoreLossesModels::PROPRIETARY, 100000, true, 0.10},           // POCO_EDDY network + GSE hysteresis (V0 needs the flux)
        {"Kool Mµ MAX 60", 30, CoreLossesModels::PROPRIETARY, 100000, true, 0.10},   // MAGNETICS_AT_REFERENCE_FLUX
        {"3E25", 10, CoreLossesModels::LOSS_FACTOR, 100000, false, 0.05},             // FITTED_ONE_FREQUENCY
    };
    for (const auto& c : cases) {
        auto magnetic = make_wound("T 40/24/16", json::array(), c.turns, c.material);
        for (double target : {0.02, 0.05}) {
            // Exported at the flux it is driven at, as an operating point would give it: the network's reference flux
            // (Kool Mu MAX) and the behavioural element's smoothing voltage V0 (NPF 60's alpha = 1 hysteresis) need one.
            double referenceFlux = target;
            std::optional<double> flux = c.needsReference ? std::optional<double>(referenceFlux) : std::nullopt;
            auto subcircuit = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NGSPICE).export_magnetic_as_subcircuit(
                magnetic, c.frequency, temperature, std::nullopt, std::nullopt, CircuitSimulatorExporterCurveFittingModes::LADDER, std::nullopt, flux);
            auto [simulated, simulatedFlux] = ngspice_core_volumetric_losses(magnetic, subcircuit, c.frequency, target);
            auto [mkfLosses, mkfFlux] = mkf_volumetric_losses_for_flux(magnetic, c.model, c.frequency, simulatedFlux);
            INFO("MKF's flux " << mkfFlux * 1000 << " mT");
            CHECK_THAT(mkfFlux, Catch::Matchers::WithinRel(simulatedFlux, 1e-3));
            double expected = mkfLosses;
            if (c.material == "NPF 60") {
                // The loss the sign(V) smoothing removes (Alf, 2026-11-26: under 1 %): the element's cycle-average under the
                // sinusoid it was set for, V = V_pk cos t, lambda ~ sin t, with V0 against the exact |V|^alpha.
                auto model = CircuitSimulatorExporter::calculate_core_loss_model(magnetic, c.frequency, temperature, CoreLossTopology::ROSANO,
                                                                                 CircuitSimulatorExporter::core_loss_reference_flux(magnetic, std::nullopt, referenceFlux));
                REQUIRE(model.behaviouralStatus == BehaviouralCoreLossStatus::HYSTERESIS_PART);
                const auto& gse = model.behavioural;
                REQUIRE(gse.smoothingVoltage);
                CHECK_THAT(gse.smoothingVoltage.value(), Catch::Matchers::WithinRel(0.01 * 30 * magnetic.get_core().get_processed_description()->get_effective_parameters().get_effective_area() *
                                                                                    2 * std::numbers::pi * c.frequency * referenceFlux, 1e-12));
                CHECK_THAT(subcircuit, Catch::Matchers::ContainsSubstring("V/sqrt(V^2+V0^2): V0="));
                double v0 = gse.smoothingVoltage.value() / gse.referencePeakVoltage.value();
                double smoothed = 0, exact = 0;
                for (size_t i = 0; i < 200000; ++i) {
                    double t = (i + 0.5) * 2 * std::numbers::pi / 200000;
                    double v = std::cos(t);
                    double flux = std::pow(std::fabs(std::sin(t)), gse.beta - gse.alpha);
                    smoothed += v * v * std::pow(v * v + v0 * v0, (gse.alpha - 2) / 2) * flux;
                    exact += std::pow(std::fabs(v), gse.alpha) * flux;
                }
                INFO("alpha " << gse.alpha << " beta " << gse.beta << ": the smoothing removes " << 100 * (1 - smoothed / exact) << " % of the element's loss");
                CHECK(1 - smoothed / exact < 0.01);
                CHECK(1 - smoothed / exact > 0);
            }
            if (c.material == "Kool Mµ MAX 60") {
                // The network is linear: its loss is MKF's at B_ref scaled by (B/B_ref)^2, i.e. MKF's times (B/B_ref)^(2-b).
                double b = CircuitSimulatorExporter::core_loss_network_plan(magnetic, CircuitSimulatorExporter::core_loss_reference_flux(magnetic, std::nullopt, referenceFlux)).maximumFluxExponent;
                expected *= std::pow(simulatedFlux / referenceFlux, 2 - b);
            }
            INFO(c.material << " at " << simulatedFlux * 1000 << " mT: ngspice " << simulated << " W/m3, MKF " << expected << " W/m3, ratio " << simulated / expected);
            CHECK(std::fabs(simulated / expected - 1) <= c.tolerance);
        }
    }
}

TEST_CASE("Core-loss network target, reluctance form: a loss in f^2 at fixed flux is one constant resistor in parallel with Lmag", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision of 2026-11-27: the loss at fixed flux sets the branch's imaginary reluctance, R'' = 2 P_v V_e / (w (B A_e)^2),
    // and Kramers-Kronig in its local power-law form acts on the reluctance, dR'/d ln w = q cot(q pi/2) R''. A loss exactly in
    // f^2 (q = 1) leaves R' constant: the branch is j w Lmag || R_p with R_p = (w Lmag)^2 / R_s,in at every frequency, however
    // low the quality factor. Before, the series-form target asked Lmag || network for L_t = Lmag at Q = 3.87 (Somaloy 110i 5P
    // at 200 kHz), which no RL network reaches (>= 6.25 % error). NPF 60 on T 40/24/16, 30 turns (the POCO test's design),
    // with a forged R_s,in = k f^2 whose Q falls to 2 at the window's top.
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "NPF 60");
    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    double inductance = resolve_dimensional_values(MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(core, coil).get_magnetizing_inductance());
    auto frequencies = logarithmic_spaced_array(1000, 300000, 20);
    double topAngular = 2 * std::numbers::pi * frequencies.back();
    double parallelResistance = 2 * topAngular * inductance;  // Q = R_p / (w Lmag) = 2 at the top
    std::vector<double> seriesInput;
    for (auto frequency : frequencies) {
        double w = 2 * std::numbers::pi * frequency;
        seriesInput.push_back(w * w * inductance * inductance / parallelResistance);
    }
    auto target = CircuitSimulatorExporter::core_network_target_branch(magnetic, frequencies, seriesInput, inductance, temperature);
    REQUIRE(target.seriesResistances.size() == frequencies.size());
    for (size_t i = 0; i < frequencies.size(); ++i) {
        double w = 2 * std::numbers::pi * frequencies[i];
        auto z = 1.0 / (1.0 / std::complex<double>(0, w * inductance) + 1.0 / parallelResistance);
        INFO(frequencies[i] << " Hz");
        CHECK_THAT(target.seriesResistances[i], Catch::Matchers::WithinRel(z.real(), 1e-9));
        CHECK_THAT(target.inductances[i], Catch::Matchers::WithinRel(z.imag() / w, 1e-9));
    }
    CHECK(target.inductances.back() < 0.85 * inductance);  // Q = 2: Lmag / (1 + 1/4) at the top; the series form kept Lmag

    // The material's own POCO eddy branch is the same constant resistor: the eddy term 0.1 c B^2 f^2 W/m3 (B peak) dissipated by
    // R_p across V_peak = w N A_e B, (w N A_e B)^2 / (2 R_p) = 0.1 c B^2 f^2 V_e, gives R_p = (2 pi N A_e)^2 / (0.2 c V_e); the
    // fitted network reproduces it (DC limit: j w Lmag; window top: R_p in parallel with Lmag).
    auto plan = CircuitSimulatorExporter::core_loss_network_plan(magnetic);
    REQUIRE(plan.source == CoreLossNetworkSource::POCO_EDDY);
    auto branch = CircuitSimulatorExporter::core_loss_branch(magnetic, temperature, plan);
    auto effective = magnetic.get_core().get_processed_description()->get_effective_parameters();
    double c = 0;
    const auto volumetricLosses = magnetic.get_core().resolve_material().get_volumetric_losses();
    for (const auto& entry : volumetricLosses.at("default")) {
        if (std::holds_alternative<CoreLossesMethodData>(entry) && std::get<CoreLossesMethodData>(entry).get_method() == VolumetricCoreLossesMethodType::POCO) {
            c = std::get<CoreLossesMethodData>(entry).get_c().value();
        }
    }
    REQUIRE(c > 0);
    double eddyResistance = std::pow(2 * std::numbers::pi * 30 * effective.get_effective_area(), 2) / (0.2 * c * effective.get_effective_volume());
    for (size_t i = 0; i < branch.frequencies.size(); ++i) {
        double w = 2 * std::numbers::pi * branch.frequencies[i];
        auto z = 1.0 / (1.0 / std::complex<double>(0, w * branch.magnetizingInductance) + 1.0 / eddyResistance);
        CHECK_THAT(branch.seriesResistances[i], Catch::Matchers::WithinRel(z.real(), 1e-9));
        CHECK_THAT(branch.inductances[i], Catch::Matchers::WithinRel(z.imag() / w, 1e-9));
    }
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));
    auto errors = CircuitSimulatorExporter::core_shunt_network_errors(network, branch.frequencies, branch.seriesResistances,
                                                                      branch.magnetizingInductance, branch.inductances);
    INFO("mean resistance error " << 100 * errors.meanResistanceError << " %, worst inductance error " << 100 * errors.worstReactanceError << " %");
    CHECK(errors.meanResistanceError < 0.01);
    CHECK(errors.worstReactanceError < 0.01);
    auto total = [&](double frequency) {
        double w = 2 * std::numbers::pi * frequency;
        return 1.0 / (1.0 / std::complex<double>(0, w * branch.magnetizingInductance) + 1.0 / CircuitSimulatorExporter::core_shunt_network_impedance(network, frequency));
    };
    double low = branch.frequencies.front() * 1e-3;
    CHECK_THAT(total(low).imag() / (2 * std::numbers::pi * low), Catch::Matchers::WithinRel(branch.magnetizingInductance, 0.01));
    CHECK(total(low).real() < 0.01 * total(low).imag());
}

TEST_CASE("Core-loss network target, reluctance form: a constant-Q loss raises the real reluctance by (2/pi) R'' per neper", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision of 2026-11-27: where R'' is flat (q = 0, R_s,in proportional to f: a hysteresis-like loss of constant Q),
    // dR'/d ln w = (2/pi) R'', so R'/N^2 = 1/Lmag + (2/pi) y ln(f/f0) with y = R''/N^2 = R_s,in / (w Lmag^2); the gap adds a
    // constant to R' and drops out. ETD 39 in 3C97 with a 1 mm gap and 30 turns (the gap-share test's design), Q = 10.
    auto magnetic = make_wound("ETD 39", OpenMagneticsTesting::get_ground_gap(0.001), 30, "3C97");
    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    double inductance = resolve_dimensional_values(MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(core, coil).get_magnetizing_inductance());
    auto frequencies = logarithmic_spaced_array(10000, 1000000, 15);
    const double quality = 10;
    std::vector<double> seriesInput;
    for (auto frequency : frequencies) {
        seriesInput.push_back(2 * std::numbers::pi * frequency * inductance / quality);
    }
    auto target = CircuitSimulatorExporter::core_network_target_branch(magnetic, frequencies, seriesInput, inductance, temperature);
    double y = 1 / (quality * inductance);
    for (size_t i = 0; i < frequencies.size(); ++i) {
        double x = 1 / inductance + (2 / std::numbers::pi) * y * std::log(frequencies[i] / frequencies.front());
        double w = 2 * std::numbers::pi * frequencies[i];
        INFO(frequencies[i] << " Hz");
        CHECK_THAT(target.seriesResistances[i], Catch::Matchers::WithinRel(w * y / (x * x + y * y), 1e-9));
        CHECK_THAT(target.inductances[i], Catch::Matchers::WithinRel(x / (x * x + y * y), 1e-9));
    }
    // |q| >= 2 is outside the power-law relation: throws.
    std::vector<double> steep;
    for (auto frequency : frequencies) {
        steep.push_back(std::pow(frequency / frequencies.front(), 3.5) * seriesInput.front());
    }
    CHECK_THROWS_AS(CircuitSimulatorExporter::core_network_target_branch(magnetic, frequencies, steep, inductance, temperature), CalculationException);
}

TEST_CASE("Core-loss reference flux: a line-cycle record's frequency is its mean cycle frequency, not one quantized cycle's", "[circuit][export][core-losses][abt-2522]") {
    // Alf, 2026-11-27: the reference frequency of a line-cycle operating point is the record's number of switching cycles over
    // their total duration. One cycle's 1 / T_k is quantized by the samples: here 12.5 samples per switching period, so the
    // cycles bounded by sampled valleys last 12 or 13 samples (4 % either side of the mean). The line-cycle test's design
    // (Kool Mu MAX 60, T 40/24/16, 30 turns), a 50 Hz 4 A sine with a 1 A peak-to-peak triangular ripple, 16384 samples.
    auto magnetic = make_wound("T 40/24/16", json::array(), 30, "Kool Mµ MAX 60");
    const double lineFrequency = 50;
    const size_t samples = 16384;
    const double samplesPerCycle = 12.5;
    json time = json::array(), data = json::array();
    for (size_t k = 0; k < samples; ++k) {
        double instant = static_cast<double>(k) / (static_cast<double>(samples) * lineFrequency);
        double phase = std::fmod(static_cast<double>(k) / samplesPerCycle, 1.0);
        time.push_back(instant);
        data.push_back(4.0 * std::sin(2 * std::numbers::pi * lineFrequency * instant) + 1.0 * (phase < 0.5 ? -0.5 + 2 * phase : 1.5 - 2 * phase));
    }
    OperatingPoint operatingPoint(json{{"name", "active front end"}, {"conditions", {{"ambientTemperature", temperature}}},
                                       {"excitationsPerWinding", {{{"name", "Primary"}, {"frequency", lineFrequency},
                                                                   {"current", {{"waveform", {{"time", time}, {"data", data}}}}}}}}});
    auto reference = CircuitSimulatorExporter::core_loss_reference_flux(magnetic, operatingPoint, std::nullopt);
    REQUIRE(reference);
    REQUIRE(reference->lineFrequency);
    double meanFrequency = lineFrequency * static_cast<double>(samples) / samplesPerCycle;
    INFO("reference frequency " << reference->frequency.value() << " Hz, mean " << meanFrequency << " Hz");
    CHECK_THAT(reference->frequency.value(), Catch::Matchers::WithinRel(meanFrequency, 2e-3));
}

namespace {

// The mutual-resistance tests' transformer (TestMutualResistanceExport.cpp, Hmut): ETD 39, residual gap, 20 + 20 turns of
// 3C97, wound. Its Rosano network fit has tied starts on a degenerate twin (R1 and a cell that is a flat resistor over
// the window) and an RLC capacitor near 2e-11 F (ABT #2522, land/a18).
OpenMagnetics::Magnetic make_mutual_resistance_transformer() {
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 39", OpenMagneticsTesting::get_residual_gap(), {20, 20}, 1, "3C97");
    auto coil = magnetic.get_coil();
    coil.wind();
    magnetic.set_coil(coil);
    return magnetic;
}

// Element names the exporters give a Rosano network's coefficients, in coefficient order: SPICE Rcore_s1,
// Rcore_s<k+2>/Lcore_s<k+2>, RLC Rcore/Lcore/Ccore_s<n+2>; NL5 the RLC as _rlc. Every exporter writes R1: it always keeps
// coreNetworkSeriesResistanceResidualShare (1e-6) of the total shunt resistance, so the empty name for an R1 of 0 is not
// reached by a fitted network.
std::vector<std::string> rosano_element_names(const std::vector<double>& coefficients, bool nl5) {
    bool rlcStage = coefficients.size() % 2 == 0;
    size_t numberCells = rlcStage ? (coefficients.size() - 4) / 2 : (coefficients.size() - 1) / 2;
    std::vector<std::string> names{coefficients[0] > 0 ? "Rcore_s1" : ""};
    for (size_t cell = 0; cell < numberCells; ++cell) {
        names.push_back("Rcore_s" + std::to_string(cell + 2));
        names.push_back("Lcore_s" + std::to_string(cell + 2));
    }
    if (rlcStage) {
        std::string stage = nl5 ? "rlc" : "s" + std::to_string(numberCells + 2);
        names.push_back("Rcore_" + stage);
        names.push_back("Lcore_" + stage);
        names.push_back("Ccore_" + stage);
    }
    return names;
}

// The value of the SPICE element whose first token is `name` (its fourth token); NaN when absent.
double spice_element_value(const std::string& deck, const std::string& name) {
    std::istringstream in(deck);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream tokens(line);
        std::string first, nodeA, nodeB, value;
        tokens >> first >> nodeA >> nodeB >> value;
        if (first == name) {
            return std::stod(value);
        }
    }
    return std::nan("");
}

// An attribute of the NL5 component named `name`; empty when absent.
std::string nl5_attribute(const std::string& xml, const std::string& name, const std::string& attribute) {
    auto start = xml.find("name=\"" + name + "\"");
    if (start == std::string::npos) {
        return "";
    }
    auto tagStart = xml.rfind("<Cmp", start);
    auto tagEnd = xml.find('>', start);
    std::string tag = xml.substr(tagStart, tagEnd - tagStart);
    auto key = tag.find(" " + attribute + "=\"");
    if (key == std::string::npos) {
        return "";
    }
    auto valueStart = key + attribute.size() + 3;
    return tag.substr(valueStart, tag.find('"', valueStart) - valueStart);
}

}  // namespace

TEST_CASE("Core-loss network: an undetermined series resistance moves into the flat cell, and every exporter writes the residual R1", "[circuit][export][core-losses][abt-2522][nl5]") {
    // Alf's decisions of 2026-11-29 (option A "canonical twin"; R1 keeps a residual share). On the mutual-resistance
    // transformer the fit leaves R1 undetermined (only R1 plus a flat cell's resistance shapes the window) and returned
    // R1 = 204 kOhm, which stalled the Hmut deck at 1e4 A. After the fit R1 moves into the flat cell, whose corner is set to
    // 1 % of the window's lowest frequency; R1 keeps coreNetworkSeriesResistanceResidualShare of the total and every
    // exporter writes it (a missing R1 left an inductor-only loop that ngspice reports singular).
    auto magnetic = make_mutual_resistance_transformer();
    auto plan = CircuitSimulatorExporter::core_loss_network_plan(magnetic);
    REQUIRE(plan.status == CoreLossNetworkStatus::FITTED);
    auto branch = CircuitSimulatorExporter::core_loss_branch(magnetic, temperature, plan);
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    std::ostringstream elements;
    for (auto element : network.coefficients) {
        elements << element << " ";
    }
    INFO("window " << branch.frequencies.front() << " Hz to " << branch.frequencies.back() << " Hz, network " << elements.str());
    REQUIRE(network.coefficients.size() >= 3);
    bool rlcStage = network.coefficients.size() % 2 == 0;
    size_t numberCells = rlcStage ? (network.coefficients.size() - 4) / 2 : (network.coefficients.size() - 1) / 2;
    double cornerFrequency = CircuitSimulatorExporter::coreNetworkFlatCellCornerFraction * branch.frequencies.front();
    size_t cellsAtCorner = 0;
    std::optional<size_t> flatCell;
    for (size_t cell = 0; cell < numberCells; ++cell) {
        double corner = network.coefficients[1 + 2 * cell] / (2 * std::numbers::pi * network.coefficients[2 + 2 * cell]);
        if (std::fabs(corner / cornerFrequency - 1) <= 1e-12) {
            ++cellsAtCorner;
            flatCell = cell;
        }
    }
    CHECK(cellsAtCorner == 1);
    REQUIRE(flatCell);
    // R1 keeps the residual share of the total (R1 + flat cell); the cell carries the rest.
    double seriesResistance = network.coefficients[0];
    double cellResistance = network.coefficients[1 + 2 * flatCell.value()];
    double total = seriesResistance + cellResistance;
    const double share = CircuitSimulatorExporter::coreNetworkSeriesResistanceResidualShare;
    CHECK(seriesResistance > 0);
    CHECK(std::fabs(seriesResistance / (share * total) - 1) <= 1e-9);
    CHECK(std::fabs(cellResistance / ((1 - share) * total) - 1) <= 1e-9);
    CHECK_NOTHROW(CircuitSimulatorExporter::check_core_shunt_network(magnetic, temperature, network));

    // Every exporter writes R1 from the magnetizing node, with the network's value; the first cell follows it.
    auto ngspice = CircuitSimulatorExporterNgspiceModel().export_magnetic_as_subcircuit(magnetic, 100000.0, temperature);
    auto ltspice = CircuitSimulatorExporterLtspiceModel().export_magnetic_as_subcircuit(magnetic, 100000.0, temperature);
    for (const auto& deck : {ngspice, ltspice}) {
        CHECK_THAT(deck, Catch::Matchers::ContainsSubstring("Rcore_s1 Node_R_Lmag_1 Node_core_s1 "));
        CHECK(std::fabs(spice_element_value(deck, "Rcore_s1") / seriesResistance - 1) <= 1e-11);
        CHECK_THAT(deck, Catch::Matchers::ContainsSubstring("Rcore_s2 Node_core_s1 "));
        CHECK_THAT(deck, Catch::Matchers::ContainsSubstring("Lcore_s2 Node_core_s1 "));
    }
    auto nl5 = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NL5).export_magnetic_as_subcircuit(magnetic, 100000.0, temperature);
    std::string coreNode = nl5_attribute(nl5, "Lmag", "node0");
    REQUIRE(!coreNode.empty());
    CHECK(nl5_attribute(nl5, "Rcore_s1", "node0") == coreNode);
    std::string seriesNode = nl5_attribute(nl5, "Rcore_s1", "node1");
    REQUIRE(!seriesNode.empty());
    CHECK(std::fabs(std::stod(nl5_attribute(nl5, "Rcore_s1", "r")) / seriesResistance - 1) <= 1e-11);
    CHECK(nl5_attribute(nl5, "Rcore_s2", "node0") == seriesNode);
    CHECK(nl5_attribute(nl5, "Lcore_s2", "node0") == seriesNode);
}

TEST_CASE("Core-loss network export: every element is written with 12 significant digits, in every dialect", "[circuit][export][core-losses][abt-2522][nl5]") {
    // Alf's decision of 2026-11-29 (3a): elements were printed with 12 FIXED decimals, which wrote the mutual-resistance
    // transformer's RLC capacitor 2.034e-11 F as 2.0e-11 and 15 elements of the 125 exported designs as an exact 0. Each
    // element the ngspice, LTspice and NL5 exporters write must read back as the fitted coefficient within the rounding of
    // 12 significant digits (5e-12 relative).
    auto magnetic = make_mutual_resistance_transformer();
    auto network = CircuitSimulatorExporter::calculate_core_shunt_network(magnetic, temperature, CoreLossTopology::ROSANO);
    REQUIRE(network.coefficients.size() >= 3);
    double smallest = std::numeric_limits<double>::infinity();
    for (auto element : network.coefficients) {
        if (element > 0) {
            smallest = std::min(smallest, element);
        }
    }
    INFO("smallest element " << smallest);
    // The premise: an element below what 12 fixed decimals resolve to 12 significant digits (5e-13 absolute).
    REQUIRE(smallest < 1e-6);
    auto ngspice = CircuitSimulatorExporterNgspiceModel().export_magnetic_as_subcircuit(magnetic, 100000.0, temperature);
    auto ltspice = CircuitSimulatorExporterLtspiceModel().export_magnetic_as_subcircuit(magnetic, 100000.0, temperature);
    auto nl5 = CircuitSimulatorExporter(CircuitSimulatorExporterModels::NL5).export_magnetic_as_subcircuit(magnetic, 100000.0, temperature);
    auto spiceNames = rosano_element_names(network.coefficients, false);
    auto nl5Names = rosano_element_names(network.coefficients, true);
    for (size_t index = 0; index < network.coefficients.size(); ++index) {
        if (spiceNames[index].empty()) {
            continue;
        }
        double expected = network.coefficients[index];
        INFO(spiceNames[index] << " fitted " << expected);
        CHECK(std::fabs(spice_element_value(ngspice, spiceNames[index]) / expected - 1) <= 1e-11);
        CHECK(std::fabs(spice_element_value(ltspice, spiceNames[index]) / expected - 1) <= 1e-11);
        std::string attribute = nl5Names[index].substr(0, 1) == "R" ? "r" : (nl5Names[index].substr(0, 1) == "L" ? "l" : "c");
        std::string nl5Value = nl5_attribute(nl5, nl5Names[index], attribute);
        INFO("NL5 " << nl5Names[index] << " " << attribute << "=\"" << nl5Value << "\"");
        REQUIRE(!nl5Value.empty());
        CHECK(nl5Value.find_first_of("eE") == std::string::npos);  // NL5 values stay positional
        CHECK(std::fabs(std::stod(nl5Value) / expected - 1) <= 1e-11);
    }
}

TEST_CASE("Core-loss network fit: among tied starts the first in start order wins, at every thread budget", "[circuit][export][core-losses][abt-2522]") {
    // Alf's decision of 2026-11-29 (3b): the fit took the start with the strictly smallest error, so among starts that reach
    // the same minimum the winner was chosen by the last bits of their errors and the network differed between builds
    // (28 of the 125 exported designs). The mutual-resistance transformer's starts tie (land/a18: 9 of 18 at one minimum).
    // The first tied start in the fixed start order must win, and the network must be the same bits at 1 and 4 threads.
    auto magnetic = make_mutual_resistance_transformer();
    auto plan = CircuitSimulatorExporter::core_loss_network_plan(magnetic);
    REQUIRE(plan.status == CoreLossNetworkStatus::FITTED);
    auto branch = CircuitSimulatorExporter::core_loss_branch(magnetic, temperature, plan);
    size_t previousThreads = settings.get_circuit_simulator_core_network_fit_threads();
    std::vector<CoreShuntNetworkSearch> searches;
    for (size_t threads : {1, 4}) {
        settings.set_circuit_simulator_core_network_fit_threads(threads);
        searches.push_back(CircuitSimulatorExporter::search_core_shunt_network(branch.frequencies, branch.seriesResistances, branch.magnetizingInductance,
                                                                                branch.inductances, CoreLossTopology::ROSANO));
    }
    settings.set_circuit_simulator_core_network_fit_threads(previousThreads);
    const auto& search = searches.front();
    REQUIRE(search.meetsTolerances);
    REQUIRE(!search.startErrors.empty());
    REQUIRE(search.chosenStarts.size() == search.startErrors.size());
    // The network is the last stage count's (the search returns at the first that meets the tolerances).
    const auto& errors = search.startErrors.back();
    double minimum = *std::min_element(errors.begin(), errors.end());
    REQUIRE(std::isfinite(minimum));
    size_t smallest = static_cast<size_t>(std::min_element(errors.begin(), errors.end()) - errors.begin());
    double tie = CircuitSimulatorExporter::coreNetworkStartTieTolerance * minimum +
                 static_cast<double>(2 * branch.frequencies.size()) * std::pow(CircuitSimulatorExporter::coreNetworkStartTieResidual, 2);
    std::vector<size_t> tied;
    std::ostringstream listing;
    for (size_t start = 0; start < errors.size(); ++start) {
        listing << start << ": " << std::setprecision(17) << errors[start] << "\n";
        if (std::isfinite(errors[start]) && errors[start] - minimum <= tie) {
            tied.push_back(start);
        }
    }
    INFO("start errors\n" << listing.str());
    // The premises: the starts tie, and the strictly smallest error is not the first tied start (else both rules agree).
    REQUIRE(tied.size() >= 2);
    REQUIRE(smallest != tied.front());
    REQUIRE(search.chosenStarts.back().has_value());
    CHECK(search.chosenStarts.back().value() == tied.front());
    CHECK(searches[1].chosenStarts == search.chosenStarts);
    CHECK(searches[1].network.coefficients == search.network.coefficients);
}
