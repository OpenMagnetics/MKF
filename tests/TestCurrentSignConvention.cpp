#include <source_location>
#include "support/Settings.h"
#include "support/Exceptions.h"
#include "physical_models/WindingLosses.h"
#include "physical_models/MagnetizingInductance.h"
#include "processors/CurrentSignConvention.h"
#include "processors/Inputs.h"
#include "processors/MagneticSimulator.h"
#include "TestingUtils.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <magic_enum.hpp>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <numbers>

using namespace MAS;
using namespace OpenMagnetics;

// ABT #3527 (Alf, 2026-12-10): MAS docs/inputs.md defines a primary-side winding's current as positive into its dot and
// every other winding's as positive out of it; MKF's field applies that by isolation side. A user's file wrote the
// secondary current INTO the dot: MKF then saw 279.7 A-turns of net MMF instead of 9.8 and gave about 8 times the winding
// losses. MKF now refuses such an operating point with a coded error (CurrentSignConventionException,
// ErrorCode::OPERATING_POINT_CURRENT_SIGN_CONVENTION). These tests use the induction-heating transformer of ABT #182
// (bug_foil_proximity_ih_transformer.json), whose burst operating point came with the same defect. Its file has the right
// sign since 2026-12-13; the tests negate the secondary to write the defect back.
namespace {

OpenMagnetics::Mas induction_heating_transformer() {
    return OpenMagneticsTesting::mas_loader(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "bug_foil_proximity_ih_transformer.json"));
}

// Returns the operating point with winding `windingIndex`'s current waveform multiplied by `factor` (the check reads the
// waveforms only).
OperatingPoint with_scaled_current(OperatingPoint operatingPoint, size_t windingIndex, double factor) {
    auto excitations = operatingPoint.get_excitations_per_winding();
    auto current = excitations[windingIndex].get_current().value();
    auto waveform = current.get_waveform().value();
    auto data = waveform.get_data();
    for (auto& value : data) {
        value *= factor;
    }
    waveform.set_data(data);
    current.set_waveform(waveform);
    current.set_harmonics(std::nullopt);
    current.set_processed(std::nullopt);
    excitations[windingIndex].set_current(current);
    operatingPoint.set_excitations_per_winding(excitations);
    return operatingPoint;
}

// The same winding current with every sample negated, its harmonics and processed values recomputed from the waveform:
// what a generator with the other sign convention writes.
OperatingPoint with_negated_current(OperatingPoint operatingPoint, size_t windingIndex) {
    operatingPoint = with_scaled_current(operatingPoint, windingIndex, -1);
    auto excitations = operatingPoint.get_excitations_per_winding();
    auto current = excitations[windingIndex].get_current().value();
    const auto waveform = current.get_waveform().value();
    const double frequency = excitations[windingIndex].get_frequency();
    current.set_harmonics(OpenMagnetics::Inputs::calculate_harmonics_data(waveform, frequency));
    current.set_processed(OpenMagnetics::Inputs::calculate_processed_data(waveform, frequency));
    excitations[windingIndex].set_current(current);
    operatingPoint.set_excitations_per_winding(excitations);
    return operatingPoint;
}

TEST_CASE("Test_CurrentSignConvention_Secondary_Into_Dot_Throws_With_Indices", "[abt-3527][current-sign-convention]") {
    settings.reset();
    clear_databases();
    auto mas = induction_heating_transformer();
    auto magnetic = magnetic_autocomplete(mas.get_magnetic());
    auto inputs = mas.get_inputs();
    // Operating point 0 is the measured burst, 1 a clean sine of the same RMS.
    const size_t wrongOperatingPointIndex = GENERATE(size_t(0), size_t(1));
    INFO("operating point " << wrongOperatingPointIndex);
    auto operatingPoints = inputs.get_operating_points();
    REQUIRE(operatingPoints.size() == 2);
    operatingPoints[wrongOperatingPointIndex] = with_negated_current(operatingPoints[wrongOperatingPointIndex], 1);
    inputs.set_operating_points(operatingPoints);

    // Through the simulator: the operating point's index travels with the exception.
    bool thrown = false;
    try {
        MagneticSimulator().simulate(inputs, magnetic);
    }
    catch (const CurrentSignConventionException& exception) {
        thrown = true;
        CHECK(exception.code() == ErrorCode::OPERATING_POINT_CURRENT_SIGN_CONVENTION);
        REQUIRE(exception.operating_point_index().has_value());
        CHECK(exception.operating_point_index().value() == wrongOperatingPointIndex);
        CHECK(exception.winding_index() == 1);
        CHECK(exception.winding_indices() == std::vector<size_t>{1});
        CHECK(exception.details().residualRatio > CurrentSignConvention::residualRatioMargin);
    }
    CHECK(thrown);

    // The field step (the choke point every loss and field path takes its current directions from) refuses the operating
    // point on its own, without an index.
    bool thrownByLosses = false;
    try {
        WindingLosses().calculate_losses(magnetic, operatingPoints[wrongOperatingPointIndex], 55);
    }
    catch (const CurrentSignConventionException& exception) {
        thrownByLosses = true;
        CHECK(exception.code() == ErrorCode::OPERATING_POINT_CURRENT_SIGN_CONVENTION);
        CHECK_FALSE(exception.operating_point_index().has_value());
        CHECK(exception.winding_index() == 1);
    }
    CHECK(thrownByLosses);
}

TEST_CASE("Test_CurrentSignConvention_Secondary_Out_Of_Dot_Is_Accepted", "[abt-3527][current-sign-convention]") {
    settings.reset();
    clear_databases();
    auto mas = induction_heating_transformer();
    auto magnetic = magnetic_autocomplete(mas.get_magnetic());
    auto inputs = mas.get_inputs();

    double magnetizingInductance = resolve_dimensional_values(
        MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
    REQUIRE(inputs.get_operating_points().size() == 2);
    for (size_t operatingPointIndex = 0; operatingPointIndex < inputs.get_operating_points().size(); ++operatingPointIndex) {
        INFO("operating point " << operatingPointIndex);
        auto assessment = CurrentSignConvention::assess(inputs.get_operating_point(operatingPointIndex), magnetic.get_coil(), magnetizingInductance);
        CHECK(assessment.verdict == CurrentSignConventionVerdict::FOLLOWS_MAS);
        CHECK(assessment.windingsReadIntoDot.empty());
        CHECK_NOTHROW(WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(operatingPointIndex), 25));
    }
}

TEST_CASE("Test_CurrentSignConvention_Operating_Point_Without_Voltage_Is_Not_Assessed", "[abt-3527][current-sign-convention]") {
    settings.reset();
    clear_databases();
    auto mas = induction_heating_transformer();
    auto magnetic = mas.get_magnetic();
    auto operatingPoint = with_negated_current(mas.get_inputs().get_operating_points()[0], 1);
    // The same currents without the primary voltage: Faraday has nothing to judge them by.
    auto excitations = operatingPoint.get_excitations_per_winding();
    for (auto& excitation : excitations) {
        excitation.set_voltage(std::nullopt);
    }
    operatingPoint.set_excitations_per_winding(excitations);
    auto assessment = CurrentSignConvention::assess(operatingPoint, magnetic.get_coil(), 1e-3);
    CHECK(assessment.verdict == CurrentSignConventionVerdict::NOT_ASSESSABLE);
    CHECK(assessment.reason == CurrentSignConventionUnassessableReason::NO_REFERENCE_VOLTAGE_WAVEFORM);
    CHECK_NOTHROW(CurrentSignConvention::check(operatingPoint, magnetic));
}

TEST_CASE("Test_CurrentSignConvention_Flyback_Output_Is_Read_The_Same_Either_Way_Round", "[abt-3527][current-sign-convention]") {
    // Alf 2026-12-10 (ABT #3527): a flyback output's current is positive INTO its dot; files written the other way round
    // (Kirchhoff since 2026-09-24) are read too. The flux cannot jump at the commutation, so the same physical flyback
    // comes out of both writings: same directions x currents, same losses.
    struct Case {
        std::string file;
        int8_t directionAsWritten;  // of the output, as the fixture writes it
        bool wound;                 // stored with its wires and turns: the losses can be compared
    };
    const auto& [file, directionAsWritten, wound] = GENERATE(Case{"flyback_eq26_basic_insulation.json", 1, false}, Case{"Test_Winding_Losses_Abt1463_Flyback.json", -1, true});
    INFO(file);
    settings.reset();
    clear_databases();
    auto mas = OpenMagneticsTesting::mas_loader(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), file));
    auto magnetic = mas.get_magnetic();
    REQUIRE(magnetic.get_coil().get_functional_description().size() == 2);
    REQUIRE(magnetic.get_coil().get_functional_description()[1].get_isolation_side() != IsolationSide::PRIMARY);
    const auto asWritten = with_negated_current(with_negated_current(mas.get_inputs().get_operating_points()[0], 1), 1);
    const auto negated = with_negated_current(asWritten, 1);

    CHECK(CurrentSignConvention::resolve_current_directions(asWritten, magnetic) == std::vector<int8_t>{1, directionAsWritten});
    CHECK(CurrentSignConvention::resolve_current_directions(negated, magnetic) == std::vector<int8_t>{1, static_cast<int8_t>(-directionAsWritten)});
    auto assessment = CurrentSignConvention::assess(asWritten, magnetic.get_coil(), 1e-3);
    CHECK(assessment.verdict == CurrentSignConventionVerdict::FOLLOWS_MAS);
    CHECK(assessment.flybackOutputWindings == std::vector<size_t>{1});

    if (!wound) {
        return;
    }
    const double lossesAsWritten = WindingLosses().calculate_losses(magnetic, asWritten, 25).get_winding_losses();
    const double lossesNegated = WindingLosses().calculate_losses(magnetic, negated, 25).get_winding_losses();
    CHECK(lossesAsWritten > 0);
    CHECK_THAT(lossesNegated, Catch::Matchers::WithinRel(lossesAsWritten, 1e-9));
}

// Pure waveforms: two windings of 10 turns on the primary and the secondary side, currents and the primary's voltage
// sampled over one period. assess() reads the turns and the sides only, so there is no core, wire or layout here.
OpenMagnetics::Coil two_windings() {
    OpenMagnetics::Coil coil;
    std::vector<OpenMagnetics::Winding> windings;
    for (auto side : {IsolationSide::PRIMARY, IsolationSide::SECONDARY}) {
        OpenMagnetics::Winding winding;
        winding.set_name(side == IsolationSide::PRIMARY ? "Primary" : "Secondary");
        winding.set_number_turns(10);
        winding.set_number_parallels(1);
        winding.set_isolation_side(side);
        winding.set_wire("Dummy");
        windings.push_back(winding);
    }
    coil.set_functional_description(windings);
    return coil;
}

OperatingPoint operating_point_from(double frequency, const std::function<double(double)>& primaryVoltage,
                                    const std::vector<std::function<double(double)>>& currents) {
    const size_t numberPoints = 1024;
    auto sampled = [&](const std::function<double(double)>& value) {
        std::vector<double> data;
        std::vector<double> time;
        for (size_t i = 0; i <= numberPoints; ++i) {
            const double x = static_cast<double>(i) / numberPoints;
            data.push_back(value(std::min(x, 1 - 1e-9)));
            time.push_back(x / frequency);
        }
        Waveform waveform;
        waveform.set_data(data);
        waveform.set_time(time);
        SignalDescriptor signal;
        signal.set_waveform(waveform);
        return signal;
    };
    std::vector<OperatingPointExcitation> excitations;
    for (const auto& current : currents) {
        OperatingPointExcitation excitation;
        excitation.set_frequency(frequency);
        excitation.set_current(sampled(current));
        excitation.set_voltage(sampled(primaryVoltage));  // 1:1
        excitations.push_back(excitation);
    }
    OperatingPoint operatingPoint;
    operatingPoint.set_excitations_per_winding(excitations);
    return operatingPoint;
}

TEST_CASE("Test_CurrentSignConvention_Active_Clamp_Flyback_Output_Is_Not_Refused", "[abt-3527][current-sign-convention]") {
    // An active-clamp flyback's primary keeps conducting (the clamp's resonant current) while its output does, so the
    // hand-over does not decide it; Faraday reads the output into its dot and the energy test recognises it: the clamp
    // current averages zero over the off time. 1:1, D = 0.5, 100 V, 100 kHz, Lm 250 uH: the magnetizing current swings
    // 2 A from `valley`. A negative valley is the zero-voltage-switching case. The clamp current resonates from the peak
    // to minus the peak in a quarter of its period, so it leaves the magnetizing current at once and the rectifier never
    // conducts backwards.
    const double frequency = 100e3;
    const double inductance = 250e-6;
    const double valley = GENERATE(1.0, 0.0, -0.4);
    INFO("valley " << valley << " A");
    const double peak = valley + 2;
    auto voltage = [](double x) { return x < 0.5 ? 100.0 : -100.0; };
    auto magnetizing = [&](double x) { return x < 0.5 ? valley + 4 * x : peak - 4 * (x - 0.5); };
    auto primary = [&](double x) { return x < 0.5 ? magnetizing(x) : peak * (std::cos(std::numbers::pi * (x - 0.5)) - std::sin(std::numbers::pi * (x - 0.5))); };
    auto secondary = [&](double x) { return magnetizing(x) - primary(x); };
    for (double x = 0; x < 1; x += 1e-3) {
        REQUIRE(secondary(x) >= -1e-12);
    }
    const auto intoDot = operating_point_from(frequency, voltage, {primary, secondary});
    const auto outOfDot = operating_point_from(frequency, voltage, {primary, [&](double x) { return -secondary(x); }});
    auto assessment = CurrentSignConvention::assess(intoDot, two_windings(), inductance);
    INFO("reason " << magic_enum::enum_name(assessment.reason) << " ratio " << assessment.residualRatio);
    CHECK(assessment.verdict == CurrentSignConventionVerdict::FOLLOWS_MAS);
    CHECK(assessment.flybackOutputWindings == std::vector<size_t>{1});
    CHECK(assessment.currentDirectionPerWinding == std::vector<int8_t>{1, 1});
    assessment = CurrentSignConvention::assess(outOfDot, two_windings(), inductance);
    CHECK(assessment.verdict == CurrentSignConventionVerdict::FOLLOWS_MAS);
    CHECK(assessment.currentDirectionPerWinding == std::vector<int8_t>{1, -1});
}

TEST_CASE("Test_CurrentSignConvention_Active_Clamp_Flyback_With_Synchronous_Rectifier_Is_Not_Refused", "[abt-3527][current-sign-convention]") {
    // The same converter with a synchronous rectifier and a clamp resonance of half a period in the off time: the clamp
    // current P = peak cos(2 pi t') leaves the peak with no slope while the magnetizing current falls at once, so for the
    // first instants the switch carries the difference backwards, a few per cent of its peak, while the primary conducts.
    // The current reverses, the energy still comes from the field: the clamp's charge balances over the off time.
    // Windings 1:1 (N_p i_p + N_s i_s = magnetizing ampere-turns at every instant), +100 V for D = 0.5 and -100 V after.
    const double frequency = 100e3;
    const double inductance = 250e-6;
    const double valley = GENERATE(1.0, 0.0);
    INFO("valley " << valley << " A");
    const double peak = valley + 2;  // 100 V / 250 uH x 5 us = 2 A
    auto voltage = [](double x) { return x < 0.5 ? 100.0 : -100.0; };
    auto magnetizing = [&](double x) { return x < 0.5 ? valley + 4 * x : peak - 4 * (x - 0.5); };
    auto primary = [&](double x) { return x < 0.5 ? magnetizing(x) : peak * std::cos(2 * std::numbers::pi * (x - 0.5)); };
    auto secondary = [&](double x) { return magnetizing(x) - primary(x); };
    double forwardPeak = 0;
    double reversePeak = 0;
    for (double x = 0; x < 1; x += 1e-3) {
        forwardPeak = std::max(forwardPeak, secondary(x));
        reversePeak = std::max(reversePeak, -secondary(x));
    }
    // Above the 1 % that counts as no current, so the waveform is not a rectified one.
    REQUIRE(reversePeak > 0.015 * forwardPeak);
    REQUIRE(reversePeak < 0.06 * forwardPeak);
    const auto intoDot = operating_point_from(frequency, voltage, {primary, secondary});
    const auto outOfDot = operating_point_from(frequency, voltage, {primary, [&](double x) { return -secondary(x); }});
    auto assessment = CurrentSignConvention::assess(intoDot, two_windings(), inductance);
    INFO("reason " << magic_enum::enum_name(assessment.reason) << " ratio " << assessment.residualRatio);
    CHECK(assessment.verdict == CurrentSignConventionVerdict::FOLLOWS_MAS);
    CHECK(assessment.windingsReadIntoDot.empty());
    CHECK(assessment.flybackOutputWindings == std::vector<size_t>{1});
    CHECK(assessment.currentDirectionPerWinding == std::vector<int8_t>{1, 1});
    assessment = CurrentSignConvention::assess(outOfDot, two_windings(), inductance);
    CHECK(assessment.verdict == CurrentSignConventionVerdict::FOLLOWS_MAS);
    CHECK(assessment.currentDirectionPerWinding == std::vector<int8_t>{1, -1});
}

TEST_CASE("Test_CurrentSignConvention_Rectified_Transformer_Output_Into_Dot_Is_Refused", "[abt-3527][current-sign-convention]") {
    // A forward-type output is rectified as a flyback's is, but the primary side puts its energy in while it conducts:
    // given into the dot it breaks the convention, it is no flyback. 1:1, 10 A load, the magnetizing current swings
    // +/-1 A (100 V, 100 kHz, D = 0.5, Lm 250 uH) and the primary carries it in both halves.
    auto voltage = [](double x) { return x < 0.5 ? 100.0 : -100.0; };
    auto magnetizing = [](double x) { return x < 0.5 ? -1 + 4 * x : 1 - 4 * (x - 0.5); };
    auto secondary = [](double x) { return x < 0.5 ? 10.0 : 0.0; };
    auto primary = [&](double x) { return magnetizing(x) + secondary(x); };
    auto assessment = CurrentSignConvention::assess(operating_point_from(100e3, voltage, {primary, [&](double x) { return -secondary(x); }}), two_windings(), 250e-6);
    CHECK(assessment.verdict == CurrentSignConventionVerdict::VIOLATES_MAS);
    CHECK(assessment.windingsReadIntoDot == std::vector<size_t>{1});
    CHECK(assessment.flybackOutputWindings.empty());
    assessment = CurrentSignConvention::assess(operating_point_from(100e3, voltage, {primary, secondary}), two_windings(), 250e-6);
    CHECK(assessment.verdict == CurrentSignConventionVerdict::FOLLOWS_MAS);
    CHECK(assessment.currentDirectionPerWinding == std::vector<int8_t>{1, -1});
}

TEST_CASE("Test_CurrentSignConvention_Exactly_Cancelling_Ampere_Turns", "[abt-3527][current-sign-convention]") {
    // Ideal-transformer currents (the magnetizing current left out). While the magnetizing current the voltage asks for
    // is below half of the load's, the sign is still decided; from there on it is not assessed, whichever sign is
    // written. Sine wave, 1:1, primary 10 A peak, 100 V peak at 100 kHz.
    const double omega = 2 * std::numbers::pi * 100e3;
    auto voltage = [](double x) { return 100 * std::cos(2 * std::numbers::pi * x); };
    auto current = [](double x) { return 10 * std::cos(2 * std::numbers::pi * x); };
    auto negated = [](double x) { return -10 * std::cos(2 * std::numbers::pi * x); };
    const auto outOfDot = operating_point_from(100e3, voltage, {current, current});
    const auto intoDot = operating_point_from(100e3, voltage, {current, negated});
    for (double magnetizingPeak : {1.0, 4.9}) {
        INFO("magnetizing current " << magnetizingPeak << " A peak");
        const double inductance = 100 / omega / magnetizingPeak;
        CHECK(CurrentSignConvention::assess(outOfDot, two_windings(), inductance).verdict == CurrentSignConventionVerdict::FOLLOWS_MAS);
        CHECK(CurrentSignConvention::assess(intoDot, two_windings(), inductance).verdict == CurrentSignConventionVerdict::VIOLATES_MAS);
    }
    for (double magnetizingPeak : {5.1, 20.0}) {
        INFO("magnetizing current " << magnetizingPeak << " A peak");
        const double inductance = 100 / omega / magnetizingPeak;
        for (const auto& operatingPoint : {outOfDot, intoDot}) {
            auto assessment = CurrentSignConvention::assess(operatingPoint, two_windings(), inductance);
            CHECK(assessment.verdict == CurrentSignConventionVerdict::NOT_ASSESSABLE);
            CHECK(assessment.reason == CurrentSignConventionUnassessableReason::AMPERE_TURNS_CANCEL_EXACTLY);
        }
    }
}

TEST_CASE("Test_CurrentSignConvention_Negligible_Ripple_Is_Not_Assessed", "[abt-3527][current-sign-convention]") {
    // Line-frequency-like currents, DC with a ripple: below 1 % of the peak the AC part is at the waveforms' own
    // resolution and nothing is judged; a ripple of several percent is.
    auto voltage = [](double x) { return x < 0.5 ? 100.0 : -100.0; };
    auto verdict_for = [&](double ripple) {
        auto primary = [=](double x) { return 10 + ripple * (x < 0.5 ? 1 : -1); };
        auto secondary = [=](double x) { return -10 - ripple * (x < 0.5 ? 1 : -1); };
        return CurrentSignConvention::assess(operating_point_from(100e3, voltage, {primary, secondary}), two_windings(), 1);
    };
    CHECK(verdict_for(0.05).reason == CurrentSignConventionUnassessableReason::SIGN_DEPENDENT_RIPPLE_NEGLIGIBLE);
    CHECK(verdict_for(0.05).verdict == CurrentSignConventionVerdict::NOT_ASSESSABLE);
    CHECK(verdict_for(0.5).verdict == CurrentSignConventionVerdict::VIOLATES_MAS);
}

TEST_CASE("Test_CurrentSignConvention_Quick_Operating_Point_Follows_MAS", "[abt-3527][current-sign-convention]") {
    // OpenMagnetics::Inputs::create_quick_operating_point_only_current with more than one secondary: their ampere-turns balance the
    // primary's between them, so reading them all out of their dots leaves no net (it left -(n - 1) times the primary's).
    settings.reset();
    const std::vector<double> turnsRatios = {2, 0.5};
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100e3, 100e-6, 25, WaveformLabel::TRIANGULAR, 10, 0.5, 0, turnsRatios);
    const auto conduction = OpenMagnetics::Inputs::calculate_winding_conduction(inputs.get_operating_points()[0]).value();
    REQUIRE(conduction.currents.size() == 3);
    double largestNet = 0;
    double largestPrimary = 0;
    for (size_t i = 0; i < conduction.currents[0].size(); ++i) {
        largestPrimary = std::max(largestPrimary, std::fabs(conduction.currents[0][i]));
        largestNet = std::max(largestNet, std::fabs(conduction.currents[0][i] - conduction.currents[1][i] / turnsRatios[0] - conduction.currents[2][i] / turnsRatios[1]));
    }
    CHECK(largestPrimary > 4.9);
    CHECK(largestNet < 1e-9 * largestPrimary);
}

TEST_CASE("Test_CurrentSignConvention_Error_Json_Has_Typed_Fields", "[abt-3527][current-sign-convention]") {
    CurrentSignConventionException::Details details;
    details.windingIndices = {1, 2};
    details.windingNames = {"Secondary", "Tertiary"};
    details.magnetizingInductance = 1e-3;
    details.residualMasReading = 10;
    details.residualIntoDotReading = 1;
    details.residualRatio = 10;
    auto error = current_sign_convention_error_to_json(CurrentSignConventionException(details));
    CHECK(error["code"] == "OPERATING_POINT_CURRENT_SIGN_CONVENTION");
    CHECK(error["operatingPointIndex"].is_null());
    CHECK(error["windingIndices"] == json::array({1, 2}));
    CHECK_FALSE(error["message"].get<std::string>().empty());
    error = current_sign_convention_error_to_json(CurrentSignConventionException(details).with_operating_point_index(3));
    CHECK(error["operatingPointIndex"] == 3);
}

TEST_CASE("Test_CurrentSignConvention_Undecidable_Operating_Point_Is_Not_Judged", "[abt-3527][current-sign-convention]") {
    // The primary carries 10 A peak of load and the secondary only part of it, written into the dot: the MAS reading
    // leaves 10 + x unexplained and the other one 10 - x. Below a ratio of residualRatioMargin (x = 5 A) the file's own
    // error could be the cause and nothing is judged. Sine wave, 1:1, magnetizing current 0.1 A peak.
    const double inductance = 100 / (2 * std::numbers::pi * 100e3) / 0.1;
    auto voltage = [](double x) { return 100 * std::cos(2 * std::numbers::pi * x); };
    auto primary = [](double x) { return 10 * std::cos(2 * std::numbers::pi * x); };
    auto assessment_for = [&](double secondaryPeak) {
        return CurrentSignConvention::assess(
            operating_point_from(100e3, voltage, {primary, [=](double x) { return -secondaryPeak * std::cos(2 * std::numbers::pi * x); }}), two_windings(), inductance);
    };
    auto undecided = assessment_for(4);
    CHECK(undecided.verdict == CurrentSignConventionVerdict::FOLLOWS_MAS);
    CHECK_THAT(undecided.residualRatio, Catch::Matchers::WithinRel(14. / 6, 0.01));
    CHECK(undecided.currentDirectionPerWinding == std::vector<int8_t>{1, -1});
    auto decided = assessment_for(6);
    CHECK(decided.verdict == CurrentSignConventionVerdict::VIOLATES_MAS);
    CHECK_THAT(decided.residualRatio, Catch::Matchers::WithinRel(16. / 4, 0.01));
}

// The magnetizing inductance of the design itself, as resolve_current_directions takes it.
double magnetizing_inductance_of(const OpenMagnetics::Magnetic& magnetic) {
    return resolve_dimensional_values(
        MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
}

TEST_CASE("Test_CurrentSignConvention_Magnetizing_Shaped_Currents_Are_Accepted", "[abt-3527][current-sign-convention]") {
    // ABT #2384's DAB file: both windings carry the triangular magnetizing shape, at a scale the voltage does not ask
    // for, and no load in either reading. Nothing in it says the secondary is written into its dot.
    settings.reset();
    clear_databases();
    auto mas = OpenMagneticsTesting::mas_loader(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt2384_pq3540_dab_interleaved_foil.json"));
    auto magnetic = mas.get_magnetic();
    const auto operatingPoints = mas.get_inputs().get_operating_points();
    REQUIRE(operatingPoints.size() == 2);
    for (const auto& operatingPoint : operatingPoints) {
        auto assessment = CurrentSignConvention::assess(operatingPoint, magnetic.get_coil(), magnetizing_inductance_of(magnetic));
        INFO("reason " << magic_enum::enum_name(assessment.reason) << " ratio " << assessment.residualRatioAgainstBestOtherReading);
        CHECK(assessment.verdict == CurrentSignConventionVerdict::FOLLOWS_MAS);
        CHECK(assessment.currentDirectionPerWinding == std::vector<int8_t>{1, -1});
        CHECK(CurrentSignConvention::resolve_current_directions(operatingPoint, magnetic) == std::vector<int8_t>{1, -1});
    }
}

TEST_CASE("Test_CurrentSignConvention_Identical_Secondaries_Are_Ambiguous", "[abt-3527][current-sign-convention]") {
    // Windings 2 and 3 carry the same placeholder current, so reading either one into its dot explains the voltage
    // equally well: none can be named, and the adviser does not refuse the inputs.
    settings.reset();
    clear_databases();
    std::ifstream file(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coreadviser_web_7_1006.json"));
    OpenMagnetics::Inputs inputs(json::parse(file));
    const auto& designRequirements = inputs.get_design_requirements();
    REQUIRE(inputs.get_operating_points()[0].get_excitations_per_winding().size() == 4);
    const auto sides = OpenMagnetics::Inputs::resolve_winding_isolation_sides(designRequirements.get_isolation_sides(), 4);
    // 100 turns on the first winding and the rest by the file's turns ratios (1.33, 0.79, 0.79).
    const std::vector<int64_t> turns = {100, 75, 127, 127};
    std::vector<OpenMagnetics::Winding> windings;
    for (size_t windingIndex = 0; windingIndex < turns.size(); ++windingIndex) {
        OpenMagnetics::Winding winding;
        winding.set_name("Winding " + std::to_string(windingIndex));
        winding.set_number_turns(turns[windingIndex]);
        winding.set_number_parallels(1);
        winding.set_isolation_side(sides[windingIndex]);
        winding.set_wire("Dummy");
        windings.push_back(winding);
    }
    OpenMagnetics::Coil coil;
    coil.set_functional_description(windings);
    auto assessment = CurrentSignConvention::assess(inputs.get_operating_points()[0], coil,
                                                    resolve_dimensional_values(designRequirements.get_magnetizing_inductance()));
    CHECK(assessment.verdict == CurrentSignConventionVerdict::NOT_ASSESSABLE);
    CHECK(assessment.reason == CurrentSignConventionUnassessableReason::AMBIGUOUS_WINDINGS);
    CHECK(assessment.windingsReadIntoDot.empty());
    CHECK_NOTHROW(CurrentSignConvention::check_adviser_inputs(inputs));
}

TEST_CASE("Test_CurrentSignConvention_Fixture_Files_Not_Assessed_Are_Accepted", "[abt-3527][current-sign-convention]") {
    struct Case {
        std::string file;
        CurrentSignConventionUnassessableReason reason;
    };
    const auto& [file, reason] = GENERATE(
        // A common-mode choke: line current with a ripple far below 1 % of it.
        Case{"abt2112_toroidal_cmc_t2515.json", CurrentSignConventionUnassessableReason::SIGN_DEPENDENT_RIPPLE_NEGLIGIBLE},
        // Ideal-transformer currents: they cancel exactly and leave the magnetizing current out.
        Case{"bug_rectangular_toroidal_core.json", CurrentSignConventionUnassessableReason::AMPERE_TURNS_CANCEL_EXACTLY});
    INFO(file);
    settings.reset();
    clear_databases();
    auto mas = OpenMagneticsTesting::mas_loader(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), file));
    auto magnetic = mas.get_magnetic();
    const auto operatingPoint = mas.get_inputs().get_operating_points()[0];
    auto assessment = CurrentSignConvention::assess(operatingPoint, magnetic.get_coil(), magnetizing_inductance_of(magnetic));
    CHECK(assessment.verdict == CurrentSignConventionVerdict::NOT_ASSESSABLE);
    CHECK(assessment.reason == reason);
    CHECK(assessment.windingsReadIntoDot.empty());
    CHECK_NOTHROW(CurrentSignConvention::check(operatingPoint, magnetic));
}

}  // namespace
