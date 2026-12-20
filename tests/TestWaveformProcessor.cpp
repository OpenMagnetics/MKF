// Tests for OpenMagnetics::WaveformProcessor — the pure converter-waveform DSP
// extracted from Inputs/Topology. These exercise the ported functions
// (create_waveform, calculate_sampled_waveform, calculate_harmonics_data,
// calculate_processed_data, calculate_basic_processed_data, complete_excitation)
// and the ported helpers (try_guess_duty_cycle, try_guess_waveform_label,
// compress_waveform, is_waveform_sampled). They were moved here from
// TestInputs.cpp so the tests live with the logic, and they call
// WaveformProcessor:: directly rather than going through Inputs.

#include "processors/WaveformProcessor.h"
#include "processors/Inputs.h"
#include "physical_models/MagneticField.h"
#include "support/Exceptions.h"
#include "json.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <magic_enum.hpp>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <numbers>
#include <optional>
#include <random>
#include <vector>

using json = nlohmann::json;
using namespace MAS;
using namespace OpenMagnetics;

TEST_CASE("Test_Get_Duty_Cycle_Triangular", "[processor][waveform-processor]") {
    json inputsJson;

    inputsJson["operatingPoints"] = json::array();
    json operatingPoint = json();
    operatingPoint["name"] = "Nominal";
    operatingPoint["conditions"] = json();
    operatingPoint["conditions"]["ambientTemperature"] = 42;

    json windingExcitation = json();
    windingExcitation["frequency"] = 100000;
    windingExcitation["current"]["waveform"]["data"] = {-5, 5, -5};
    windingExcitation["current"]["waveform"]["time"] = {0, 0.0000025, 0.00001};
    operatingPoint["excitationsPerWinding"] = json::array();
    operatingPoint["excitationsPerWinding"].push_back(windingExcitation);
    inputsJson["operatingPoints"].push_back(operatingPoint);

    inputsJson["designRequirements"] = json();
    inputsJson["designRequirements"]["magnetizingInductance"]["nominal"] = 100e-6;
    inputsJson["designRequirements"]["turnsRatios"] = json::array();

    OpenMagnetics::Inputs inputs(inputsJson);

    auto excitation = inputs.get_operating_points()[0].get_excitations_per_winding()[0];
    auto dutyCycle = WaveformProcessor::try_guess_duty_cycle(excitation.get_current().value().get_waveform().value());
    REQUIRE(dutyCycle == 0.25);
}

TEST_CASE("Test_Get_Duty_Cycle_Rectangular", "[processor][waveform-processor]") {
    json inputsJson;

    inputsJson["operatingPoints"] = json::array();
    json operatingPoint = json();
    operatingPoint["name"] = "Nominal";
    operatingPoint["conditions"] = json();
    operatingPoint["conditions"]["ambientTemperature"] = 42;

    json windingExcitation = json();
    windingExcitation["frequency"] = 100000;
    windingExcitation["current"]["waveform"]["data"] = {7.5, 7.5, -2.5, -2.5, 7.5};
    windingExcitation["current"]["waveform"]["time"] = {0, 0.0000075, 0.0000075, 0.00001, 0.00001};
    operatingPoint["excitationsPerWinding"] = json::array();
    operatingPoint["excitationsPerWinding"].push_back(windingExcitation);
    inputsJson["operatingPoints"].push_back(operatingPoint);

    inputsJson["designRequirements"] = json();
    inputsJson["designRequirements"]["magnetizingInductance"]["nominal"] = 100e-6;
    inputsJson["designRequirements"]["turnsRatios"] = json::array();

    OpenMagnetics::Inputs inputs(inputsJson);

    auto excitation = inputs.get_operating_points()[0].get_excitations_per_winding()[0];
    auto dutyCycle = WaveformProcessor::try_guess_duty_cycle(excitation.get_current().value().get_waveform().value());
    double max_error = 0.02;

    REQUIRE_THAT(0.75, Catch::Matchers::WithinAbs(dutyCycle, max_error * 0.75));
}

TEST_CASE("Test_Get_Duty_Cycle_Custom", "[processor][waveform-processor]") {
    json inputsJson;

    inputsJson["operatingPoints"] = json::array();
    json operatingPoint = json();
    operatingPoint["name"] = "Nominal";
    operatingPoint["conditions"] = json();
    operatingPoint["conditions"]["ambientTemperature"] = 42;

    json windingExcitation = json();
    windingExcitation["frequency"] = 100000;
    windingExcitation["current"]["waveform"]["data"] = {0, 3, 8, 3, 0};
    windingExcitation["current"]["waveform"]["time"] = {0, 0.0000025, 0.0000042, 0.0000075, 0.00001};
    operatingPoint["excitationsPerWinding"] = json::array();
    operatingPoint["excitationsPerWinding"].push_back(windingExcitation);
    inputsJson["operatingPoints"].push_back(operatingPoint);

    inputsJson["designRequirements"] = json();
    inputsJson["designRequirements"]["magnetizingInductance"]["nominal"] = 100e-6;
    inputsJson["designRequirements"]["turnsRatios"] = json::array();

    OpenMagnetics::Inputs inputs(inputsJson);

    auto excitation = inputs.get_operating_points()[0].get_excitations_per_winding()[0];
    auto dutyCycle = WaveformProcessor::try_guess_duty_cycle(excitation.get_current().value().get_waveform().value());

    REQUIRE(dutyCycle == 0.42);
}

TEST_CASE("Test_Try_Guess_Duty_Cycle", "[processor][waveform-processor]") {
    double max_error = 0.1;
    double peakToPeak = 53.3333;
    double dutyCycle = 0.25;
    double frequency = 100000;

    Waveform voltageWaveform;
    voltageWaveform.set_time(std::vector<double>{0, dutyCycle / frequency, (dutyCycle - 0.01) / frequency, 1.0 / frequency, 1.0 / frequency});
    voltageWaveform.set_data(std::vector<double>{peakToPeak * (1 - dutyCycle), peakToPeak * (1 - dutyCycle), -peakToPeak * dutyCycle, -peakToPeak * dutyCycle, peakToPeak * (1 - dutyCycle)});

    double expectedValue = 0.25;

    auto dutyCycleGuessed = WaveformProcessor::try_guess_duty_cycle(voltageWaveform);
    REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(dutyCycleGuessed, max_error * expectedValue));
}

TEST_CASE("Test_Try_Guess_Sinusoidal", "[processor][waveform-processor][smoke-test]") {
    double max_error = 0.1;
    double peakToPeak = 53.3333;
    double dutyCycle = 0.5;
    double offset = 0;
    double frequency = 100000;
    auto label = WaveformLabel::SINUSOIDAL;

    ProcessedWaveform processed;
    processed.set_peak_to_peak(peakToPeak);
    processed.set_duty_cycle(dutyCycle);
    processed.set_offset(offset);
    processed.set_label(label);

    auto waveform = WaveformProcessor::create_waveform(processed, frequency);
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);

    auto calculatedProcessed = WaveformProcessor::calculate_basic_processed_data(waveform);

    REQUIRE(magic_enum::enum_name(label) == magic_enum::enum_name(guessedLabel));
    REQUIRE_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_peak_to_peak().value(), max_error * processed.get_peak_to_peak().value()));
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_duty_cycle().value(), max_error * processed.get_duty_cycle().value()));
    REQUIRE_THAT(processed.get_offset(), Catch::Matchers::WithinAbs(calculatedProcessed.get_offset(), max_error));
    REQUIRE(magic_enum::enum_name(calculatedProcessed.get_label()) == magic_enum::enum_name(processed.get_label()));
}

TEST_CASE("Test_Try_Guess_Triangular", "[processor][waveform-processor]") {
    double max_error = 0.1;
    double peakToPeak = 53.3333;
    double dutyCycle = 0.25;
    double offset = 0;
    double frequency = 100000;
    auto label = WaveformLabel::TRIANGULAR;

    ProcessedWaveform processed;
    processed.set_peak_to_peak(peakToPeak);
    processed.set_duty_cycle(dutyCycle);
    processed.set_offset(offset);
    processed.set_label(label);

    auto waveform = WaveformProcessor::create_waveform(processed, frequency);
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);

    auto calculatedProcessed = WaveformProcessor::calculate_basic_processed_data(waveform);

    REQUIRE(magic_enum::enum_name(label) == magic_enum::enum_name(guessedLabel));
    REQUIRE_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_peak_to_peak().value(), max_error * processed.get_peak_to_peak().value()));
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_duty_cycle().value(), max_error * processed.get_duty_cycle().value()));
    REQUIRE_THAT(processed.get_offset(), Catch::Matchers::WithinAbs(calculatedProcessed.get_offset(), max_error));
    REQUIRE(magic_enum::enum_name(calculatedProcessed.get_label()) == magic_enum::enum_name(processed.get_label()));
}

TEST_CASE("Test_Try_Guess_Unipolar_Triangular", "[processor][waveform-processor]") {
    double max_error = 0.1;
    double peakToPeak = 53.3333;
    double dutyCycle = 0.25;
    double offset = 0;
    double frequency = 100000;
    auto label = WaveformLabel::UNIPOLAR_TRIANGULAR;

    ProcessedWaveform processed;
    processed.set_peak_to_peak(peakToPeak);
    processed.set_duty_cycle(dutyCycle);
    processed.set_offset(offset);
    processed.set_label(label);

    auto waveform = WaveformProcessor::create_waveform(processed, frequency);
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);

    auto calculatedProcessed = WaveformProcessor::calculate_processed_data(waveform, frequency);

    double expectedAverage = (peakToPeak * dutyCycle / 2);
    REQUIRE(magic_enum::enum_name(label) == magic_enum::enum_name(guessedLabel));
    REQUIRE_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_peak_to_peak().value(), max_error * processed.get_peak_to_peak().value()));
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_duty_cycle().value(), max_error * processed.get_duty_cycle().value()));
    REQUIRE_THAT(0, Catch::Matchers::WithinAbs(calculatedProcessed.get_offset(), max_error));
    REQUIRE_THAT(expectedAverage, Catch::Matchers::WithinAbs(calculatedProcessed.get_average().value(), max_error * expectedAverage));
    REQUIRE(magic_enum::enum_name(calculatedProcessed.get_label()) == magic_enum::enum_name(processed.get_label()));
}

TEST_CASE("Test_Try_Guess_Unipolar_Rectangular", "[processor][waveform-processor]") {
    double max_error = 0.1;
    double peakToPeak = 53.3333;
    double dutyCycle = 0.25;
    double offset = 0;
    double frequency = 100000;
    auto label = WaveformLabel::UNIPOLAR_RECTANGULAR;

    ProcessedWaveform processed;
    processed.set_peak_to_peak(peakToPeak);
    processed.set_duty_cycle(dutyCycle);
    processed.set_offset(offset);
    processed.set_label(label);

    auto waveform = WaveformProcessor::create_waveform(processed, frequency);
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);

    auto calculatedProcessed = WaveformProcessor::calculate_processed_data(waveform, frequency);

    double expectedAverage = peakToPeak * dutyCycle;
    REQUIRE(magic_enum::enum_name(label) == magic_enum::enum_name(guessedLabel));
    REQUIRE_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_peak_to_peak().value(), max_error * processed.get_peak_to_peak().value()));
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_duty_cycle().value(), max_error * processed.get_duty_cycle().value()));
    REQUIRE_THAT(0, Catch::Matchers::WithinAbs(calculatedProcessed.get_offset(), max_error));
    REQUIRE_THAT(expectedAverage, Catch::Matchers::WithinAbs(calculatedProcessed.get_average().value(), max_error * expectedAverage));
    REQUIRE(magic_enum::enum_name(calculatedProcessed.get_label()) == magic_enum::enum_name(processed.get_label()));
}

TEST_CASE("Test_Try_Guess_Rectangular", "[processor][waveform-processor]") {
    double max_error = 0.1;
    double peakToPeak = 53.3333;
    double dutyCycle = 0.25;
    double offset = 0;
    double frequency = 100000;
    auto label = WaveformLabel::RECTANGULAR;

    ProcessedWaveform processed;
    processed.set_peak_to_peak(peakToPeak);
    processed.set_duty_cycle(dutyCycle);
    processed.set_offset(offset);
    processed.set_label(label);

    auto waveform = WaveformProcessor::create_waveform(processed, frequency);
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);

    auto calculatedProcessed = WaveformProcessor::calculate_basic_processed_data(waveform);

    double expectedOffset = 0;
    REQUIRE(magic_enum::enum_name(label) == magic_enum::enum_name(guessedLabel));
    REQUIRE_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_peak_to_peak().value(), max_error * processed.get_peak_to_peak().value()));
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_duty_cycle().value(), max_error * processed.get_duty_cycle().value()));
    REQUIRE_THAT(expectedOffset, Catch::Matchers::WithinAbs(calculatedProcessed.get_offset(), max_error));
    REQUIRE(magic_enum::enum_name(calculatedProcessed.get_label()) == magic_enum::enum_name(processed.get_label()));
}

TEST_CASE("Test_Try_Guess_Bipolar_Rectangular", "[processor][waveform-processor]") {
    double max_error = 0.2;
    double peakToPeak = 53.3333;
    double dutyCycle = 0.5;
    double offset = 0;
    double frequency = 100000;
    auto label = WaveformLabel::BIPOLAR_RECTANGULAR;

    ProcessedWaveform processed;
    processed.set_peak_to_peak(peakToPeak);
    processed.set_duty_cycle(dutyCycle);
    processed.set_offset(offset);
    processed.set_label(label);

    auto waveform = WaveformProcessor::create_waveform(processed, frequency);
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);

    auto calculatedProcessed = WaveformProcessor::calculate_basic_processed_data(waveform);

    double expectedOffset = 0;
    REQUIRE(magic_enum::enum_name(label) == magic_enum::enum_name(guessedLabel));
    REQUIRE_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_peak_to_peak().value(), max_error * processed.get_peak_to_peak().value()));
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_duty_cycle().value(), max_error * processed.get_duty_cycle().value()));
    REQUIRE_THAT(expectedOffset, Catch::Matchers::WithinAbs(calculatedProcessed.get_offset(), max_error));
    REQUIRE(magic_enum::enum_name(calculatedProcessed.get_label()) == magic_enum::enum_name(processed.get_label()));
}

TEST_CASE("Test_Try_Guess_Bipolar_Triangular", "[processor][waveform-processor]") {
    double max_error = 0.2;
    double peakToPeak = 53.3333;
    double dutyCycle = 0.5;
    double offset = 0;
    double frequency = 100000;
    auto label = WaveformLabel::BIPOLAR_TRIANGULAR;

    ProcessedWaveform processed;
    processed.set_peak_to_peak(peakToPeak);
    processed.set_duty_cycle(dutyCycle);
    processed.set_offset(offset);
    processed.set_label(label);

    auto waveform = WaveformProcessor::create_waveform(processed, frequency);
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);

    auto calculatedProcessed = WaveformProcessor::calculate_basic_processed_data(waveform);

    double expectedOffset = 0;
    REQUIRE(magic_enum::enum_name(label) == magic_enum::enum_name(guessedLabel));
    REQUIRE_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_peak_to_peak().value(), max_error * processed.get_peak_to_peak().value()));
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_duty_cycle().value(), max_error * processed.get_duty_cycle().value()));
    REQUIRE_THAT(expectedOffset, Catch::Matchers::WithinAbs(calculatedProcessed.get_offset(), max_error));
    REQUIRE(magic_enum::enum_name(calculatedProcessed.get_label()) == magic_enum::enum_name(processed.get_label()));
}

TEST_CASE("Test_Try_Guess_Flyback_Primary", "[processor][waveform-processor]") {
    double max_error = 0.1;
    double peakToPeak = 50;
    double dutyCycle = 0.25;
    double offset = 10;
    double frequency = 100000;
    auto label = WaveformLabel::FLYBACK_PRIMARY;

    ProcessedWaveform processed;
    processed.set_peak_to_peak(peakToPeak);
    processed.set_duty_cycle(dutyCycle);
    processed.set_offset(offset);
    processed.set_label(label);

    auto waveform = WaveformProcessor::create_waveform(processed, frequency);
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);

    auto calculatedProcessed = WaveformProcessor::calculate_basic_processed_data(waveform);

    REQUIRE(magic_enum::enum_name(label) == magic_enum::enum_name(guessedLabel));
    REQUIRE_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_peak_to_peak().value(), max_error * processed.get_peak_to_peak().value()));
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_duty_cycle().value(), max_error * processed.get_duty_cycle().value()));
    REQUIRE(magic_enum::enum_name(calculatedProcessed.get_label()) == magic_enum::enum_name(processed.get_label()));
}

TEST_CASE("Test_Try_Guess_Flyback_Secondary", "[processor][waveform-processor]") {
    double max_error = 0.1;
    double peakToPeak = 50;
    double dutyCycle = 0.25;
    double offset = 10;
    double frequency = 100000;
    auto label = WaveformLabel::FLYBACK_SECONDARY;

    ProcessedWaveform processed;
    processed.set_peak_to_peak(peakToPeak);
    processed.set_duty_cycle(dutyCycle);
    processed.set_offset(offset);
    processed.set_label(label);

    auto waveform = WaveformProcessor::create_waveform(processed, frequency);
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);

    auto calculatedProcessed = WaveformProcessor::calculate_basic_processed_data(waveform);

    REQUIRE(magic_enum::enum_name(label) == magic_enum::enum_name(guessedLabel));
    REQUIRE_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_peak_to_peak().value(), max_error * processed.get_peak_to_peak().value()));
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(calculatedProcessed.get_duty_cycle().value(), max_error * processed.get_duty_cycle().value()));
    REQUIRE(magic_enum::enum_name(calculatedProcessed.get_label()) == magic_enum::enum_name(processed.get_label()));
}

TEST_CASE("Test_Sample_And_Compress_Sinusoidal", "[processor][waveform-processor]") {
    Waveform waveform;
    std::vector<double> data;
    std::vector<double> time;
    double peakToPeak = 50;
    double offset = 0;
    size_t numberPointsSampledWaveforms = 69;
    for (size_t i = 0; i < numberPointsSampledWaveforms; ++i) {
        double angle = i * 2 * M_PI / numberPointsSampledWaveforms;
        time.push_back(angle);
        data.push_back((sin(angle) * peakToPeak / 2) + offset);
    }
    waveform.set_data(data);
    waveform.set_time(time);

    REQUIRE(!WaveformProcessor::is_waveform_sampled(waveform));

    auto sampledWaveform = WaveformProcessor::calculate_sampled_waveform(waveform, 1.0 / (2 * M_PI));  // open axis of 69 samples over a 2 pi s period
    REQUIRE(WaveformProcessor::is_waveform_sampled(sampledWaveform));
    REQUIRE(128UL == sampledWaveform.get_data().size());

    auto compressedWaveform = WaveformProcessor::compress_waveform(sampledWaveform);
    // ABT #1467: 115 -> 110. The open 69-sample axis is now closed periodically and the sine sampled
    // over the full 2 pi period, instead of being resampled onto (127/128) of it; the exact periodic
    // sine compresses to 110 points.
    REQUIRE(110UL == compressedWaveform.get_data().size());
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(compressedWaveform);
    REQUIRE(magic_enum::enum_name(WaveformLabel::SINUSOIDAL) == magic_enum::enum_name(guessedLabel));
}

TEST_CASE("Test_Compress_A_Closed_Axis_Of_128_Points_Spans_One_Period", "[processor][waveform-processor][abt-1467]") {
    // ABT #1467: a waveform given on 128 points over a CLOSED axis ([0, T], step T / 127) has the
    // size of a sampled one, so is_waveform_sampled says yes and the flux path compressed it.
    // compress_waveform assumed the sampled OPEN axis and appended the first point at t_127 + dt:
    // the flux then spanned 128 T / 127 and the core-loss split refused it ("time axis spans T + dt").
    // With the excitation frequency the closed axis is told apart and not closed twice.
    const double frequency = 100000;
    const double period = 1 / frequency;
    const size_t numberPoints = 128;
    auto sineOn = [&](double step) {
        std::vector<double> time, data;
        for (size_t i = 0; i < numberPoints; ++i) {
            time.push_back(i * step);
            data.push_back(sin(2 * std::numbers::pi * i * step / period));
        }
        Waveform waveform;
        waveform.set_time(time);
        waveform.set_data(data);
        return waveform;
    };
    auto closed = sineOn(period / (numberPoints - 1));
    auto open = sineOn(period / numberPoints);
    REQUIRE(WaveformProcessor::is_waveform_sampled(closed));
    REQUIRE(WaveformProcessor::is_waveform_sampled(open));

    for (const auto& [name, waveform] : {std::pair{"closed", closed}, std::pair{"open", open}}) {
        INFO(name << " axis");
        auto compressed = WaveformProcessor::compress_waveform(waveform, frequency);
        const auto time = compressed.get_time().value();
        CHECK(time.front() == 0);
        CHECK_THAT(time.back(), Catch::Matchers::WithinRel(period, 1e-12));
        CHECK_THAT(compressed.get_data().back(), Catch::Matchers::WithinAbs(compressed.get_data().front(), 1e-12));

        // The flux of a magnetizing current on that axis spans the same period.
        SignalDescriptor magnetizingCurrent;
        magnetizingCurrent.set_waveform(waveform);
        auto flux = MagneticField::calculate_magnetic_flux(magnetizingCurrent, 1e6, 10, frequency);
        const auto fluxTime = flux.get_waveform()->get_time().value();
        CHECK_THAT(fluxTime.back() - fluxTime.front(), Catch::Matchers::WithinRel(period, 1e-12));
        CHECK_NOTHROW(WaveformProcessor::check_time_axis_spans_one_period(fluxTime, frequency));
    }
}

namespace {
// 128 points of amplitude * sin(2 pi t / period) on a uniform axis of step period / stepsPerPeriod.
Waveform sine_on_128_points(double period, double amplitude, double stepsPerPeriod) {
    std::vector<double> time, data;
    for (size_t i = 0; i < 128; ++i) {
        const double t = period * static_cast<double>(i) / stepsPerPeriod;
        time.push_back(t);
        data.push_back(amplitude * sin(2 * std::numbers::pi * t / period));
    }
    Waveform waveform;
    waveform.set_time(time);
    waveform.set_data(data);
    return waveform;
}
} // namespace

TEST_CASE("Test_Harmonics_Of_A_Closed_128_Point_Axis_Are_Its_Knots_Series", "[processor][waveform-processor][abt-1879]") {
    // ABT #1879: 128 points on a CLOSED uniform axis ([0, T], step T / 127, last point = first),
    // as web-stored designs carry them, have the size of a sampled waveform. calculate_harmonics_data
    // read them as 128 OPEN samples, period 128 T / 127, so a pure sine leaked into every harmonic
    // (a1 0.4 % low, a2 about 1 %, a tail down to a64) and CoilMesher refused the design: the
    // waveform has no content, so no phase, at harmonics its MAS list claimed. A closed axis is a
    // knot list: its harmonics are the exact series of the 127-segment linear interpolant, whose
    // only content up to N/2 is the fundamental, amplitude * sinc^2(pi / 127).
    const double frequency = 200000;
    const double period = 1 / frequency;
    const double amplitude = 0.2256;
    auto waveform = sine_on_128_points(period, amplitude, 127);
    REQUIRE(WaveformProcessor::is_waveform_sampled(waveform));
    REQUIRE_FALSE(WaveformProcessor::check_time_axis_spans_one_period(waveform.get_time().value(), frequency));

    auto harmonics = WaveformProcessor::calculate_harmonics_data(waveform, frequency, false);
    const auto& amplitudes = harmonics.get_amplitudes();
    REQUIRE(amplitudes.size() == 65);
    for (size_t k = 0; k < amplitudes.size(); ++k) {
        CHECK(harmonics.get_frequencies()[k] == frequency * static_cast<double>(k));
    }
    const double x = std::numbers::pi / 127;
    const double interpolantFundamental = amplitude * (sin(x) / x) * (sin(x) / x);
    CHECK_THAT(amplitudes[1], Catch::Matchers::WithinRel(interpolantFundamental, 1e-9));
    // The interpolant's fundamental is the sine's to sinc^2(pi / 127) = 1 - 2.0e-4.
    CHECK_THAT(amplitudes[1], Catch::Matchers::WithinRel(amplitude, 2.1e-4));
    CHECK(amplitudes[0] < 1e-12 * amplitude);
    for (size_t k = 2; k < amplitudes.size(); ++k) {
        INFO("harmonic " << k);
        CHECK(amplitudes[k] < 1e-12 * amplitude);
    }
}

TEST_CASE("Test_Harmonics_Of_An_Open_128_Point_Axis_Are_Its_Samples_Series", "[processor][waveform-processor][abt-1879]") {
    // ABT #1879: the open axis ([0, T), step T / 128, MKF's own sampled convention) stays 128
    // samples. Their interpolant's series is the DFT times sinc^2(pi k / 128): a pure sine gives
    // amplitude * sinc^2(pi / 128) at the fundamental and nothing else up to N/2. Read as knots
    // (period = span = 127 T / 128), the same points would leak into every harmonic.
    const double frequency = 200000;
    const double period = 1 / frequency;
    const double amplitude = 0.2256;
    auto waveform = sine_on_128_points(period, amplitude, 128);
    REQUIRE(WaveformProcessor::is_waveform_sampled(waveform));
    REQUIRE(WaveformProcessor::check_time_axis_spans_one_period(waveform.get_time().value(), frequency));

    auto harmonics = WaveformProcessor::calculate_harmonics_data(waveform, frequency, false);
    const auto& amplitudes = harmonics.get_amplitudes();
    REQUIRE(amplitudes.size() == 65);
    const double x = std::numbers::pi / 128;
    CHECK_THAT(amplitudes[1], Catch::Matchers::WithinRel(amplitude * (sin(x) / x) * (sin(x) / x), 1e-12));
    for (size_t k = 2; k < amplitudes.size(); ++k) {
        INFO("harmonic " << k);
        CHECK(amplitudes[k] < 1e-12 * amplitude);
    }
}

TEST_CASE("Test_Harmonics_Of_A_128_Point_Uniform_Axis_Spanning_No_Period_Throw", "[processor][waveform-processor][abt-1879]") {
    // ABT #1879: open and closed are told apart against the excitation period; 128 uniform points
    // spanning neither T - dt nor T (here half the period) are refused, not read as either.
    const double frequency = 200000;
    auto waveform = sine_on_128_points(0.5 / frequency, 1, 127);
    CHECK_THROWS(WaveformProcessor::calculate_harmonics_data(waveform, frequency, false));
}

TEST_CASE("Test_Sample_And_Compress_Rectangular", "[processor][waveform-processor]") {
    Waveform waveform;
    waveform.set_data(std::vector<double>({-2.5, 7.5, 7.5, -2.5, -2.5}));
    waveform.set_time(std::vector<double>({0, 0, 0.0000025, 0.0000025, 0.00001}));

    REQUIRE(!WaveformProcessor::is_waveform_sampled(waveform));

    auto sampledWaveform = WaveformProcessor::calculate_sampled_waveform(waveform, 100000);
    REQUIRE(WaveformProcessor::is_waveform_sampled(sampledWaveform));
    REQUIRE(128UL == sampledWaveform.get_data().size());

    auto compressedWaveform = WaveformProcessor::compress_waveform(sampledWaveform);
    REQUIRE(5UL == compressedWaveform.get_data().size());
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(compressedWaveform);
    REQUIRE(magic_enum::enum_name(WaveformLabel::RECTANGULAR) == magic_enum::enum_name(guessedLabel));
}

TEST_CASE("Test_Sample_And_Compress_Triangular", "[processor][waveform-processor]") {
    Waveform waveform;
    waveform.set_data(std::vector<double>({-5, 5, -5}));
    waveform.set_time(std::vector<double>({0, 0.0000025, 0.00001}));

    REQUIRE(!WaveformProcessor::is_waveform_sampled(waveform));

    auto sampledWaveform = WaveformProcessor::calculate_sampled_waveform(waveform, 100000);
    REQUIRE(WaveformProcessor::is_waveform_sampled(sampledWaveform));
    REQUIRE(128UL == sampledWaveform.get_data().size());

    auto compressedWaveform = WaveformProcessor::compress_waveform(sampledWaveform);
    REQUIRE(3UL == compressedWaveform.get_data().size());
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(compressedWaveform);
    REQUIRE(magic_enum::enum_name(WaveformLabel::TRIANGULAR) == magic_enum::enum_name(guessedLabel));
}

TEST_CASE("Test_Sample_And_Compress_Unipolar_Triangular", "[processor][waveform-processor]") {
    Waveform waveform;
    waveform.set_data(std::vector<double>({10, 60, 10, 10}));
    waveform.set_time(std::vector<double>({0, 0.0000025, 0.0000025, 0.00001}));

    REQUIRE(!WaveformProcessor::is_waveform_sampled(waveform));

    auto sampledWaveform = WaveformProcessor::calculate_sampled_waveform(waveform, 100000);
    REQUIRE(WaveformProcessor::is_waveform_sampled(sampledWaveform));
    REQUIRE(128UL == sampledWaveform.get_data().size());

    auto compressedWaveform = WaveformProcessor::compress_waveform(sampledWaveform);
    REQUIRE(4UL == compressedWaveform.get_data().size());
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(compressedWaveform);
    REQUIRE(magic_enum::enum_name(WaveformLabel::UNIPOLAR_TRIANGULAR) == magic_enum::enum_name(guessedLabel));
}

TEST_CASE("Test_Sample_And_Compress_Unipolar_Rectangular", "[processor][waveform-processor]") {
    Waveform waveform;
    waveform.set_data(std::vector<double>({10, 60, 60, 10, 10}));
    waveform.set_time(std::vector<double>({0, 0, 0.0000025, 0.0000025, 0.00001}));

    REQUIRE(!WaveformProcessor::is_waveform_sampled(waveform));

    auto sampledWaveform = WaveformProcessor::calculate_sampled_waveform(waveform, 100000);
    REQUIRE(WaveformProcessor::is_waveform_sampled(sampledWaveform));
    REQUIRE(128UL == sampledWaveform.get_data().size());

    auto compressedWaveform = WaveformProcessor::compress_waveform(sampledWaveform);
    REQUIRE(5UL == compressedWaveform.get_data().size());
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(compressedWaveform);
    REQUIRE(magic_enum::enum_name(WaveformLabel::UNIPOLAR_RECTANGULAR) == magic_enum::enum_name(guessedLabel));
}

TEST_CASE("Test_Sample_And_Compress_Bipolar_Rectangular", "[processor][waveform-processor]") {
    Waveform waveform;
    waveform.set_data(std::vector<double>({0, 0, 25, 25, 0, 0, -25, -25, 0, 0}));
    waveform.set_time(std::vector<double>({0, 1.25e-6, 1.25e-6, 3.75e-6, 3.75e-6, 6.25e-6, 6.25e-6, 8.75e-6, 8.75e-6, 10e-6}));

    REQUIRE(!WaveformProcessor::is_waveform_sampled(waveform));

    auto sampledWaveform = WaveformProcessor::calculate_sampled_waveform(waveform, 100000);
    REQUIRE(WaveformProcessor::is_waveform_sampled(sampledWaveform));
    REQUIRE(128UL == sampledWaveform.get_data().size());

    auto compressedWaveform = WaveformProcessor::compress_waveform(sampledWaveform);
    REQUIRE(10UL == compressedWaveform.get_data().size());
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(compressedWaveform);
    REQUIRE(magic_enum::enum_name(WaveformLabel::BIPOLAR_RECTANGULAR) == magic_enum::enum_name(guessedLabel));
}

TEST_CASE("Test_Sample_And_Compress_Flyback_Primary", "[processor][waveform-processor]") {
    Waveform waveform;
    waveform.set_data(std::vector<double>({0, 30, 80, 0, 0}));
    waveform.set_time(std::vector<double>({0, 0, 1.4e-6, 1.4e-6, 0.00001}));

    REQUIRE(!WaveformProcessor::is_waveform_sampled(waveform));

    auto sampledWaveform = WaveformProcessor::calculate_sampled_waveform(waveform, 100000);
    REQUIRE(WaveformProcessor::is_waveform_sampled(sampledWaveform));
    REQUIRE(128UL == sampledWaveform.get_data().size());

    auto compressedWaveform = WaveformProcessor::compress_waveform(sampledWaveform);
    REQUIRE(5UL == compressedWaveform.get_data().size());
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(compressedWaveform);
    REQUIRE(magic_enum::enum_name(WaveformLabel::FLYBACK_PRIMARY) == magic_enum::enum_name(guessedLabel));
}

TEST_CASE("Test_Sample_And_Compress_Flyback_Secondary", "[processor][waveform-processor]") {
    Waveform waveform;
    waveform.set_data(std::vector<double>({0, 0, 80, 30, 0}));
    waveform.set_time(std::vector<double>({0, 1.4e-6, 1.4e-6, 0.00001, 0.00001}));

    REQUIRE(!WaveformProcessor::is_waveform_sampled(waveform));

    auto sampledWaveform = WaveformProcessor::calculate_sampled_waveform(waveform, 100000);
    REQUIRE(WaveformProcessor::is_waveform_sampled(sampledWaveform));
    REQUIRE(128UL == sampledWaveform.get_data().size());

    auto compressedWaveform = WaveformProcessor::compress_waveform(sampledWaveform);
    REQUIRE(5UL == compressedWaveform.get_data().size());
    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(compressedWaveform);
    REQUIRE(magic_enum::enum_name(WaveformLabel::FLYBACK_SECONDARY) == magic_enum::enum_name(guessedLabel));
}

// Direct smoke test for complete_excitation (ported from Topology). It builds
// primary current/voltage waveforms with create_waveform and confirms
// complete_excitation populates a full OperatingPointExcitation (sampled
// waveform + harmonics + processed) for both signals.
TEST_CASE("Test_Complete_Excitation_Smoke", "[processor][waveform-processor][smoke-test]") {
    double frequency = 100000;

    auto currentWaveform = WaveformProcessor::create_waveform(WaveformLabel::TRIANGULAR, 10, frequency, 0.5);
    auto voltageWaveform = WaveformProcessor::create_waveform(WaveformLabel::RECTANGULAR, 100, frequency, 0.5);

    auto excitation = WaveformProcessor::complete_excitation(currentWaveform, voltageWaveform, frequency, "Primary");

    REQUIRE(excitation.get_frequency() == frequency);
    REQUIRE(excitation.get_name().value() == "Primary");

    REQUIRE(excitation.get_current());
    REQUIRE(excitation.get_current()->get_waveform());
    REQUIRE(excitation.get_current()->get_harmonics());
    REQUIRE(excitation.get_current()->get_processed());
    REQUIRE(WaveformProcessor::is_waveform_sampled(excitation.get_current()->get_waveform().value()));

    REQUIRE(excitation.get_voltage());
    REQUIRE(excitation.get_voltage()->get_waveform());
    REQUIRE(excitation.get_voltage()->get_harmonics());
    REQUIRE(excitation.get_voltage()->get_processed());
    REQUIRE(WaveformProcessor::is_waveform_sampled(excitation.get_voltage()->get_waveform().value()));
}

// --- ABT #602 -------------------------------------------------------------
// An imported (SPICE-simulated) waveform used to be classified SINUSOIDAL no
// matter its shape, because the sine-fit error was divided by N twice: `area`
// accumulated a SUM while `error` was averaged. At N = 512 the 5% acceptance
// threshold became an effective 2560% relative error, so CUSTOM was
// unreachable. try_guess_duty_cycle then returned the canonical 0.5 for the
// SINUSOIDAL label without ever looking at the samples — a user importing a
// FlyBuck switch-node voltage with a ~21% duty was shown 50%.
//
// The rectangle below mimics the reported waveform: +15.086 V for 20.7% of the
// period and -3.92 V for the rest, with finite (2-sample) edges so it looks
// like real simulator output rather than an ideal step.
namespace {
// `ripple` reproduces what makes real simulator output different from an ideal
// rectangle: the plateaus are not flat, so compress_waveform cannot collapse the
// signal to the 5 vertices the RECTANGULAR branch needs (the reported file
// compressed to 61 points). With ripple = 0 this builds the ideal rectangle,
// which SHOULD still be recognised as RECTANGULAR.
Waveform build_imported_rectangle(size_t numberPoints, double dutyCycle, double high, double low,
                                  double period, double ripple) {
    std::vector<double> data;
    std::vector<double> time;
    size_t pointsHigh = static_cast<size_t>(numberPoints * dutyCycle);
    for (size_t i = 0; i < numberPoints; ++i) {
        double value = (i < pointsHigh) ? high : low;
        // Two-sample linear edges, as a finite-slew simulator export would have.
        if (i == pointsHigh || i == pointsHigh + 1) {
            value = high + (low - high) * (i - pointsHigh + 1) / 3.0;
        }
        // Deterministic plateau ripple — no rand(), so the test cannot flake.
        value += ripple * sin(2 * 3.14159265358979323846 * i * 7 / numberPoints);
        data.push_back(value);
        time.push_back(period * i / numberPoints);
    }
    Waveform waveform;
    waveform.set_data(data);
    waveform.set_time(time);
    return waveform;
}
}  // namespace

TEST_CASE("Test_Ideal_Rectangle_Still_Recognised_As_Rectangular", "[processor][waveform-processor]") {
    // The clean case must keep using the analytical vertex path, duty and all.
    auto waveform = build_imported_rectangle(512, 0.207, 15.086, -3.92, 1.0 / 300000, 0.0);

    auto processed = WaveformProcessor::calculate_basic_processed_data(waveform);
    REQUIRE(magic_enum::enum_name(processed.get_label()) == magic_enum::enum_name(WaveformLabel::RECTANGULAR));
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(0.207, 0.01));
}

TEST_CASE("Test_Imported_Rectangle_Is_Custom_Not_Sinusoidal", "[processor][waveform-processor]") {
    // 0.25 V of plateau ripple on a 19 V swing (~1.3%), matching the reported file.
    auto waveform = build_imported_rectangle(512, 0.207, 15.086, -3.92, 1.0 / 300000, 0.25);

    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);
    REQUIRE(magic_enum::enum_name(guessedLabel) == magic_enum::enum_name(WaveformLabel::CUSTOM));

    auto processed = WaveformProcessor::calculate_basic_processed_data(waveform);
    REQUIRE(magic_enum::enum_name(processed.get_label()) == magic_enum::enum_name(WaveformLabel::CUSTOM));
    // Measured, not assumed: the duty must track the real high time, not be 0.5.
    REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(0.207, 0.01));
}

TEST_CASE("Test_Imported_Sine_Still_Classifies_Sinusoidal", "[processor][waveform-processor]") {
    // The other side of the fix: tightening the error metric must not cost us
    // the genuine sine, or every analytical path would start reporting CUSTOM.
    std::vector<double> data;
    std::vector<double> time;
    const size_t numberPoints = 512;
    const double period = 1.0 / 300000;
    for (size_t i = 0; i < numberPoints; ++i) {
        data.push_back(3.0 * sin(2 * 3.14159265358979323846 * i / numberPoints) + 1.0);
        time.push_back(period * i / numberPoints);
    }
    Waveform waveform;
    waveform.set_data(data);
    waveform.set_time(time);

    auto guessedLabel = WaveformProcessor::try_guess_waveform_label(waveform);
    REQUIRE(magic_enum::enum_name(guessedLabel) == magic_enum::enum_name(WaveformLabel::SINUSOIDAL));
}

TEST_CASE("Test_Phase_Shifted_Non_Sine_Stays_Custom", "[processor][waveform-processor]") {
    // Guarding the other direction: making the comparison phase-aware must not
    // let a triangle or a square through as a sine. Both sit around 0.27-0.36
    // mean relative error against their own best-phase sine, far above the 0.05
    // the classifier accepts, at every phase.
    const double pi = 3.14159265358979323846;
    const size_t numberPoints = 512;
    const double period = 1.0 / 100000;

    for (double shift : {0.0, 0.125, 0.25, 0.5, 0.8}) {
        std::vector<double> triangle;
        std::vector<double> square;
        std::vector<double> time;
        for (size_t i = 0; i < numberPoints; ++i) {
            double positionInPeriod = std::fmod(double(i) / numberPoints + shift, 1.0);
            triangle.push_back(positionInPeriod < 0.5 ? 4 * positionInPeriod - 1 : 3 - 4 * positionInPeriod);
            square.push_back(positionInPeriod < 0.5 ? 1.0 : -1.0);
            time.push_back(period * i / numberPoints);
        }
        // Sampled at 512 points these are imported data, not the 3- and 5-point
        // analytical shapes the vertex tests recognise, so CUSTOM is the honest
        // answer — the point here is that it is never SINUSOIDAL.
        for (const auto& data : {triangle, square}) {
            Waveform waveform;
            waveform.set_data(data);
            waveform.set_time(time);

            INFO("shift " << shift << " of a period");
            REQUIRE(magic_enum::enum_name(WaveformProcessor::try_guess_waveform_label(waveform)) !=
                    magic_enum::enum_name(WaveformLabel::SINUSOIDAL));
        }
    }
}

TEST_CASE("Test_Triangular_Recognised_At_Every_Duty", "[processor][waveform-processor]") {
    // A triangle's apex only lands ON a sample when the duty divides the sample
    // count. At any other duty compression cannot pick one vertex, emits both
    // neighbours, and the 3-point test missed a mathematically perfect triangle:
    // an ideal 1024-point triangle was TRIANGULAR at duty 0.5 and CUSTOM at 0.1,
    // 0.2, 0.3, 0.7 and 0.8.
    //
    // The duty came out wrong with it. Falling through to CUSTOM sent the
    // measurement to the mid-level crossing, which a triangle crosses halfway up
    // and halfway down whatever its ramps — so every duty reported 0.5.
    const size_t numberPoints = 1024;
    const double period = 1.0 / 100000;

    for (double duty : {0.1, 0.2, 0.3, 0.5, 0.7, 0.8}) {
        std::vector<double> data;
        std::vector<double> time;
        for (size_t i = 0; i < numberPoints; ++i) {
            double position = double(i) / numberPoints;
            data.push_back(position < duty ? (position / duty) * 2 - 1
                                           : 1 - ((position - duty) / (1 - duty)) * 2);
            time.push_back(period * i / numberPoints);
        }
        Waveform waveform;
        waveform.set_data(data);
        waveform.set_time(time);

        INFO("duty " << duty);
        auto processed = WaveformProcessor::calculate_basic_processed_data(waveform);
        REQUIRE(magic_enum::enum_name(processed.get_label()) ==
                magic_enum::enum_name(WaveformLabel::TRIANGULAR));
        REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(duty, 0.01));
    }
}

TEST_CASE("Test_Rectangular_Duty_Unaffected_By_Triangle_Path", "[processor][waveform-processor]") {
    // The control for the test above: rectangles already reported their duty
    // correctly, and the triangle work must not disturb either the label or the
    // measurement. A rectangle's duty IS its mid-level crossing.
    const size_t numberPoints = 1024;
    const double period = 1.0 / 100000;

    for (double duty : {0.2, 0.5, 0.8}) {
        std::vector<double> data;
        std::vector<double> time;
        for (size_t i = 0; i < numberPoints; ++i) {
            data.push_back(double(i) / numberPoints < duty ? 1.0 : -1.0);
            time.push_back(period * i / numberPoints);
        }
        Waveform waveform;
        waveform.set_data(data);
        waveform.set_time(time);

        INFO("duty " << duty);
        auto processed = WaveformProcessor::calculate_basic_processed_data(waveform);
        REQUIRE(magic_enum::enum_name(processed.get_label()) ==
                magic_enum::enum_name(WaveformLabel::RECTANGULAR));
        REQUIRE_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(duty, 0.01));
    }
}

TEST_CASE("Test_Noisy_Triangle_Still_Triangular_And_Noisy_Sine_Still_Sinusoidal",
          "[processor][waveform-processor]") {
    // Measured data never survives the vertex tests: noise above about 1e-6
    // relative leaves a real triangle compressing to 27-32 points, never 3, so
    // TRIANGULAR was unreachable for anything measured. A quarter of the
    // CoreDataX exchange is triangular and was reaching CUSTOM this way.
    //
    // The tolerance path recognises it, and must not do so by stealing sines.
    const double pi = 3.14159265358979323846;
    const size_t numberPoints = 1024;
    const double period = 1.0 / 100000;
    std::mt19937 generator(20260905);

    for (double noise : {1e-5, 1e-4, 1e-3}) {
        std::normal_distribution<double> jitter(0.0, noise);
        std::vector<double> triangle;
        std::vector<double> sine;
        std::vector<double> time;
        for (size_t i = 0; i < numberPoints; ++i) {
            double position = double(i) / numberPoints;
            triangle.push_back((position < 0.3 ? (position / 0.3) * 2 - 1
                                               : 1 - ((position - 0.3) / 0.7) * 2) + jitter(generator));
            sine.push_back(sin(2 * pi * position) + jitter(generator));
            time.push_back(period * i / numberPoints);
        }

        INFO("relative noise " << noise);
        Waveform noisyTriangle;
        noisyTriangle.set_data(triangle);
        noisyTriangle.set_time(time);
        auto triangleProcessed = WaveformProcessor::calculate_basic_processed_data(noisyTriangle);
        REQUIRE(magic_enum::enum_name(triangleProcessed.get_label()) ==
                magic_enum::enum_name(WaveformLabel::TRIANGULAR));
        REQUIRE_THAT(triangleProcessed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(0.3, 0.02));

        Waveform noisySine;
        noisySine.set_data(sine);
        noisySine.set_time(time);
        REQUIRE(magic_enum::enum_name(WaveformProcessor::try_guess_waveform_label(noisySine)) ==
                magic_enum::enum_name(WaveformLabel::SINUSOIDAL));
    }
}

TEST_CASE("Test_Sampled_Sine_Classifies_Sinusoidal_At_Any_Phase", "[processor][waveform-processor]") {
    // The reference sine was built at phase zero, so a perfect sine that did not
    // start at a rising zero crossing was compared against a rotated reference and
    // came back CUSTOM — a cosine was never recognised as a sine at all. Every
    // analytical waveform MKF generates itself starts at a rising zero crossing,
    // so nothing here presented a shifted one.
    //
    // Goes through calculate_basic_processed_data on purpose. An earlier attempt
    // at this was verified only through try_guess_waveform_label on the raw
    // samples, passed, and still broke every real import — because
    // calculate_basic_processed_data used to classify from the COMPRESSED
    // waveform, which no phase or distortion measure can be taken on.
    const double pi = 3.14159265358979323846;
    const size_t numberPoints = 1024;
    const double period = 1.0 / 100000;

    for (double phaseDegrees : {0.0, 45.0, 90.0, 180.0, 270.0, 290.0, 327.0}) {
        std::vector<double> data;
        std::vector<double> time;
        for (size_t i = 0; i < numberPoints; ++i) {
            data.push_back(0.1 * sin(2 * pi * i / numberPoints + phaseDegrees * pi / 180) + 0.02);
            time.push_back(period * i / numberPoints);
        }
        Waveform waveform;
        waveform.set_data(data);
        waveform.set_time(time);

        INFO("phase " << phaseDegrees << " degrees");
        REQUIRE(magic_enum::enum_name(WaveformProcessor::calculate_basic_processed_data(waveform).get_label()) ==
                magic_enum::enum_name(WaveformLabel::SINUSOIDAL));
    }
}

TEST_CASE("Test_Phase_Shifted_Non_Sine_Never_Sinusoidal", "[processor][waveform-processor]") {
    // Guarding the other direction: a phase-aware comparison must not start
    // admitting triangles and squares. Which named label they land on is the
    // vertex tests' business; the invariant here is that neither is ever called a
    // sine, at any shift.
    const size_t numberPoints = 1024;
    const double period = 1.0 / 100000;

    for (double shift : {0.0, 0.125, 0.25, 0.375, 0.5}) {
        std::vector<double> triangle;
        std::vector<double> square;
        std::vector<double> time;
        for (size_t i = 0; i < numberPoints; ++i) {
            double positionInPeriod = std::fmod(double(i) / numberPoints + shift, 1.0);
            triangle.push_back(positionInPeriod < 0.5 ? 4 * positionInPeriod - 1 : 3 - 4 * positionInPeriod);
            square.push_back(positionInPeriod < 0.5 ? 1.0 : -1.0);
            time.push_back(period * i / numberPoints);
        }
        for (const auto& data : {triangle, square}) {
            Waveform waveform;
            waveform.set_data(data);
            waveform.set_time(time);

            INFO("shift " << shift << " of a period");
            REQUIRE(magic_enum::enum_name(WaveformProcessor::calculate_basic_processed_data(waveform).get_label()) !=
                    magic_enum::enum_name(WaveformLabel::SINUSOIDAL));
        }
    }
}

// An LTspice export with a fine time step carries hundreds of thousands of points in one switching
// period. Sampling restarted its segment search from the first point for every sample, so the cost
// was O(N*M): 400k points spent over two minutes in the web engine, whose watchdog then killed the
// import. With the search resuming where the previous sample stopped this is milliseconds; the bound
// is generous so machine load cannot flake it, and still two orders of magnitude under the old cost.
TEST_CASE("Test_Sampled_Waveform_Dense_Import_Is_Linear", "[processor][waveform-processor]") {
    const size_t numberPoints = 400000;
    const double period = 1.0 / 45000;
    std::vector<double> time(numberPoints);
    std::vector<double> data(numberPoints);
    for (size_t i = 0; i < numberPoints; ++i) {
        time[i] = period * static_cast<double>(i) / static_cast<double>(numberPoints - 1);
        double phase = time[i] / period;
        data[i] = phase < 0.4? 2 + phase / 0.4 : 3 - (phase - 0.4) / 0.6;
    }
    Waveform waveform;
    waveform.set_time(time);
    waveform.set_data(data);

    auto start = std::chrono::steady_clock::now();
    auto sampledWaveform = WaveformProcessor::calculate_sampled_waveform(waveform, 45000);
    double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

    REQUIRE(sampledWaveform.get_data().size() == 524288);
    REQUIRE(seconds < 5);
    auto sampledTime = sampledWaveform.get_time().value();
    for (size_t i = 0; i < sampledTime.size(); i += 4099) {
        double phase = sampledTime[i] / period;
        double expected = phase < 0.4? 2 + phase / 0.4 : 3 - (phase - 0.4) / 0.6;
        CHECK_THAT(sampledWaveform.get_data()[i], Catch::Matchers::WithinAbs(expected, 1e-6));
    }
}

// Resuming the search must not change which segment an instant lands in: still the FIRST one that
// holds it, including on zero-length segments (repeated timestamps, as in FLYBACK_PRIMARY) where the
// value on the left of the step is the one taken. Compared against the full search it replaced.
TEST_CASE("Test_Sampled_Waveform_Matches_Full_Search", "[processor][waveform-processor]") {
    std::vector<double> time = {0, 0, 1e-6, 2.5e-6, 2.5e-6, 2.5e-6, 4e-6, 7e-6, 7e-6, 1e-5};
    std::vector<double> data = {-3, 5, 6, 7.5, -2.5, 1, 0.5, -1, 4, -3};
    Waveform waveform;
    waveform.set_time(time);
    waveform.set_data(data);

    auto sampledWaveform = WaveformProcessor::calculate_sampled_waveform(waveform, 1e5, 1024);
    auto sampledTime = sampledWaveform.get_time().value();
    REQUIRE(sampledTime.size() == 1024);

    for (size_t i = 0; i < sampledTime.size(); ++i) {
        std::optional<double> expected;
        for (size_t k = 0; k + 1 < time.size() && !expected; ++k) {
            if (time[k + 1] == time[k]) {
                if (sampledTime[i] == time[k]) {
                    expected = data[k];
                }
            }
            else if (time[k] <= sampledTime[i] && sampledTime[i] <= time[k + 1]) {
                double proportion = (sampledTime[i] - time[k]) / (time[k + 1] - time[k]);
                expected = data[k] + (data[k + 1] - data[k]) * proportion;
            }
        }
        REQUIRE(expected);
        REQUIRE_THAT(sampledWaveform.get_data()[i], Catch::Matchers::WithinAbs(expected.value(), 1e-12));
    }
}

// ABT #1325: a caller can cap how many samples a dense waveform keeps. Capped, the samples are
// still exact on a piecewise-linear waveform; the cap never goes below what was requested, and a
// cap that the FFT could not take is refused.
TEST_CASE("Test_Sampled_Waveform_Capped_At_Maximum_Number_Points", "[processor][waveform-processor]") {
    const size_t numberPoints = 400000;
    const double period = 1.0 / 45000;
    std::vector<double> time(numberPoints);
    std::vector<double> data(numberPoints);
    for (size_t i = 0; i < numberPoints; ++i) {
        time[i] = period * static_cast<double>(i) / static_cast<double>(numberPoints - 1);
        double phase = time[i] / period;
        data[i] = phase < 0.4? 2 + phase / 0.4 : 3 - (phase - 0.4) / 0.6;
    }
    Waveform waveform;
    waveform.set_time(time);
    waveform.set_data(data);

    auto capped = WaveformProcessor::calculate_sampled_waveform(waveform, 45000, std::nullopt, 128, 8192);
    REQUIRE(capped.get_data().size() == 8192);
    auto cappedTime = capped.get_time().value();
    for (size_t i = 0; i < cappedTime.size(); i += 97) {
        double phase = cappedTime[i] / period;
        double expected = phase < 0.4? 2 + phase / 0.4 : 3 - (phase - 0.4) / 0.6;
        CHECK_THAT(capped.get_data()[i], Catch::Matchers::WithinAbs(expected, 1e-6));
    }

    auto requestedAboveCap = WaveformProcessor::calculate_sampled_waveform(waveform, 45000, 16384, 128, 8192);
    REQUIRE(requestedAboveCap.get_data().size() == 16384);

    REQUIRE_THROWS_AS(WaveformProcessor::calculate_sampled_waveform(waveform, 45000, std::nullopt, 128, 6000), std::invalid_argument);
}

// ABT #1325: calculate_instantaneous_power averaged |v*i| over the first 128 samples whatever the
// waveforms carried, so an imported waveform (8192 samples) was averaged over 1.6 % of its period.
// Square voltage (+24 V for 40 %, -12 V after) across a triangular current (2 -> 3 -> 2 A):
// mean |v*i| = 0.4 * 24 * 2.5 + 0.6 * 12 * 2.5 = 42 W.
TEST_CASE("Test_Instantaneous_Power_Averages_The_Whole_Period", "[processor][inputs][smoke-test]") {
    const double frequency = 45000;
    const double period = 1 / frequency;
    const size_t numberPoints = 8192;
    std::vector<double> time, voltage, current;
    for (size_t i = 0; i < numberPoints; ++i) {
        double t = period * static_cast<double>(i) / numberPoints;
        double phase = t / period;
        time.push_back(t);
        voltage.push_back(phase < 0.4? 24 : -12);
        current.push_back(phase < 0.4? 2 + phase / 0.4 : 3 - (phase - 0.4) / 0.6);
    }
    OperatingPointExcitation excitation;
    excitation.set_frequency(frequency);
    SignalDescriptor voltageSignal, currentSignal;
    Waveform voltageWaveform, currentWaveform;
    voltageWaveform.set_time(time);
    voltageWaveform.set_data(voltage);
    currentWaveform.set_time(time);
    currentWaveform.set_data(current);
    voltageSignal.set_waveform(voltageWaveform);
    currentSignal.set_waveform(currentWaveform);
    excitation.set_voltage(voltageSignal);
    excitation.set_current(currentSignal);

    REQUIRE_THAT(OpenMagnetics::Inputs::calculate_instantaneous_power(excitation), Catch::Matchers::WithinRel(42.0, 1e-3));
}

// --- ABT #1460 ------------------------------------------------------------
// Harmonics come from the exact Fourier series of the piecewise-linear knots, not from a
// 128-point DFT that folds everything above harmonic 64 back onto 1..63. A switched current
// decays as 1/k, so the aliased high harmonics read up to ~1.5x high and inflated litz
// proximity loss by 11-17% on flyback waveforms.
namespace {
std::vector<double> exact_amplitudes(const std::vector<double>& time, const std::vector<double>& data, size_t numberHarmonics) {
    auto coefficients = WaveformProcessor::calculate_exact_fourier_coefficients(time, data, numberHarmonics);
    std::vector<double> amplitudes{std::abs(coefficients[0])};
    for (size_t k = 1; k < coefficients.size(); ++k) {
        amplitudes.push_back(2 * std::abs(coefficients[k]));
    }
    return amplitudes;
}
double sinc_pi(double x) { return x == 0 ? 1.0 : std::sin(std::numbers::pi * x) / (std::numbers::pi * x); }
}  // namespace

TEST_CASE("Test_Exact_Harmonics_Analytic_Series", "[processor][waveform-processor][harmonics]") {
    const double period = 1e-5;
    const double amplitude = 3.0;
    const size_t numberHarmonics = 64;

    SECTION("Square wave: 4A/(pi k) at odd k, 0 at even k") {
        auto a = exact_amplitudes({0, period / 2, period / 2, period}, {amplitude, amplitude, -amplitude, -amplitude}, numberHarmonics);
        REQUIRE(a.size() == numberHarmonics + 1);
        CHECK(std::fabs(a[0]) < 1e-12);
        for (size_t k = 1; k <= numberHarmonics; ++k) {
            double expected = (k % 2 == 1) ? 4 * amplitude / (std::numbers::pi * static_cast<double>(k)) : 0.0;
            CHECK(std::fabs(a[k] - expected) < 1e-9);
        }
    }
    SECTION("Triangle: 8A/(pi^2 k^2) at odd k, 0 at even k") {
        auto a = exact_amplitudes({0, period / 2, period}, {-amplitude, amplitude, -amplitude}, numberHarmonics);
        CHECK(std::fabs(a[0]) < 1e-12);
        for (size_t k = 1; k <= numberHarmonics; ++k) {
            double kDouble = static_cast<double>(k);
            double expected = (k % 2 == 1) ? 8 * amplitude / (std::numbers::pi * std::numbers::pi * kDouble * kDouble) : 0.0;
            CHECK(std::fabs(a[k] - expected) < 1e-9);
        }
    }
    SECTION("Trapezoid: box (rise + top) convolved with box (rise)") {
        const double rise = 0.07 * period;
        const double top = 0.31 * period;
        auto a = exact_amplitudes({0, rise, rise + top, 2 * rise + top, period}, {0, amplitude, amplitude, 0, 0}, numberHarmonics);
        const double width = (rise + top) / period;
        CHECK(std::fabs(a[0] - amplitude * width) < 1e-9);
        for (size_t k = 1; k <= numberHarmonics; ++k) {
            double kDouble = static_cast<double>(k);
            double expected = 2 * amplitude * width * std::fabs(sinc_pi(kDouble * width) * sinc_pi(kDouble * rise / period));
            CHECK(std::fabs(a[k] - expected) < 1e-9);
        }
    }
}

TEST_CASE("Test_Exact_Harmonics_Flyback_DCM_Against_Fine_DFT", "[processor][waveform-processor][harmonics]") {
    // A DCM flyback-like current: a ramp that steps down, a step up into a falling ramp, an
    // idle stretch, and a step back at the period boundary.
    const double period = 1e-5;
    // The step sits on the reference's sample grid (0.375 = 24576 / 65536) so its mid-step
    // sample is exact; the kink at 0.85 T is off-grid.
    const std::vector<double> time = {0, 0.375 * period, 0.375 * period, 0.85 * period, period};
    const std::vector<double> data = {0.2, 2.0, 3.1, 0, 0};
    auto exact = exact_amplitudes(time, data, 64);

    // Reference: the plain DFT of 65536 point samples (data only, so the legacy path), taking
    // the mid-step value where a sample lands on a step. Its aliasing error is ~A/(pi N).
    const size_t numberSamples = 65536;
    std::vector<double> samples(numberSamples);
    for (size_t n = 0; n < numberSamples; ++n) {
        double t = period * static_cast<double>(n) / static_cast<double>(numberSamples);
        if (n == 0) {
            samples[n] = 0.5 * (data.back() + data.front());
        }
        else if (n == 24576) {
            samples[n] = 0.5 * (data[1] + data[2]);
        }
        else if (t < time[1]) {
            samples[n] = data[0] + (data[1] - data[0]) * t / time[1];
        }
        else if (t < time[3]) {
            samples[n] = data[2] + (data[3] - data[2]) * (t - time[2]) / (time[3] - time[2]);
        }
        else {
            samples[n] = 0;
        }
    }
    Waveform sampled;
    sampled.set_data(samples);
    auto reference = WaveformProcessor::calculate_harmonics_data(sampled, 1 / period, false);
    for (size_t k = 1; k <= 64; ++k) {
        INFO("harmonic " << k << ": exact " << exact[k] << ", 65536-point DFT " << reference.get_amplitudes()[k]);
        CHECK(std::fabs(exact[k] - reference.get_amplitudes()[k]) <= 1e-3 * reference.get_amplitudes()[k]);
    }
    CHECK(std::fabs(exact[0] - reference.get_amplitudes()[0]) <= 1e-3 * reference.get_amplitudes()[0]);

    // And the 128-point path this replaces was aliased well beyond that at the top harmonics.
    auto sampled128 = WaveformProcessor::calculate_sampled_waveform([&] { Waveform w; w.set_time(time); w.set_data(data); return w; }(), 1 / period);
    std::vector<double> samples128 = sampled128.get_data();
    Waveform dataOnly128;
    dataOnly128.set_data(samples128);
    auto aliased = WaveformProcessor::calculate_harmonics_data(dataOnly128, 1 / period, false);
    CHECK(aliased.get_amplitudes()[63] > 1.2 * reference.get_amplitudes()[63]);
}

TEST_CASE("Test_Exact_Harmonics_Knot_Invariance_And_Errors", "[processor][waveform-processor][harmonics]") {
    const double period = 1e-5;
    const std::vector<double> time = {0, 0, 0.3 * period, 0.3 * period, period};
    const std::vector<double> data = {0, 1.5, 4.0, 0, 0};
    auto reference = WaveformProcessor::calculate_exact_fourier_coefficients(time, data, 64);

    SECTION("Repeated knots (same instant, same value) change nothing") {
        const std::vector<double> repeatedTime = {0, 0, 0, 0.1 * period, 0.1 * period, 0.3 * period, 0.3 * period, 0.3 * period, 0.7 * period, period, period};
        // The ramp is also split at 0.1 T by a repeated knot on the line.
        const std::vector<double> repeatedData = {0, 0, 1.5, 1.5 + 2.5 * (0.1 / 0.3), 1.5 + 2.5 * (0.1 / 0.3), 4.0, 4.0, 0, 0, 0, 0};
        auto repeated = WaveformProcessor::calculate_exact_fourier_coefficients(repeatedTime, repeatedData, 64);
        REQUIRE(repeated.size() == reference.size());
        for (size_t k = 0; k < reference.size(); ++k) {
            CHECK(std::abs(repeated[k] - reference[k]) < 1e-12);
        }
    }
    SECTION("Uniform samples: the sinc^2-corrected DFT is the closed form of their interpolant") {
        Waveform knots;
        knots.set_time(time);
        knots.set_data(data);
        auto sampled = WaveformProcessor::calculate_sampled_waveform(knots, 1 / period);
        REQUIRE(WaveformProcessor::is_waveform_sampled(sampled));
        auto viaSamples = WaveformProcessor::calculate_harmonics_data(sampled, 1 / period, false);
        auto closedTime = sampled.get_time().value();
        auto closedData = sampled.get_data();
        closedTime.push_back(closedTime.back() + (closedTime[1] - closedTime[0]));
        closedData.push_back(closedData.front());
        auto closedForm = exact_amplitudes(closedTime, closedData, 64);
        REQUIRE(viaSamples.get_amplitudes().size() == 65);
        for (size_t k = 0; k <= 64; ++k) {
            CHECK(std::fabs(viaSamples.get_amplitudes()[k] - closedForm[k]) < 1e-9);
        }
    }
    SECTION("A knot waveform gets harmonics 0..64 from its knots") {
        Waveform knots;
        knots.set_time(time);
        knots.set_data(data);
        auto harmonics = WaveformProcessor::calculate_harmonics_data(knots, 1 / period, false);
        REQUIRE(harmonics.get_amplitudes().size() == 65);
        REQUIRE(harmonics.get_frequencies().size() == 65);
        CHECK(harmonics.get_frequencies()[64] == 64 / period);
        for (size_t k = 1; k <= 64; ++k) {
            CHECK(harmonics.get_amplitudes()[k] == 2 * std::abs(reference[k]));
        }
    }
    SECTION("Time running backwards throws") {
        CHECK_THROWS(WaveformProcessor::calculate_exact_fourier_coefficients({0, 0.5 * period, 0.4 * period, period}, {0, 1, 2, 0}, 64));
    }
    SECTION("128 points on an uneven time axis are knots, not samples") {
        // mas_autocomplete's compressed magnetizing current is exactly this: 128 uneven knots.
        std::vector<double> unevenTime, unevenData;
        for (size_t n = 0; n < 128; ++n) {
            double x = static_cast<double>(n) / 128.0;
            unevenTime.push_back(period * x * x);
            unevenData.push_back(std::sin(2 * std::numbers::pi * x));
        }
        Waveform uneven;
        uneven.set_time(unevenTime);
        uneven.set_data(unevenData);
        auto harmonics = WaveformProcessor::calculate_harmonics_data(uneven, 1 / period, false);
        auto exact = WaveformProcessor::calculate_exact_fourier_coefficients(unevenTime, unevenData, 64);
        REQUIRE(harmonics.get_amplitudes().size() == 65);
        CHECK(harmonics.get_amplitudes()[0] == std::abs(exact[0]));
        for (size_t k = 1; k <= 64; ++k) {
            CHECK(harmonics.get_amplitudes()[k] == 2 * std::abs(exact[k]));
        }
    }
}

TEST_CASE("Test_Rectangle_Label_Volt_Second_Balance_Is_Relative_To_Amplitude", "[processor][waveform-processor]") {
    // ABT #1641: the RECTANGULAR vs UNIPOLAR_RECTANGULAR decision compared a volt-second sum
    // (V*s) against an absolute tolerance equal to the period (s). Sampled at 128 points, a
    // balanced rectangle loses one sample of its high plateau (the sampler takes the pre-edge
    // value at t = 0), an imbalance of peak-to-peak * period / 128: at -250/+750 V and
    // 100 kHz that is 7.8e-5 V*s against a "tolerance" of 1e-5, and it was labelled
    // UNIPOLAR_RECTANGULAR with its minimum (-250 V) as offset. A genuinely unipolar 0/1 V
    // one, 2.5e-6 V*s, passed as balanced.
    const double frequency = 100000;
    const double period = 1 / frequency;
    const double dutyCycle = 0.25;
    for (double amplitude : {1e-3, 1.0, 1000.0, 1e6}) {
        INFO("peak-to-peak " << amplitude);
        Waveform balanced;
        balanced.set_data({-0.25 * amplitude, 0.75 * amplitude, 0.75 * amplitude, -0.25 * amplitude, -0.25 * amplitude});
        balanced.set_time(std::vector<double>{0, 0, dutyCycle * period, dutyCycle * period, period});
        auto sampledBalanced = WaveformProcessor::calculate_sampled_waveform(balanced, frequency);
        REQUIRE(WaveformProcessor::is_waveform_sampled(sampledBalanced));
        CHECK(WaveformProcessor::try_guess_waveform_label(balanced) == WaveformLabel::RECTANGULAR);
        CHECK(WaveformProcessor::try_guess_waveform_label(sampledBalanced) == WaveformLabel::RECTANGULAR);
        auto processedBalanced = WaveformProcessor::calculate_processed_data(sampledBalanced, frequency);
        CHECK(processedBalanced.get_label() == WaveformLabel::RECTANGULAR);
        // ABT #2718: the offset is the mean of the samples it was given. The sampler takes the pre-edge value at t = 0 (see
        // above), so 31 of the 128 samples are high instead of 32 and their mean is -1/128 of the swing; that is the
        // sampler's, not the label's.
        const auto& samples = sampledBalanced.get_data();
        CHECK_THAT(processedBalanced.get_offset(),
                   Catch::Matchers::WithinAbs(std::accumulate(samples.begin(), samples.end(), 0.0) / samples.size(), 1e-12 * amplitude));

        Waveform unipolar;
        unipolar.set_data({0, amplitude, amplitude, 0, 0});
        unipolar.set_time(std::vector<double>{0, 0, dutyCycle * period, dutyCycle * period, period});
        auto sampledUnipolar = WaveformProcessor::calculate_sampled_waveform(unipolar, frequency);
        CHECK(WaveformProcessor::try_guess_waveform_label(unipolar) == WaveformLabel::UNIPOLAR_RECTANGULAR);
        CHECK(WaveformProcessor::try_guess_waveform_label(sampledUnipolar) == WaveformLabel::UNIPOLAR_RECTANGULAR);
    }
}


// ABT #1878. A stored design's waveform carried "ancillaryLabel": "Triangular", the
// pre-1.0 spelling. MAS.hpp's generated from_json(WaveformLabel) ignores a string that is
// not in the enum and leaves its first value, bipolarRectangular, so a 3-vertex triangle
// reached calculate_processed_data labelled as a 10-vertex bipolar rectangle. Its duty was
// read as (time[3] - time[2]) / T, past the end of the vector: -1 (or 6.4e11), which the
// schema refuses, with offset 0 for a 20 A dc current. A waveform that cannot be the shape
// its label names must throw, not be read. These are the web's reported shapes, rebuilt
// synthetically.
namespace {
Waveform abt1878_waveform(std::vector<double> data, std::vector<double> time, std::optional<WaveformLabel> label) {
    Waveform waveform;
    waveform.set_data(data);
    waveform.set_time(time);
    if (label) {
        waveform.set_ancillary_label(label.value());
    }
    return waveform;
}

struct Abt1878Case {
    std::string name;
    Waveform waveform;  // unlabelled
    double frequency;
    double offset;      // the dc level the processed data must carry once the label is right
    double dutyCycle;   // trough-to-peak fraction of the period, MKF's triangle duty
};

std::vector<Abt1878Case> abt1878_cases() {
    std::vector<Abt1878Case> cases;
    // Inductor current, 20 A dc / 40 A peak, 50 kHz, as three vertices.
    cases.push_back({"dc-biased triangle 0/40/0 A", abt1878_waveform({0, 40, 0}, {0, 1e-5, 2e-5}, std::nullopt), 50000, 20, 0.5});
    // Bipolar dc-biased triangle -3/27/-3 A at 40 kHz.
    cases.push_back({"dc-biased triangle -3/27/-3 A", abt1878_waveform({-3, 27, -3}, {0, 1.25e-5, 2.5e-5}, std::nullopt), 40000, 12, 0.5});
    // Flyback magnetizing current, 0 to 0.92 A at 100 kHz, stored as 128 samples. Duty 0.3,
    // so the guard does not rely on a symmetric triangle.
    auto magnetizing = WaveformProcessor::create_waveform(WaveformLabel::TRIANGULAR, 0.92, 100000, 0.3, 0.46);
    auto sampled = WaveformProcessor::calculate_sampled_waveform(magnetizing, 100000);
    sampled.set_ancillary_label(std::nullopt);
    cases.push_back({"128-sample magnetizing current 0/0.92 A", sampled, 100000, 0.46, 0.3});
    return cases;
}
}  // namespace

TEST_CASE("Test_Triangle_Labelled_Bipolar_Rectangular_Throws_Instead_Of_A_Negative_Duty", "[processor][waveform-processor][abt-1878]") {
    for (auto& testCase : abt1878_cases()) {
        INFO(testCase.name);
        auto waveform = testCase.waveform;
        waveform.set_ancillary_label(WaveformLabel::BIPOLAR_RECTANGULAR);
        auto harmonics = OpenMagnetics::Inputs::calculate_harmonics_data(testCase.waveform, testCase.frequency);
        auto compressed = WaveformProcessor::compress_waveform(WaveformProcessor::calculate_sampled_waveform(waveform, testCase.frequency));
        if (WaveformProcessor::is_waveform_sampled(testCase.waveform)) {
            // Alf approved 2026-10-16, ABT #1878; detection of a mislabelled sample is ABT #1893.
            // A sample is not held to its label's layout, so this only asserts that the label's
            // reads stay in bounds: no throw from an out-of-bounds read, and a finite duty.
            ProcessedWaveform processed;
            REQUIRE_NOTHROW(processed = OpenMagnetics::Inputs::calculate_processed_data(harmonics, waveform, true));
            REQUIRE(processed.get_duty_cycle());
            CHECK(std::isfinite(processed.get_duty_cycle().value()));
            REQUIRE_NOTHROW(processed = OpenMagnetics::Inputs::calculate_processed_data(waveform, testCase.frequency));
            REQUIRE(processed.get_duty_cycle());
            CHECK(std::isfinite(processed.get_duty_cycle().value()));
            double dutyCycle = 0;
            REQUIRE_NOTHROW(dutyCycle = WaveformProcessor::try_guess_duty_cycle(compressed, WaveformLabel::BIPOLAR_RECTANGULAR, testCase.frequency));
            CHECK(std::isfinite(dutyCycle));
            continue;
        }
        // What the WASM calculate_processed binding calls.
        CHECK_THROWS_AS(OpenMagnetics::Inputs::calculate_processed_data(harmonics, waveform, true), std::invalid_argument);
        CHECK_THROWS_AS(OpenMagnetics::Inputs::calculate_processed_data(waveform, testCase.frequency), std::invalid_argument);
        CHECK_THROWS_AS(WaveformProcessor::try_guess_duty_cycle(compressed, WaveformLabel::BIPOLAR_RECTANGULAR, testCase.frequency), std::invalid_argument);
    }
}

TEST_CASE("Test_Pre_1_0_Triangular_Label_Throws_Unmigrated_And_Gives_The_Triangle_Duty_Migrated", "[processor][waveform-processor][abt-1878]") {
    for (auto& testCase : abt1878_cases()) {
        INFO(testCase.name);
        json waveformJson;
        to_json(waveformJson, testCase.waveform);
        waveformJson["ancillaryLabel"] = "Triangular";
        auto harmonics = OpenMagnetics::Inputs::calculate_harmonics_data(testCase.waveform, testCase.frequency);

        Waveform unmigrated;
        from_json(waveformJson, unmigrated);
        if (WaveformProcessor::is_waveform_sampled(testCase.waveform)) {
            // Alf approved 2026-10-16, ABT #1878; detection of a mislabelled sample is ABT #1893.
            // Only in bounds: no throw from an out-of-bounds read, and a finite duty.
            ProcessedWaveform processed;
            REQUIRE_NOTHROW(processed = OpenMagnetics::Inputs::calculate_processed_data(harmonics, unmigrated, true));
            REQUIRE(processed.get_duty_cycle());
            CHECK(std::isfinite(processed.get_duty_cycle().value()));
        }
        else {
            CHECK_THROWS_AS(OpenMagnetics::Inputs::calculate_processed_data(harmonics, unmigrated, true), std::invalid_argument);
        }

        OpenMagnetics::compat::migrate_pre_1_0(waveformJson);
        Waveform migrated;
        from_json(waveformJson, migrated);
        REQUIRE(migrated.get_ancillary_label() == WaveformLabel::TRIANGULAR);
        for (const auto& waveform : {migrated, testCase.waveform}) {
            auto processed = OpenMagnetics::Inputs::calculate_processed_data(harmonics, waveform, true);
            CHECK(processed.get_label() == WaveformLabel::TRIANGULAR);
            REQUIRE(processed.get_duty_cycle());
            CHECK_THAT(processed.get_duty_cycle().value(), Catch::Matchers::WithinAbs(testCase.dutyCycle, 1.0 / 128));
            CHECK_THAT(processed.get_offset(), Catch::Matchers::WithinRel(testCase.offset, 0.02));
        }
    }
}

// ABT #1878 (Alf, 2026-10-16: check before sampling). A label is checked on, and read off, the
// waveform as given. A 0.5-duty bipolar rectangle with no dead time has the 10 vertices of its
// label, and its 128-point sample compresses to fewer; the compressed copy is not held to the
// layout. The second waveform is winding 1's voltage in the PQ 35/40 file (thermal_island_pq3540_*).
TEST_CASE("Test_Bipolar_Rectangle_Without_Dead_Time_Is_Checked_As_Given_Not_As_Its_Compressed_Sample", "[processor][waveform-processor][abt-1878]") {
    const double frequency = 200000;
    const double period = 1 / frequency;
    std::vector<std::pair<std::string, Waveform>> waveforms;
    waveforms.push_back({"create_waveform bipolarRectangular D 0.5", WaveformProcessor::create_waveform(WaveformLabel::BIPOLAR_RECTANGULAR, 50, frequency, 0.5)});
    waveforms.push_back({"PQ 35/40 winding 1 voltage", abt1878_waveform({0, 0, 25, 25, 0, 0, -25, -25, 0, 0},
                                                                        {0, 0, 0, 0.5 * period, 0.5 * period, 0.5 * period, 0.5 * period, period, period, period},
                                                                        WaveformLabel::BIPOLAR_RECTANGULAR)});
    for (auto& [name, waveform] : waveforms) {
        INFO(name);
        REQUIRE(waveform.get_ancillary_label() == WaveformLabel::BIPOLAR_RECTANGULAR);
        REQUIRE(waveform.get_data().size() == 10);
        auto sampled = WaveformProcessor::calculate_sampled_waveform(waveform, frequency);
        // The case this guards: the compressed sample has fewer vertices than the label's layout.
        REQUIRE(WaveformProcessor::compress_waveform(sampled).get_data().size() < 10);
        auto harmonics = OpenMagnetics::Inputs::calculate_harmonics_data(waveform, frequency);

        std::vector<ProcessedWaveform> results;
        ProcessedWaveform processed;
        REQUIRE_NOTHROW(processed = OpenMagnetics::Inputs::calculate_processed_data(harmonics, waveform, true));
        results.push_back(processed);
        REQUIRE_NOTHROW(processed = OpenMagnetics::Inputs::calculate_processed_data(waveform, frequency));
        results.push_back(processed);
        // What process_operating_point calls: the signal and the sample of its waveform.
        SignalDescriptor signal;
        signal.set_waveform(waveform);
        signal.set_harmonics(harmonics);
        REQUIRE_NOTHROW(processed = OpenMagnetics::Inputs::calculate_processed_data(signal, sampled));
        results.push_back(processed);
        for (const auto& result : results) {
            CHECK(result.get_label() == WaveformLabel::BIPOLAR_RECTANGULAR);
            REQUIRE(result.get_duty_cycle());
            CHECK_THAT(result.get_duty_cycle().value(), Catch::Matchers::WithinAbs(0.5, 1.0 / 128));
            CHECK_THAT(result.get_offset(), Catch::Matchers::WithinAbs(0, 1e-9));
        }
    }
}

TEST_CASE("Test_Flyback_Waveform_On_A_Floor_Has_The_Peak_To_Peak_Of_Its_Ramp", "[processor][waveform-processor][abt-1843]") {
    // ABT #1843: a flyback waveform's peak-to-peak is its ramp, max - offset (the synthesis reads
    // max = peakToPeak + offset). It was max - min - offset, right only on a 0 floor: a flux density
    // the DC point lifted onto a 0.27 T floor came out at -0.21 T, and iGSE raised it to a fractional
    // power: NaN core losses.
    const double floor = 0.3;
    const double period = 5e-6;
    const double dutyCycle = 0.4;
    {
        Waveform waveform;
        waveform.set_time(std::vector<double>{0, 0, dutyCycle * period, dutyCycle * period, period});
        waveform.set_data(std::vector<double>{floor, floor + 0.05, floor + 0.12, floor, floor});
        auto processed = OpenMagnetics::Inputs::calculate_basic_processed_data(waveform);
        REQUIRE(processed.get_label() == WaveformLabel::FLYBACK_PRIMARY);
        CHECK_THAT(processed.get_offset(), Catch::Matchers::WithinAbs(floor + 0.05, 1e-12));
        REQUIRE(processed.get_peak_to_peak());
        CHECK_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(0.07, 1e-12));
    }
    {
        Waveform waveform;
        waveform.set_time(std::vector<double>{0, dutyCycle * period, dutyCycle * period, period, period});
        waveform.set_data(std::vector<double>{floor, floor, floor + 0.12, floor + 0.05, floor});
        auto processed = OpenMagnetics::Inputs::calculate_basic_processed_data(waveform);
        REQUIRE(processed.get_label() == WaveformLabel::FLYBACK_SECONDARY);
        CHECK_THAT(processed.get_offset(), Catch::Matchers::WithinAbs(floor + 0.05, 1e-12));
        REQUIRE(processed.get_peak_to_peak());
        CHECK_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(0.07, 1e-12));
    }
}

namespace {
// ABT #2575's probe: a 60 Hz sine of linePeak with a +/-2 A, 18 kHz triangle riding on it, given by
// knots every half switching period (the triangle's corners) divided `subdivision` times. Every knot
// count describes the SAME piecewise-linear triangle; only the line sine's chords change.
Waveform line_choke_current(size_t subdivision, double linePeak) {
    const double line = 60, switching = 18e3, ripple = 2;
    const size_t intervals = size_t(2 * switching / line) * subdivision;
    std::vector<double> time, data;
    for (size_t k = 0; k <= intervals; ++k) {
        const double t = double(k) / (2 * switching * double(subdivision));
        // The triangle's corners sit on whole half periods; read its phase from the knot index, exactly.
        const double phase = double(k % (2 * subdivision)) / double(subdivision);  // 0..2
        const double triangle = phase < 1 ? -ripple + 2 * ripple * phase : ripple - 2 * ripple * (phase - 1);
        time.push_back(t);
        data.push_back(linePeak * std::sin(2 * std::numbers::pi * line * t) + triangle);
    }
    Waveform waveform;
    waveform.set_time(time);
    waveform.set_data(data);
    return waveform;
}
constexpr double lineChokePeak = 125 * std::numbers::sqrt2;
// Amplitude of the n-th (odd) harmonic of a triangle of peak 2 A: 8 x 2 / (pi^2 n^2).
double triangle_harmonic(size_t n) { return 16 / (std::numbers::pi * std::numbers::pi * double(n * n)); }
}  // namespace


TEST_CASE("Test_Harmonics_Of_Dense_Knots_Do_Not_Depend_On_The_Knot_Count", "[processor][waveform-processor][harmonics][bug]") {
    // ABT #2575: 601, 1201 and 2401 knots of one waveform gave its 18 kHz harmonic as 1.212, 1.510 and
    // 1.593 A against the exact 16 / pi^2 = 1.621 A: knots denser than the 128-point grid were resampled
    // at 1024, 2048 and 4096 points, and the samples' interpolant kept none of the corners between two
    // samples. Tolerance: 1e-9 relative (the method's remainder is ~1e-15).
    for (size_t subdivision : {1, 2, 4, 8}) {
        CAPTURE(subdivision);
        auto waveform = line_choke_current(subdivision, lineChokePeak);
        auto harmonics = WaveformProcessor::calculate_harmonics_data(waveform, 60, false);
        const auto& amplitudes = harmonics.get_amplitudes();
        const size_t intervals = 600 * subdivision;
        // The list keeps the length it had: harmonics 0..M/2, M the knot count's power of 2.
        size_t numberSamples = 1;
        while (numberSamples < intervals + 1) numberSamples *= 2;
        REQUIRE(amplitudes.size() == numberSamples / 2 + 1);
        CHECK_THAT(harmonics.get_frequencies()[300], Catch::Matchers::WithinRel(18e3, 1e-12));
        CHECK_THAT(amplitudes[300], Catch::Matchers::WithinRel(triangle_harmonic(1), 1e-9));
        if (amplitudes.size() > 900) {
            CHECK_THAT(amplitudes[900], Catch::Matchers::WithinRel(triangle_harmonic(3), 1e-9));
        }
        // The line sine through `intervals` uniform knots is the interpolant of its samples:
        // amplitude linePeak x sinc^2(pi / intervals), exactly.
        const double x = std::numbers::pi / double(intervals);
        CHECK_THAT(amplitudes[1], Catch::Matchers::WithinRel(lineChokePeak * std::pow(std::sin(x) / x, 2), 1e-9));
    }
}

TEST_CASE("Test_Harmonics_Of_Dense_Knots_Have_No_Aliases", "[processor][waveform-processor][harmonics][bug]") {
    // ABT #2575: without the line sine, the triangle's 900th harmonic (beyond the 1024-point grid's
    // 512) folded onto the 124th, 1024 - 900, as a 7.44 kHz line. A triangle of 300 periods has
    // harmonics at multiples of 300 only.
    auto waveform = line_choke_current(1, 0);
    auto harmonics = WaveformProcessor::calculate_harmonics_data(waveform, 60, false);
    const auto& amplitudes = harmonics.get_amplitudes();
    REQUIRE(amplitudes.size() == 513);
    CHECK_THAT(amplitudes[300], Catch::Matchers::WithinRel(triangle_harmonic(1), 1e-9));
    for (size_t k = 1; k < amplitudes.size(); ++k) {
        if (k == 300) continue;
        CAPTURE(k);
        CHECK(amplitudes[k] < 1e-9);
    }
}

TEST_CASE("Test_Harmonics_Of_Dense_Uneven_Knots_Match_The_Closed_Form", "[processor][waveform-processor][harmonics]") {
    // The O(M log M) series of dense knots against the O(knots x harmonics) closed form, on an uneven
    // axis with a step and repeated knots: 300 knots, harmonics 0..256.
    std::mt19937 generator(2575);
    std::uniform_real_distribution<double> unit(0, 1);
    const double period = 1e-5;
    std::vector<double> time{0};
    for (size_t i = 0; i < 298; ++i) time.push_back(unit(generator) * period);
    time.push_back(period);
    std::sort(time.begin(), time.end());
    time[150] = time[149];  // a step
    time[200] = time[199];  // and a repeated knot below
    std::vector<double> data;
    for (size_t i = 0; i < time.size(); ++i) data.push_back(std::sin(2 * std::numbers::pi * time[i] / period) + 0.3 * (unit(generator) - 0.5));
    data[200] = data[199];
    data.back() = data.front() + 0.1;  // the period closes with a step too
    Waveform waveform;
    waveform.set_time(time);
    waveform.set_data(data);
    const auto series = WaveformProcessor::calculate_fourier_series(waveform, 1 / period);
    const auto reference = WaveformProcessor::calculate_exact_fourier_coefficients(time, data, 256);
    REQUIRE(series.coefficients.size() == reference.size());
    CHECK(series.period == period);
    CHECK(series.timeOrigin == 0);
    for (size_t k = 0; k < reference.size(); ++k) {
        CAPTURE(k);
        CHECK(std::abs(series.coefficients[k] - reference[k]) < 1e-12);
    }
}

TEST_CASE("Test_Harmonics_Rms_At_Or_Above_A_Frequency", "[processor][waveform-processor][harmonics][inputs]") {
    // A line choke's switching ripple: the RMS of its current's harmonics from 10 x 60 Hz up.
    auto waveform = line_choke_current(4, lineChokePeak);  // 2401 knots: harmonics 0..2048
    auto harmonics = WaveformProcessor::calculate_harmonics_data(waveform, 60, false);
    REQUIRE(harmonics.get_amplitudes().size() == 2049);

    SECTION("Every listed harmonic") {
        // The triangle's harmonics 300, 900 and 1500 are listed; the line sine's chords add only at
        // 2400 +/- 1, beyond the list, and dust elsewhere.
        double expected = 0;
        for (size_t n : {1, 3, 5}) expected += triangle_harmonic(n) * triangle_harmonic(n) / 2;
        expected = std::sqrt(expected);
        CHECK_THAT(WaveformProcessor::calculate_harmonics_rms(harmonics, 600), Catch::Matchers::WithinRel(expected, 1e-9));
        CHECK_THAT(OpenMagnetics::Inputs::calculate_harmonics_rms(harmonics, 600), Catch::Matchers::WithinRel(expected, 1e-9));
        // Within 0.1 % of the whole triangle's RMS, 2 / sqrt(3).
        CHECK_THAT(WaveformProcessor::calculate_harmonics_rms(harmonics, 600), Catch::Matchers::WithinRel(2 / std::sqrt(3.0), 1e-3));
    }
    SECTION("Main harmonics only") {
        // amplitude x sqrt(f): 1369 at 60 Hz, 217 at 18 kHz, 42 at 54 kHz; 5 % of 1369 keeps 18 kHz alone.
        CHECK_THAT(WaveformProcessor::calculate_harmonics_rms(harmonics, 600, 0.05), Catch::Matchers::WithinRel(triangle_harmonic(1) / std::sqrt(2.0), 1e-9));
    }
    SECTION("No harmonic to count throws a typed error") {
        auto code_of = [&](double minimumFrequency, std::optional<double> threshold) -> std::optional<ErrorCode> {
            try {
                WaveformProcessor::calculate_harmonics_rms(harmonics, minimumFrequency, threshold);
            }
            catch (const OpenMagneticsException& exception) {
                return exception.code();
            }
            return std::nullopt;
        };
        CHECK(code_of(2049 * 60.0, std::nullopt) == ErrorCode::HARMONICS_NONE_AT_OR_ABOVE_FREQUENCY);
        CHECK(code_of(800 * 60.0, 0.05) == ErrorCode::HARMONICS_NONE_AT_OR_ABOVE_FREQUENCY);
        CHECK(code_of(0, std::nullopt) == ErrorCode::INVALID_INPUT);
        CHECK(code_of(600, -1.0) == ErrorCode::INVALID_INPUT);
        Harmonics empty;
        CHECK_THROWS_AS(WaveformProcessor::calculate_harmonics_rms(empty, 600), CalculationException);
    }
}

// ABT #2718 (Alf, 2026-12-02): a processed offset is the waveform's time-weighted mean, the value
// create_waveform centres these shapes' mean on, so rebuilding a waveform from its processed data
// keeps its DC. It was the midpoint for custom waveforms and 0 for rectangles: a custom 0.63-duty
// inductor voltage rebuilt as a rectangle (what the web does when a point is opened) came back
// -10.12 .. +3.27 V with a 1.7 V DC term, instead of -8.39 .. +5.0 V.
TEST_CASE("Test_Processed_Offset_Is_The_Mean_Round_Trip", "[processor][waveform-processor][offset-mean]") {
    const double frequency = 100000;
    struct Case {
        WaveformLabel label;
        double peakToPeak;
        double dutyCycle;
        double offset;
        double deadTime;
    };
    const std::vector<Case> cases = {
        {WaveformLabel::RECTANGULAR, 10, 0.3, 2, 0},
        {WaveformLabel::RECTANGULAR, 13.39, 0.63, 0, 0},
        {WaveformLabel::RECTANGULAR, 13.39, 0.63, -1.5, 0},
        {WaveformLabel::TRIANGULAR, 4, 0.3, 1.5, 0},
        {WaveformLabel::RECTANGULAR_WITH_DEADTIME, 10, 0.4, 0, 1e-6},
        {WaveformLabel::UNIPOLAR_RECTANGULAR, 6, 0.3, 1, 0},
        {WaveformLabel::UNIPOLAR_TRIANGULAR, 6, 0.4, 1, 0},
    };
    for (const auto& c : cases) {
        INFO(std::string(magic_enum::enum_name(c.label)) << " pk-pk " << c.peakToPeak << " duty " << c.dutyCycle << " offset " << c.offset);
        auto original = WaveformProcessor::create_waveform(c.label, c.peakToPeak, frequency, c.dutyCycle, c.offset, c.deadTime, 0, 0);
        double originalMean = WaveformProcessor::calculate_waveform_average(original);
        auto processed = WaveformProcessor::calculate_processed_data(original, frequency);
        if (c.label == WaveformLabel::RECTANGULAR || c.label == WaveformLabel::TRIANGULAR) {
            REQUIRE_THAT(processed.get_offset(), Catch::Matchers::WithinAbs(originalMean, 1e-9 * c.peakToPeak));
        }
        processed.set_dead_time(c.deadTime);
        auto rebuilt = WaveformProcessor::create_waveform(processed, frequency);
        REQUIRE_THAT(WaveformProcessor::calculate_waveform_average(rebuilt), Catch::Matchers::WithinAbs(originalMean, 1e-3 * c.peakToPeak));
        auto [rebuiltMinimum, rebuiltMaximum] = std::minmax_element(rebuilt.get_data().begin(), rebuilt.get_data().end());
        auto [originalMinimum, originalMaximum] = std::minmax_element(original.get_data().begin(), original.get_data().end());
        REQUIRE_THAT(*rebuiltMaximum, Catch::Matchers::WithinAbs(*originalMaximum, 1e-2 * c.peakToPeak));
        REQUIRE_THAT(*rebuiltMinimum, Catch::Matchers::WithinAbs(*originalMinimum, 1e-2 * c.peakToPeak));
    }
}

// The ABT #2718 repro: a measured, unlabelled 0.63-duty voltage with no DC (an inductor's), its
// processed data relabelled rectangular and rebuilt, as the web's Operating Points step does.
TEST_CASE("Test_Processed_Offset_Is_The_Mean_Measured_Voltage_Rebuilt_As_Rectangle", "[processor][waveform-processor][offset-mean]") {
    const double frequency = 100000;
    const double period = 1 / frequency;
    const double dutyCycle = 0.63;
    const double high = 13.39 * (1 - dutyCycle);
    const double low = -13.39 * dutyCycle;
    const size_t numberPoints = 128;
    std::vector<double> data, time;
    for (size_t i = 0; i < numberPoints; ++i) {
        double t = i * period / numberPoints;
        time.push_back(t);
        // A sag on the high level and a lift on the low one, as a measured voltage has, so it is no clean rectangle.
        double phase = t / period;
        data.push_back(phase < dutyCycle ? high - 0.1 * phase / dutyCycle : low + 0.1 * (phase - dutyCycle) / (1 - dutyCycle));
    }
    Waveform measured;
    measured.set_data(data);
    measured.set_time(time);
    double measuredMean = std::accumulate(data.begin(), data.end(), 0.0) / data.size();

    auto processed = WaveformProcessor::calculate_processed_data(measured, frequency);
    REQUIRE_THAT(processed.get_offset(), Catch::Matchers::WithinAbs(measuredMean, 0.02));

    processed.set_label(WaveformLabel::RECTANGULAR);
    processed.set_duty_cycle(dutyCycle);
    auto rebuilt = WaveformProcessor::create_waveform(processed, frequency);
    auto [minimum, maximum] = std::minmax_element(rebuilt.get_data().begin(), rebuilt.get_data().end());
    REQUIRE_THAT(WaveformProcessor::calculate_waveform_average(rebuilt), Catch::Matchers::WithinAbs(measuredMean, 0.02));
    REQUIRE_THAT(*maximum, Catch::Matchers::WithinAbs(high, 0.15));
    REQUIRE_THAT(*minimum, Catch::Matchers::WithinAbs(low, 0.15));
}

// The AC-peak readers subtract the level a waveform swings about, not its mean: for an asymmetric
// custom flux density the two differ, and the AC amplitude is half the swing (ABT #2718).
TEST_CASE("Test_Swing_Centre_Is_The_Midpoint_Of_A_Custom_Waveform", "[processor][waveform-processor][offset-mean]") {
    ProcessedWaveform processed;
    processed.set_label(WaveformLabel::CUSTOM);
    processed.set_offset(0.05);
    processed.set_positive_peak(0.3);
    processed.set_negative_peak(-0.1);
    REQUIRE_THAT(WaveformProcessor::calculate_swing_centre(processed), Catch::Matchers::WithinAbs(0.1, 1e-12));

    ProcessedWaveform unipolar;
    unipolar.set_label(WaveformLabel::UNIPOLAR_TRIANGULAR);
    unipolar.set_offset(0.02);
    unipolar.set_positive_peak(0.3);
    unipolar.set_negative_peak(0.02);
    REQUIRE_THAT(WaveformProcessor::calculate_swing_centre(unipolar), Catch::Matchers::WithinAbs(0.02, 1e-12));

    ProcessedWaveform givenRectangle;
    givenRectangle.set_label(WaveformLabel::RECTANGULAR);
    givenRectangle.set_offset(0);
    givenRectangle.set_peak_to_peak(10);
    givenRectangle.set_duty_cycle(0.3);
    // max 7, min -3: the midpoint is 2.
    REQUIRE_THAT(WaveformProcessor::calculate_swing_centre(givenRectangle), Catch::Matchers::WithinAbs(2, 1e-12));

    ProcessedWaveform customWithoutPeaks;
    customWithoutPeaks.set_label(WaveformLabel::CUSTOM);
    customWithoutPeaks.set_offset(0);
    REQUIRE_THROWS(WaveformProcessor::calculate_swing_centre(customWithoutPeaks));
}
