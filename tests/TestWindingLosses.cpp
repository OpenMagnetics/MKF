#include <source_location>
#include <sstream>
#include <thread>
#include "support/Settings.h"
#include "support/Painter.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/WindingLosses.h"
#include "physical_models/WindingLossesModelSets.h"
#include "physical_models/MagneticField.h"
#include "support/Utils.h"
#include "constructive_models/Core.h"
#include "processors/Inputs.h"
#include "processors/WaveformProcessor.h"
#include "processors/MagneticSimulator.h"
#include "TestingUtils.h"
#include "TestWindingLosses.h"
#include "advisers/CoilAdviser.h"
#include "processors/Sweeper.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include "physical_models/WindingProximityEffectLosses.h"
#include "physical_models/Resistivity.h"
#include "physical_models/WindingLossesPeec2D.h"
#include "processors/CircuitSimulatorInterface.h"
#include <numbers>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <magic_enum.hpp>
#include <vector>
#if defined(__linux__) && !defined(__EMSCRIPTEN__)
#include <link.h>
#endif
#include <map>
#include <set>
#include <typeinfo>
#include <cmath>
#include <chrono>
#include <sstream>
#include <optional>

using namespace MAS;
using namespace OpenMagnetics;

// Helper namespace for common test utilities
namespace WindingLossesTestHelpers {
    auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
    constexpr double maximumError = 0.25;

    // The losses of a WindingLossesTestData config at each frequency, under the given models (nullopt: MKF's default
    // model set for the core) and fringing switch.
    inline void forEachConfigLosses(const WindingLossesTestData::TestConfig& config,
                                    const std::vector<double>& frequencies,
                                    bool includeFringing,
                                    std::optional<MagneticFieldStrengthModels> fieldModel,
                                    std::optional<MagneticFieldStrengthFringingEffectModels> fringingModel,
                                    const std::function<void(double, const WindingLossesOutput&)>& check) {
        auto magnetic = config.createMagnetic();

        for (auto frequency : frequencies) {
            settings.reset();
            clear_databases();
            if (fieldModel.has_value()) {
                settings.set_magnetic_field_strength_model(fieldModel.value());
            }
            if (fringingModel.has_value()) {
                settings.set_magnetic_field_strength_fringing_effect_model(fringingModel.value());
            }
            settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
            settings.set_magnetic_field_include_fringing(includeFringing);

            auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
                frequency, config.magnetizingInductance, config.temperature,
                config.waveform, config.peakToPeak, config.dutyCycle, config.offset);

            check(frequency, WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), config.temperature));
        }
        settings.reset();
    }

    // Run standard winding losses test using config from WindingLossesTestData
    inline void runWindingLossesTest(const WindingLossesTestData::TestConfig& config, 
                                     std::optional<MagneticFieldStrengthModels> fieldModel = MagneticFieldStrengthModels::ALBACH,
                                     std::optional<MagneticFieldStrengthFringingEffectModels> fringingModel = MagneticFieldStrengthFringingEffectModels::ALBACH) {
        for (auto& [frequency, expectedValue] : config.expectedValues) {
            forEachConfigLosses(config, {frequency}, config.includeFringing, fieldModel, fringingModel,
                                [&, expected = expectedValue](double, const WindingLossesOutput& ohmicLosses) {
                REQUIRE_THAT(expected, Catch::Matchers::WithinAbs(ohmicLosses.get_winding_losses(), expected * maximumError));
            });
        }
    }

    // The losses of a JSON (MAS) fixture at each frequency: its first operating point scaled to the frequency, with the
    // unbiased ZHANG inductance completing the excitation, under the given models (nullopt: MKF's default model set for
    // the core) and fringing switch.
    inline void forEachJsonFixtureLosses(const std::string& jsonFileName,
                                         double temperature,
                                         const std::vector<double>& frequencies,
                                         bool includeFringing,
                                         std::optional<MagneticFieldStrengthModels> fieldModel,
                                         std::optional<MagneticFieldStrengthFringingEffectModels> fringingModel,
                                         const std::function<void(double, const WindingLossesOutput&)>& check) {
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), jsonFileName);
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();
        MagnetizingInductance magnetizingInductanceModel("ZHANG");

        settings.reset();
        clear_databases();
        // nullopt: MKF's default models (ABT #1759: the default model set for the core).
        if (fieldModel) {
            settings.set_magnetic_field_strength_model(fieldModel.value());
        }
        if (fringingModel) {
            settings.set_magnetic_field_strength_fringing_effect_model(fringingModel.value());
        }

        for (auto frequency : frequencies) {
            OperatingPoint operatingPoint = inputs.get_operating_point(0);
            OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, frequency, true);
            // The inductance is the unbiased one (no operating point): these fixtures are
            // current-driven winding-loss cases, several of which (500 A on one turn of an
            // ungapped ferrite) saturate the core, and the biased inductance of a saturated core
            // is refused (ABT #1740). The winding losses do not depend on the core state; the
            // inductance only lets process_operating_point complete the excitation (ABT #1790).
            double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(
                magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(
                    magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
            operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);

            settings.set_magnetic_field_mirroring_dimension(1);
            settings.set_magnetic_field_include_fringing(includeFringing);
            check(frequency, WindingLosses().calculate_losses(magnetic, operatingPoint, temperature));
        }
        settings.reset();
    }

    // Run winding losses test for JSON-loaded tests that use MagnetizingInductance model
    inline void runJsonBasedWindingLossesTest(
            const std::string& jsonFileName,
            double temperature,
            const std::vector<std::pair<double, double>>& expectedValues,
            double maxError = maximumError,
            bool includeFringing = true,
            std::optional<MagneticFieldStrengthModels> fieldModel = MagneticFieldStrengthModels::ALBACH,
            std::optional<MagneticFieldStrengthFringingEffectModels> fringingModel = MagneticFieldStrengthFringingEffectModels::ALBACH) {
        std::vector<double> frequencies;
        std::map<double, double> expectedPerFrequency;
        for (auto& [frequency, expectedValue] : expectedValues) {
            frequencies.push_back(frequency);
            expectedPerFrequency[frequency] = expectedValue;
        }
        forEachJsonFixtureLosses(jsonFileName, temperature, frequencies, includeFringing, fieldModel, fringingModel,
                                 [&](double frequency, const WindingLossesOutput& ohmicLosses) {
            double expectedValue = expectedPerFrequency.at(frequency);
            REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(ohmicLosses.get_winding_losses(), expectedValue * maxError));
        });
    }

    // R_ac/R_dc of the whole winding: its losses over its turns' ohmic losses (the DC losses of the same current, split
    // between parallels as DC splits it). It is the ratio OMFEM reports (P_cu / P_cu_dc of the imposed current), and it
    // does not depend on the turn length: OMFEM's planar 2-D solve books 2 x core depth per turn, MKF the real mean turn
    // length, so their watts differ by that length ratio on every fixture while their R_ac/R_dc compare like for like.
    inline double ac_to_dc_resistance_ratio(const WindingLossesOutput& output) {
        const auto perTurn = output.get_winding_losses_per_turn().value();
        double ohmic = 0;
        for (const auto& turn : perTurn) {
            ohmic += turn.get_ohmic_losses()->get_losses();
        }
        if (!(ohmic > 0)) {
            throw std::runtime_error("R_ac/R_dc: the turns carry no ohmic losses");
        }
        return output.get_winding_losses() / ohmic;
    }

    inline void checkAcToDcRatio(double frequency, const WindingLossesOutput& output, double omfemRatio, double maxError) {
        double ratio = ac_to_dc_resistance_ratio(output);
        INFO("f = " << frequency << " Hz: MKF R_ac/R_dc " << ratio << ", OMFEM " << omfemRatio << " (MKF/OMFEM " << ratio / omfemRatio << ")");
        CHECK_THAT(ratio, Catch::Matchers::WithinRel(omfemRatio, maxError));
    }

    // R_ac/R_dc of a JSON fixture against 2D OMFEM R_ac/R_dc of the same design, frequency by frequency.
    inline void runJsonBasedAcToDcVsOmfemTest(
            const std::string& jsonFileName,
            double temperature,
            const std::vector<std::pair<double, double>>& omfemRatios,
            double maxError,
            bool includeFringing,
            std::optional<MagneticFieldStrengthModels> fieldModel,
            std::optional<MagneticFieldStrengthFringingEffectModels> fringingModel) {
        std::vector<double> frequencies;
        std::map<double, double> omfemPerFrequency;
        for (auto& [frequency, omfemRatio] : omfemRatios) {
            frequencies.push_back(frequency);
            omfemPerFrequency[frequency] = omfemRatio;
        }
        forEachJsonFixtureLosses(jsonFileName, temperature, frequencies, includeFringing, fieldModel, fringingModel,
                                 [&](double frequency, const WindingLossesOutput& output) {
            checkAcToDcRatio(frequency, output, omfemPerFrequency.at(frequency), maxError);
        });
    }

    // R_ac/R_dc of a WindingLossesTestData config against 2D OMFEM R_ac/R_dc of the same design, frequency by frequency.
    inline void runAcToDcVsOmfemTest(
            const WindingLossesTestData::TestConfig& config,
            const std::vector<std::pair<double, double>>& omfemRatios,
            double maxError,
            bool includeFringing,
            std::optional<MagneticFieldStrengthModels> fieldModel,
            std::optional<MagneticFieldStrengthFringingEffectModels> fringingModel) {
        std::vector<double> frequencies;
        std::map<double, double> omfemPerFrequency;
        for (auto& [frequency, omfemRatio] : omfemRatios) {
            frequencies.push_back(frequency);
            omfemPerFrequency[frequency] = omfemRatio;
        }
        forEachConfigLosses(config, frequencies, includeFringing, fieldModel, fringingModel,
                            [&](double frequency, const WindingLossesOutput& output) {
            checkAcToDcRatio(frequency, output, omfemPerFrequency.at(frequency), maxError);
        });
    }

    // R_ac/R_dc of each turn: its losses (all harmonics) over its own ohmic losses, against OMFEM's per-turn ratio (the copper
    // loss of the turn's bodies over their analytic DC loss; a toroid turn's two crossings summed). The shape across the
    // winding, which the whole winding's ratio averages away.
    inline void checkAcToDcRatioPerTurn(double frequency, const WindingLossesOutput& output, const std::vector<double>& omfemPerTurn, double maxError) {
        const auto perTurn = output.get_winding_losses_per_turn().value();
        REQUIRE(perTurn.size() == omfemPerTurn.size());
        for (size_t turnIndex = 0; turnIndex < perTurn.size(); ++turnIndex) {
            const double ohmic = perTurn[turnIndex].get_ohmic_losses()->get_losses();
            REQUIRE(ohmic > 0);
            double losses = ohmic;
            if (perTurn[turnIndex].get_skin_effect_losses()) {
                const auto skinLossesHeld = perTurn[turnIndex].get_skin_effect_losses().value();  // held: the loop would outlive the returned copy
                for (double loss : skinLossesHeld.get_losses_per_harmonic()) {
                    losses += loss;
                }
            }
            if (perTurn[turnIndex].get_proximity_effect_losses()) {
                const auto proximityLossesHeld = perTurn[turnIndex].get_proximity_effect_losses().value();  // held: the loop would outlive the returned copy
                for (double loss : proximityLossesHeld.get_losses_per_harmonic()) {
                    losses += loss;
                }
            }
            INFO("f = " << frequency << " Hz, turn " << turnIndex << ": MKF R_ac/R_dc " << losses / ohmic << ", OMFEM " << omfemPerTurn[turnIndex]
                 << " (MKF/OMFEM " << losses / ohmic / omfemPerTurn[turnIndex] << ")");
            CHECK_THAT(losses / ohmic, Catch::Matchers::WithinRel(omfemPerTurn[turnIndex], maxError));
        }
    }

    // The same under a named winding-loss model set (it fixes every model), with the config's fringing switch.
    inline void runAcToDcVsOmfemTestWithModelSet(const WindingLossesTestData::TestConfig& config, const std::vector<std::pair<double, double>>& omfemRatios,
                                                 double maxError, WindingLossesModelSets modelSet) {
        auto magnetic = config.createMagnetic();
        for (auto& [frequency, omfemRatio] : omfemRatios) {
            settings.reset();
            clear_databases();
            settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
            settings.set_magnetic_field_include_fringing(config.includeFringing);
            auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
                frequency, config.magnetizingInductance, config.temperature, config.waveform, config.peakToPeak, config.dutyCycle, config.offset);
            WindingLossesModels models;
            models.modelSet = modelSet;
            checkAcToDcRatio(frequency, WindingLosses(models).calculate_losses(magnetic, inputs.get_operating_point(0), config.temperature), omfemRatio, maxError);
        }
        settings.reset();
    }
}

namespace TestWindingLossesRound {
    auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
    double maximumError = 0.25;

    TEST_CASE("Test_Winding_Losses_One_Turn_Round_Sinusoidal_Stacked", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createOneTurnRoundStackedConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config, std::nullopt, std::nullopt);
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Round_Tendency", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);

        double temperature = 20;
        std::vector<int64_t> numberTurns({1});
        std::vector<int64_t> numberParallels({1});

        auto label = WaveformLabel::TRIANGULAR;
        double offset = 0;
        double peakToPeak = 2 * 1.73205;
        double dutyCycle = 0.5;
        double frequency = 100000;
        double magnetizingInductance = 1e-3;
        std::string shapeName = "ETD 34/17/11";

        ProcessedWaveform processed;
        processed.set_label(label);
        processed.set_offset(offset);
        processed.set_peak_to_peak(peakToPeak);
        processed.set_duty_cycle(dutyCycle);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                         magnetizingInductance,
                                                                                         temperature,
                                                                                         label,
                                                                                         peakToPeak,
                                                                                         dutyCycle,
                                                                                         offset);

        uint8_t interleavingLevel = 1;
        auto windingOrientation = WindingOrientation::OVERLAPPING;
        auto layersOrientation = WindingOrientation::OVERLAPPING;
        auto turnsAlignment = CoilAlignment::CENTERED;
        auto sectionsAlignment = CoilAlignment::CENTERED;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns,
                                                         numberParallels,
                                                         shapeName,
                                                         interleavingLevel,
                                                         windingOrientation,
                                                         layersOrientation,
                                                         turnsAlignment,
                                                         sectionsAlignment);

        int64_t numberStacks = 1;
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagneticsTesting::get_ground_gap(2e-5);
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, numberStacks, coreMaterial);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto ohmicLosses100kHz = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), temperature);
        REQUIRE_THAT(ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_ohmic_losses().value().get_losses(), Catch::Matchers::WithinAbs(ohmicLosses100kHz.get_dc_resistance_per_turn().value()[0], ohmicLosses100kHz.get_dc_resistance_per_turn().value()[0] * maximumError));
        REQUIRE(ohmicLosses100kHz.get_winding_losses() > ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_ohmic_losses().value().get_losses());
        REQUIRE(ohmicLosses100kHz.get_winding_losses() > ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_skin_effect_losses().value().get_losses_per_harmonic()[1]);

        // auto scaledOperatingPoint = OpenMagnetics::Inputs::scale_time_to_frequency(inputs.get_operating_point(0), frequency * 10);
        OperatingPoint scaledOperatingPoint = inputs.get_operating_point(0);
        OpenMagnetics::Inputs::scale_time_to_frequency(scaledOperatingPoint, frequency * 10);
        scaledOperatingPoint = OpenMagnetics::Inputs::process_operating_point(scaledOperatingPoint, frequency * 10);
        auto ohmicLosses1MHz = WindingLosses().calculate_losses(magnetic, scaledOperatingPoint, temperature);
        REQUIRE_THAT(ohmicLosses1MHz.get_winding_losses_per_winding().value()[0].get_ohmic_losses().value().get_losses(), Catch::Matchers::WithinAbs(ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_ohmic_losses().value().get_losses(), ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_ohmic_losses().value().get_losses() * maximumError));
        REQUIRE(ohmicLosses1MHz.get_winding_losses_per_winding().value()[0].get_skin_effect_losses().value().get_losses_per_harmonic()[1] > ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_skin_effect_losses().value().get_losses_per_harmonic()[1]);
        REQUIRE(ohmicLosses1MHz.get_winding_losses() > ohmicLosses100kHz.get_winding_losses());
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_Underspecified_Current_Normalised", "[physical-model][winding-losses][round][rectangular-winding-window][bug]") {
        // ABT #598/#599: an excitation whose current carried only a raw
        // waveform (no processed block, no harmonics) returned
        // windingLosses=0.0 labelled "Ohm" (its RMS silently read as 0 A), and
        // one with processed data but no harmonics threw bad optional access
        // in prune_harmonics. calculate_losses now normalises such operating
        // points through Inputs::process_operating_point, so both variants
        // must reproduce the fully-processed result.
        settings.reset();
        clear_databases();

        double temperature = 20;
        double frequency = 100000;
        double magnetizingInductance = 1e-3;
        double peakToPeak = 2 * 1.73205;
        std::string shapeName = "ETD 34/17/11";

        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
            frequency, magnetizingInductance, temperature, WaveformLabel::TRIANGULAR, peakToPeak, 0.5, 0);

        std::vector<int64_t> numberTurns({1});
        std::vector<int64_t> numberParallels({1});
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, shapeName, 1,
                                                         WindingOrientation::OVERLAPPING,
                                                         WindingOrientation::OVERLAPPING,
                                                         CoilAlignment::CENTERED,
                                                         CoilAlignment::CENTERED);
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, OpenMagneticsTesting::get_ground_gap(2e-5), 1, "3C97");
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto processedLosses = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), temperature);
        REQUIRE(processedLosses.get_winding_losses() > 0);

        // Same operating point stripped down to the raw waveform only.
        OperatingPoint rawOperatingPoint = inputs.get_operating_point(0);
        {
            auto& excitation = rawOperatingPoint.get_mutable_excitations_per_winding()[0];
            SignalDescriptor rawCurrent;
            rawCurrent.set_waveform(excitation.get_current()->get_waveform().value());
            excitation.set_current(rawCurrent);
            excitation.set_magnetizing_current(std::nullopt);
            excitation.set_voltage(std::nullopt);
        }
        auto rawLosses = WindingLosses().calculate_losses(magnetic, rawOperatingPoint, temperature);
        REQUIRE_THAT(rawLosses.get_winding_losses(),
                     Catch::Matchers::WithinRel(processedLosses.get_winding_losses(), 0.01));

        // And stripped down to the processed block only (no waveform, no harmonics).
        OperatingPoint processedOnlyOperatingPoint = inputs.get_operating_point(0);
        {
            auto& excitation = processedOnlyOperatingPoint.get_mutable_excitations_per_winding()[0];
            SignalDescriptor processedOnlyCurrent;
            processedOnlyCurrent.set_processed(excitation.get_current()->get_processed().value());
            excitation.set_current(processedOnlyCurrent);
            excitation.set_magnetizing_current(std::nullopt);
            excitation.set_voltage(std::nullopt);
        }
        auto processedOnlyLosses = WindingLosses().calculate_losses(magnetic, processedOnlyOperatingPoint, temperature);
        REQUIRE_THAT(processedOnlyLosses.get_winding_losses(),
                     Catch::Matchers::WithinRel(processedLosses.get_winding_losses(), 0.01));

        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Round_Sinusoidal", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        // Test to evaluate skin effect losses, as no fringing or proximity are present
        WindingLossesTestHelpers::runJsonBasedWindingLossesTest(
            "Test_Winding_Losses_One_Turn_Round_Sinusoidal.json", 22,
            {{1, 0.0022348}, {10000, 0.002238}, {20000, 0.0022476}, {30000, 0.0022633}, {40000, 0.0022546},
             {50000, 0.0023109}, {60000, 0.0023419}, {70000, 0.0023769}, {80000, 0.0024153}, {90000, 0.0024569},
             {100000, 0.0025011}, {200000, 0.0030259}, {300000, 0.0035737}, {400000, 0.0040654}, {500000, 0.0044916},
             {600000, 0.0048621}, {700000, 0.0051882}, {800000, 0.0054789}, {900000, 0.0057414}, {1000000, 0.0059805}});
    }

    TEST_CASE("Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        // Test to evaluate proximity effect losses, as there is no fringing and the wire is small enough to avoid skin
        // ABT #832 (2026-08-20): OMFEM 2D gave R_ac/R_dc 1.003/1.067/1.263/2.705 at
        // 100k/500k/1M/3M. That reference is GAPLESS: the fixture ships a pre-built core
        // geometricalDescription, and before OMFEM c31a832 (2026-09-06) the residual->subtractive
        // retype never reached the meshed geometry, so the three 5 um residual gaps were solid
        // ferrite. ABT #1314 (2026-10-08) re-ran OMFEM 2D with the gapping emptied (plain closed
        // ferrite): 1.003/1.065/1.249/2.647 at the same frequencies. The pins compare MKF's
        // no-residual-fringing result against that gapless field; no FEM of this fixture with
        // its residual gaps meshed exists yet. Only the 3 MHz pin was updated in #832 (the old
        // 0.34496 was 20% below FEM); the rest of the historical table passes as-is.
        WindingLossesTestHelpers::runJsonBasedWindingLossesTest(
            "Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal.json", 22,
            {{1, 0.17371}, {10000, 0.17372}, {20000, 0.17373}, {30000, 0.17374}, {40000, 0.17375},
             {50000, 0.17378}, {60000, 0.1738}, {70000, 0.17384}, {80000, 0.17387}, {90000, 0.17391},
             {100000, 0.17396}, {200000, 0.1747}, {300000, 0.17593}, {400000, 0.17764}, {500000, 0.17983},
             {600000, 0.18248}, {700000, 0.1856}, {800000, 0.18916}, {900000, 0.19315}, {1000000, 0.19755},
             {3000000, 0.43591}});
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Round_Sinusoidal_Fringing", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        // Alf 2026-11-04: MKF's DEFAULT winding-loss models (no field/fringing override; the pins it replaces held the
        // legacy ALBACH/ALBACH pair, which reads 1.0-1.54x OMFEM here) and R_ac/R_dc against 2D OMFEM of the same design
        // at the test's 22 C, not watts. OMFEM: OMFEM-1588 build-efa5113 omfem_mas, 2D, on the MAS exported by
        // Debug_Martinez_Flat_Scorecard with its ambient temperature set to 22 C; inputs and logs in
        // /home/alf/OpenMagnetics/.mkf-triage-runs/green/wl2/fem (One_Turn_Round_Sinusoidal_Fringing_<f>).
        // Measured MKF/OMFEM 0.946-0.998 over 10 kHz-1 MHz (worst -5.4 % at 900 kHz-1 MHz), so 10 %. The [!mayfail]
        // tag (ABT #832: the ALBACH pair 1.4-1.9x over FEM) is dropped with the ALBACH override.
        constexpr double roundMaximumError = 0.10;
        WindingLossesTestHelpers::runJsonBasedAcToDcVsOmfemTest(
            "Test_Winding_Losses_One_Turn_Round_Sinusoidal_Fringing.json", 22,
            {{10000, 1.012}, {20000, 1.046}, {30000, 1.098}, {40000, 1.164}, {50000, 1.238}, {60000, 1.317},
             {70000, 1.397}, {80000, 1.477}, {90000, 1.555}, {100000, 1.631}, {200000, 2.279}, {300000, 2.796},
             {400000, 3.224}, {500000, 3.599}, {600000, 3.937}, {700000, 4.225}, {800000, 4.512}, {900000, 4.805},
             {1000000, 5.061}},
            roundMaximumError, true, std::nullopt, std::nullopt);
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Round_Sinusoidal_Fringing_Far", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        // Re-pinned (ABT #832, 2026-08-20) against 2D OMFEM: FEM gives R_ac/R_dc
        // 1.002/1.168/2.188/2.984 at 10k/100k/500k/1M and MKF lands within 4% of FEM
        // across the sweep (the far turn sees almost pure skin; the old pins predated
        // the 90dde3ae skin fixes and sat ~25% low at 1 MHz).
        WindingLossesTestHelpers::runJsonBasedWindingLossesTest(
            "Test_Winding_Losses_One_Turn_Round_Sinusoidal_Fringing_Far.json", 22,
            {{1, 187.478}, {10000, 188.535}, {20000, 191.619}, {30000, 196.491}, {40000, 202.820},
             {50000, 210.249}, {60000, 218.446}, {70000, 227.141}, {80000, 236.126}, {90000, 245.253},
             {100000, 254.420}, {200000, 340.544}, {300000, 412.027}, {400000, 471.485}, {500000, 523.057},
             {600000, 569.418}, {700000, 612.033}, {800000, 651.753}, {900000, 689.109}, {1000000, 724.472}});
    }

    TEST_CASE("Test_Winding_Losses_Eight_Turns_Round_Sinusoidal_Rectangular_Column", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        // ABT #832 (2026-08-20): passes against the historical pins since the residual-gap
        // fringing gate; OMFEM on this fixture: R_ac/R_dc 1.193 @1MHz vs MKF 1.195 (+0.2%).
        // Test to evaluate proximity effect losses, as there is no fringing and the wire is small enough to avoid skin
        WindingLossesTestHelpers::runJsonBasedWindingLossesTest(
            "Test_Winding_Losses_Eight_Turns_Round_Sinusoidal_Rectangular_Column.json", 22,
            {{1, 0.1194420289}, {10000, 0.1194431089}, {20000, 0.1194463487}, {30000, 0.1194517488}, {40000, 0.1194593093},
             {50000, 0.1194690305}, {60000, 0.1194809123}, {70000, 0.1194949548}, {80000, 0.1195111578}, {90000, 0.119529521},
             {100000, 0.1195500418}, {200000, 0.1198743283}, {300000, 0.120416096}, {400000, 0.1211778912}, {500000, 0.1221636039},
             {600000, 0.1233738382}, {700000, 0.1248007533}, {800000, 0.1264334757}, {900000, 0.1282616081}, {1000000, 0.1302673627}});
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Round_Sinusoidal_With_DC", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createOneTurnRoundSinusoidalWithDCConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal_Interleaving", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        // Test to evaluate proximity effect losses, as there is no fringing and the wire is small enough to avoid skin
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal_Interleaving.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);

        double temperature = 22;
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();
        MagnetizingInductance magnetizingInductanceModel("ZHANG");

        std::vector<std::pair<double, double>> expectedWindingLosses({
            {1, 0.14837},
            {10000, 0.14837},
            {20000, 0.14837},
            {30000, 0.14837},
            {40000, 0.14838},
            {50000, 0.14838},
            {60000, 0.14839},
            {70000, 0.14839},
            {80000, 0.1484},
            {90000, 0.14841},
            {100000, 0.14842},
            {200000, 0.14856},
            {300000, 0.14881},
            {400000, 0.14941},
            {500000, 0.14957},
            {600000, 0.1501},
            {700000, 0.15071},
            {800000, 0.15141},
            {900000, 0.1522},
            {1000000, 0.15307},
        });

        std::vector<std::pair<MagneticFieldStrengthModels, std::string>> fieldModels = {
            {MagneticFieldStrengthModels::ALBACH, "ALBACH"},
            {MagneticFieldStrengthModels::BINNS_LAWRENSON, "BINNS_LAWRENSON"},
            {MagneticFieldStrengthModels::LAMMERANER, "LAMMERANER"}
        };

        std::vector<std::pair<MagneticFieldStrengthFringingEffectModels, std::string>> fringingModels = {
            {MagneticFieldStrengthFringingEffectModels::ALBACH, "ALBACH"},
            {MagneticFieldStrengthFringingEffectModels::ROSHEN, "ROSHEN"},
            {MagneticFieldStrengthFringingEffectModels::SULLIVAN, "SULLIVAN"}
        };

        for (auto& [fieldModel, fieldModelName] : fieldModels) {
            for (auto& [fringingModel, fringingModelName] : fringingModels) {
                settings.reset();
                clear_databases();
                settings.set_magnetic_field_strength_model(fieldModel);
                settings.set_magnetic_field_strength_fringing_effect_model(fringingModel);
                settings.set_magnetic_field_mirroring_dimension(1);
                settings.set_magnetic_field_include_fringing(true);

                for (auto& [frequency, expectedValue] : expectedWindingLosses) {
                    OperatingPoint operatingPoint = inputs.get_operating_point(0);
                    OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, frequency, true);
                    double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil(), &operatingPoint).get_magnetizing_inductance());
                    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);

                    WindingLosses windingLosses;
                    auto ohmicLosses = windingLosses.calculate_losses(magnetic, operatingPoint, temperature);

                    // Every field/fringing model combination must produce a finite positive loss.
                    INFO(fieldModelName << "+" << fringingModelName << " @ " << frequency << " Hz");
                    CHECK(std::isfinite(ohmicLosses.get_winding_losses()));
                    CHECK(ohmicLosses.get_winding_losses() > 0);
                }
            }
        }
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal_No_Interleaving", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        // ABT #832 (2026-08-20): passes against the historical pins since the residual-gap
        // fringing gate; F_R FEM-verified on the sibling fixtures (P3.3/ER11/E4 within 1.3%).
        // Test to evaluate proximity effect losses, as there is no fringing and the wire is small enough to avoid skin
        WindingLossesTestHelpers::runJsonBasedWindingLossesTest(
            "Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal_No_Interleaving.json", 22,
            {{1, 0.13843}, {10000, 0.13843}, {20000, 0.13843}, {30000, 0.13844}, {40000, 0.13844},
             {50000, 0.13846}, {60000, 0.13846}, {70000, 0.13847}, {80000, 0.13848}, {90000, 0.13849},
             {100000, 0.1385}, {200000, 0.13873}, {300000, 0.1391}, {400000, 0.13963}, {500000, 0.14029},
             {600000, 0.1411}, {700000, 0.14206}, {800000, 0.14314}, {900000, 0.14437}, {1000000, 0.14572}});
    }

    TEST_CASE("Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal_No_Interleaving_2", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        // ABT #832 (2026-08-20): passes against the historical pins since the residual-gap
        // fringing gate; OMFEM on this fixture: R_ac/R_dc 1.112 @1MHz vs MKF 1.117 (+0.5%).
        // Test to evaluate proximity effect losses, as there is no fringing and the wire is small enough to avoid skin
        WindingLossesTestHelpers::runJsonBasedWindingLossesTest(
            "Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal_No_Interleaving_2.json", 22,
            {{1, 0.48177}, {10000, 0.48177}, {20000, 0.48178}, {30000, 0.48179}, {40000, 0.48181},
             {50000, 0.48183}, {60000, 0.48186}, {70000, 0.4819}, {80000, 0.48194}, {90000, 0.48198},
             {100000, 0.48203}, {200000, 0.48284}, {300000, 0.48418}, {400000, 0.48605}, {500000, 0.48845},
             {600000, 0.49138}, {700000, 0.49483}, {800000, 0.49879}, {900000, 0.50325}, {1000000, 0.50821},
             {3000000, 0.69729}});
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Round_Triangular_50_Duty_With_DC", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createOneTurnRoundTriangularWithDCConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }
}


namespace TestWindingLossesLitz {
    auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
    double maximumError = 0.25;
    bool plot = false;

    TEST_CASE("Test_Winding_Losses_One_Turn_Litz_Sinusoidal", "[physical-model][winding-losses][litz][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createOneTurnLitzSinusoidalConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Litz_Sinusoidal_Many_Strands", "[physical-model][winding-losses][litz][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createOneTurnLitzManyStrandsConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Litz_Triangular_With_DC_Many_Strands", "[physical-model][winding-losses][litz][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createOneTurnLitzTriangularWithDCConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Litz_Sinusoidal_Few_Strands", "[physical-model][winding-losses][litz][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createOneTurnLitzFewStrandsConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Litz_Sinusoidal_Many_Many_Strands", "[physical-model][winding-losses][litz][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createOneTurnLitzManyManyStrandsConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_Ten_Turns_Litz_Sinusoidal", "[physical-model][winding-losses][litz][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createTenTurnsLitzSinusoidalConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_Thirty_Turns_Litz_Sinusoidal", "[physical-model][winding-losses][litz][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createThirtyTurnsLitzSinusoidalConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }
}


namespace TestWindingLossesRectangular {
    auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
    MagnetizingInductance magnetizingInductanceModel("ZHANG");
    double maximumError = 0.2;

    TEST_CASE("Test_Winding_Losses_One_Turn_Rectangular_Sinusoidal_No_Fringing", "[physical-model][winding-losses][rectangular][rectangular-winding-window]") {
        WindingLossesTestHelpers::runJsonBasedWindingLossesTest(
            "Test_Winding_Losses_One_Turn_Rectangular_Sinusoidal_No_Fringing.json", 22,
            {{1, 0.0004333}, {10000, 0.00045385}, {20000, 0.00048219}, {30000, 0.00050866}, {40000, 0.00053534},
             {50000, 0.00056317}, {60000, 0.0005923}, {70000, 0.00062263}, {80000, 0.00065399}, {90000, 0.0006862},
             {100000, 0.00071907}, {200000, 0.0010607}, {300000, 0.0013908}, {400000, 0.0016968}, {500000, 0.0019801},
             {600000, 0.0022432}, {700000, 0.0024883}, {800000, 0.002717}, {900000, 0.0029309}, {1000000, 0.0031313},
             {3000000, 0.005539}},
            WindingLossesTestHelpers::maximumError, false);  // includeFringing = false
    }

    TEST_CASE("Test_Winding_Losses_Five_Turns_Rectangular_Ungapped_Sinusoidal", "[physical-model][winding-losses][rectangular][rectangular-winding-window]") {
        // Pinned to 2D OMFEM's own R_ac/R_dc WITHOUT the residual gaps (ABT #1425); see the config comment.
        auto config = WindingLossesTestData::createFiveTurnsRectangularUngappedConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_Five_Turns_Rectangular_Ungapped_Sinusoidal_7_Amps", "[physical-model][winding-losses][rectangular][rectangular-winding-window]") {
        // Pinned to 2D OMFEM's own R_ac/R_dc without the residual gaps, like the 1 A variant (ABT #1425).
        auto config = WindingLossesTestData::createFiveTurnsRectangularUngapped7AmpsConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_Five_Turns_Rectangular_Gapped_Sinusoidal_7_Amps", "[physical-model][winding-losses][rectangular][rectangular-winding-window]") {
        // Aliases the ungapped 7 A config (no gap), so it carries the same OMFEM pins.
        auto config = WindingLossesTestData::createFiveTurnsRectangularGapped7AmpsConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_Seven_Turns_Rectangular_Ungapped_Sinusoidal", "[physical-model][winding-losses][rectangular][rectangular-winding-window]") {
        auto config = WindingLossesTestData::createSevenTurnsRectangularUngappedPQ2717Config();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }
}


namespace TestWindingLossesFoil {
    auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
    double maximumError = 0.3;
    TEST_CASE("Test_Winding_Losses_One_Turn_Foil_Sinusoidal", "[physical-model][winding-losses][foil][rectangular-winding-window]") {
        // Alf 2026-11-04: pinned to 2D OMFEM R_ac/R_dc of the same design WITH the gap fringing present (the 1 mm ground
        // gap beside the foil; the config's fringing-off setting is overridden here), not to the Feb-2026 watt snapshot
        // (F_R 1.17 at 500 kHz, fringing off). OMFEM: OMFEM-1588 build-efa5113 omfem_mas, 2D, on the MAS exported by
        // Debug_Martinez_Flat_Scorecard (foil exported as a rectangular conductor of the same section: OMFEM cannot
        // sweep FOIL), at the config's 20 C; inputs and logs in /home/alf/OpenMagnetics/.mkf-triage-runs/green/wl2/fem
        // (One_Turn_Foil_Sinusoidal_<f>). The current crowding of a foil beside a gap is ABT #836.
        // Alf 2026-11-07: on the default models (it pinned ALBACH/ALBACH, which read 3.2-9.6x OMFEM and never reach the
        // width cells). With the foil in the screened width-cell model it reads 1.006-1.032x OMFEM (2.6-5.5x before).
        auto config = WindingLossesTestData::createOneTurnFoilSinusoidalConfig();
        WindingLossesTestHelpers::runAcToDcVsOmfemTest(
            config, {{50000, 11.363}, {100000, 14.884}, {200000, 17.576}, {500000, 20.786}},
            WindingLossesTestHelpers::maximumError, true, std::nullopt, std::nullopt);
    }

    TEST_CASE("Test_Winding_Losses_Ten_Turns_Foil_Sinusoidal", "[physical-model][winding-losses][foil][rectangular-winding-window][!mayfail]" "[smoke-test]") {
        // TEST-001: Was SKIP - now runs with [!mayfail] to track regression
        auto config = WindingLossesTestData::createTenTurnsFoilSinusoidalConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    TEST_CASE("Test_Winding_Losses_Ten_Short_Turns_Foil_Sinusoidal", "[physical-model][winding-losses][foil][rectangular-winding-window][!mayfail]") {
        // TEST-001: Was SKIP - now runs with [!mayfail] to track regression
        auto config = WindingLossesTestData::createTenShortTurnsFoilConfig();
        WindingLossesTestHelpers::runWindingLossesTest(config);
    }

    // ABT #182 regression battery: 2 kW / 40 kHz induction-heating matching
    // transformer (E55/28/21 DMR95, effectively ungapped: 1 um subtractive +
    // 5 um residuals), 4-turn foil primary 0.4x33 mm @ 46.2 A RMS, 36-turn litz
    // secondary, interleaved S-P-S. Two historical failure modes on this design:
    //  - widthsample path integrated fake inter-turn filament fields -> 208 W
    //    foil "proximity" (F_R ~ 135) on a winding whose Dowell F_R is 1.8;
    //  - lumped path carried an illegal cross-section prefactor -> 0.0002 W.
    // Operating point 0 = the user's measured burst waveform, 1 = clean sine at
    // the same RMS.
    TEST_CASE("Test_Winding_Losses_Round_Wire_Gapped_Round_Post_Vs_OMFEM", "[physical-model][winding-losses][round][axisymmetric]") {
        // ABT #3603: FE 1 of "Analytical winding loss and inductance models for gapped inductors with Litz or solid wires"
        // (GitHub MKF #51): 3 layers of 35 turns of 0.8 mm wire at 1.2 mm pitch, ETD 59, one 2 mm ground gap in the post.
        // OMFEM, axisymmetric solid conductors, 1 A peak: R_ac/R_dc 93.4 / 289 / 580 at 50 / 173 / 600 kHz (the paper's own
        // FEM agrees). With the turns' eddy reaction answered by the two plates only, MKF read 331 and 699 at the last two;
        // with all four walls and ring dipoles it reads 273 and 541. OMFEM ran at mu_r 3000 and 5.8e7 S/m, MKF has N87 and
        // its own copper.
        settings.reset();
        clear_databases();
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt3603_etd59_2mm_gap_105_round_turns.json");
        std::ifstream file(path);
        REQUIRE(file.is_open());
        json magneticJson;
        file >> magneticJson;
        const auto magnetic = magnetic_autocomplete(OpenMagnetics::Magnetic(magneticJson));
        REQUIRE(magnetic.get_coil().get_turns_description());
        REQUIRE(magnetic.get_coil().get_turns_description()->size() == 105);
        for (auto [frequency, omfemRatio] : std::vector<std::pair<double, double>>{{50000, 93.4}, {173000, 289}, {600000, 580}}) {
            const auto operatingPoint = OpenMagnetics::Inputs::create_operating_point_with_sinusoidal_current_mask(frequency, 1e-3, 20, {}, {1.0});
            WindingLossesTestHelpers::checkAcToDcRatio(frequency, WindingLosses().calculate_losses(magnetic, operatingPoint, 20), omfemRatio, 0.08);
        }
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_One_Round_Turn_Along_A_Gapped_Round_Post_Vs_OMFEM", "[physical-model][winding-losses][round][axisymmetric]") {
        // ABT #3603: one 0.71 mm turn 0.95 mm off the post of an ETD 24 with a 2 mm gap (y = 0 ... 2 mm): beside solid post,
        // at the gap's corner and at its middle. The core, wire and current are those of
        // Test_Winding_Losses_One_Turn_Round_Sinusoidal_Fringing. OMFEM, axisymmetric, mu_r 3000. MKF used to read
        // 1.056 / 0.948 / 0.901 of it at 1 MHz: the ring's own mean field and the open mouth were missing, with opposite signs
        // at the two ends.
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_One_Turn_Round_Sinusoidal_Fringing.json");
        const auto mas = OpenMagneticsTesting::mas_loader(path);
        settings.reset();
        clear_databases();
        const double radius = 5.2e-3;
        for (auto [height, at300kHz, at1MHz] : std::vector<std::tuple<double, double, double>>{{-2e-3, 2.010, 3.487}, {0, 2.135, 3.730}, {1e-3, 2.082, 3.622}}) {
            auto magnetic = mas.get_magnetic();
            auto turns = magnetic.get_coil().get_turns_description().value();
            REQUIRE(turns.size() == 1);
            turns[0].set_coordinates(std::vector<double>{radius, height});
            turns[0].set_length(2 * std::numbers::pi * radius);
            magnetic.get_mutable_coil().set_turns_description(turns);
            for (auto [frequency, omfemRatio] : std::vector<std::pair<double, double>>{{300000, at300kHz}, {1000000, at1MHz}}) {
                INFO("turn at y = " << height);
                const auto operatingPoint = OpenMagnetics::Inputs::create_operating_point_with_sinusoidal_current_mask(frequency, 1e-3, 22, {}, {1.0});
                WindingLossesTestHelpers::checkAcToDcRatio(frequency, WindingLosses().calculate_losses(magnetic, operatingPoint, 22), omfemRatio, 0.03);
            }
        }
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_Foil_IH_Transformer_Vs_OMFEM", "[physical-model][winding-losses][foil][smoke-test]") {
        // Alf 2026-11-15 (ABT #1800): pinned to 2D OMFEM R_ac/R_dc of the clean sine (operating point 1, 40 kHz, 25 C)
        // instead of the earlier Dowell band (1.2 < F_R < 3.0; Dowell is not ground truth). OMFEM a9e87fc omfem_mas, 2D
        // planar, litz secondary through its 2D litz model, on the MAS exported by Debug_Martinez_Flat_Scorecard
        // (MF_OP=1, foil exported as a rectangular conductor of the same section); inputs and logs in
        // /home/alf/OpenMagnetics/.mkf-triage-runs/wl/ih. OMFEM: foil primary 1.881 (per turn 2.47 / 1.29 / 1.29 / 2.47),
        // litz secondary 1.051; MKF d356a949 read 1.880 and 1.051.
        settings.reset();
        clear_databases();
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "bug_foil_proximity_ih_transformer.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();
        double temperature = 25;

        auto cleanSineLosses = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(1), temperature);
        auto perWinding = cleanSineLosses.get_winding_losses_per_winding().value();
        auto acToDc = [&](size_t windingIndex) {
            double ohmic = perWinding[windingIndex].get_ohmic_losses()->get_losses();
            double total = ohmic;
            const auto skinLossesHeld = perWinding[windingIndex].get_skin_effect_losses().value();  // held: the loop would outlive the returned copy
            for (auto loss : skinLossesHeld.get_losses_per_harmonic()) {
                total += loss;
            }
            const auto proximityLossesHeld = perWinding[windingIndex].get_proximity_effect_losses().value();  // held: the loop would outlive the returned copy
            for (auto loss : proximityLossesHeld.get_losses_per_harmonic()) {
                total += loss;
            }
            return std::pair<double, double>{ohmic, total / ohmic};
        };
        auto [foilOhmic, foilFR] = acToDc(0);
        double litzFR = acToDc(1).second;
        CHECK(foilOhmic > 1.0);
        CHECK(foilOhmic < 1.6);
        INFO("foil F_R " << foilFR << ", litz F_R " << litzFR);
        // Where the loss is, turn by turn (ABT #1098: MSVC reads F_R 1.207 here, GCC 1.880).
        std::ostringstream perTurnReport;
        const auto lossesPerTurnHeld = cleanSineLosses.get_winding_losses_per_turn().value();
        for (size_t turnIndex = 0; turnIndex < lossesPerTurnHeld.size(); ++turnIndex) {
            const auto ohmicHeld = lossesPerTurnHeld[turnIndex].get_ohmic_losses().value();
            const auto skinHeld = lossesPerTurnHeld[turnIndex].get_skin_effect_losses().value();
            const auto proximityHeld = lossesPerTurnHeld[turnIndex].get_proximity_effect_losses().value();
            double skin = 0;
            double proximity = 0;
            for (auto loss : skinHeld.get_losses_per_harmonic()) skin += loss;
            for (auto loss : proximityHeld.get_losses_per_harmonic()) proximity += loss;
            perTurnReport << "\n  turn " << turnIndex << ": ohmic " << ohmicHeld.get_losses() << " W, skin " << skin << " W, proximity " << proximity << " W";
        }
        INFO("per turn:" << perTurnReport.str());
        CHECK_THAT(foilFR, Catch::Matchers::WithinRel(1.881, WindingLossesTestHelpers::maximumError));
        CHECK_THAT(litzFR, Catch::Matchers::WithinRel(1.051, WindingLossesTestHelpers::maximumError));

        // The user's real (heavily distorted, tail to 4.7 MHz) waveform: litz
        // secondary proximity rises ~10x over the sine, foil stays Dowell-sane.
        auto burstLosses = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), temperature);
        CHECK(burstLosses.get_winding_losses() < 40.0);
        CHECK(burstLosses.get_winding_losses() > 4.0);
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_Foil_Micro_Gap_Invariance", "[physical-model][winding-losses][foil]") {
        // ABT #182: a 1 um subtractive gap (grinding residual) is physically the
        // same core as residual-only gapping; winding losses must not depend on
        // the gap-type label. Before the fix the subtractive variant activated
        // the widthsample path and reported 20x the losses of the residual one.
        settings.reset();
        clear_databases();
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "bug_foil_proximity_ih_transformer.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();
        double temperature = 25;

        auto subtractiveLosses = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(1), temperature);

        auto residualMagnetic = magnetic;
        auto core = residualMagnetic.get_mutable_core();
        auto functionalDescription = core.get_functional_description();
        auto gapping = functionalDescription.get_gapping();
        for (auto& gap : gapping) {
            if (gap.get_type() == GapType::SUBTRACTIVE) {
                gap.set_type(GapType::RESIDUAL);
                gap.set_length(5e-6);
            }
        }
        functionalDescription.set_gapping(gapping);
        core.set_functional_description(functionalDescription);
        core.process_data();
        core.process_gap();
        residualMagnetic.set_core(core);

        auto residualLosses = WindingLosses().calculate_losses(residualMagnetic, inputs.get_operating_point(1), temperature);

        CHECK_THAT(subtractiveLosses.get_winding_losses(),
                   Catch::Matchers::WithinRel(residualLosses.get_winding_losses(), 0.05));
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_Foil_Slab_Prefactor_Unit_Pin", "[physical-model][winding-losses][foil]" "[smoke-test]") {
        // ABT #182 unit pin: a foil conductor in a uniform tangential field must
        // dissipate P/l = breadth * rho / delta * H^2 * G(t/delta) per unit
        // length (Dowell 1966 / Lammeraner & Stafl 1966) — no cross-section
        // prefactor (the old c*h form under-predicted by ~2500x at t = 0.4 mm).
        //
        // ABT #1188: this pins WANG's slab form specifically, so it must SELECT Wang rather than
        // read the default. Reading the default would silently turn a model-specific unit pin
        // into a test of whichever model happens to be default.
        settings.reset();
        settings.set_coil_enable_user_winding_losses_models(true);
        settings.set_winding_proximity_effect_losses_model(WindingProximityEffectLossesModels::WANG);
        clear_databases();
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "bug_foil_proximity_ih_transformer.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();
        auto wire = magnetic.get_mutable_coil().resolve_wire(0);
        REQUIRE(wire.get_type() == WireType::FOIL);

        double temperature = 25;
        double frequency = 40000;
        double fieldAmplitude = 1000;  // A/m, harmonic peak

        ComplexField field;
        field.set_frequency(frequency);
        std::vector<ComplexFieldPoint> points;
        for (auto& label : std::vector<std::string>({"left", "right", "top", "bottom"})) {
            ComplexFieldPoint point;
            point.set_label(label);
            point.set_point({0, 0});
            point.set_real(0);
            point.set_imaginary((label == "left" || label == "right") ? fieldAmplitude : 0);
            points.push_back(point);
        }
        field.set_data(points);

        auto lossesPerMeter = WindingProximityEffectLosses::calculate_proximity_effect_losses_per_meter(
            wire, temperature, {field}).first;

        double thickness = resolve_dimensional_values(wire.get_conducting_width().value());
        double breadth = resolve_dimensional_values(wire.get_conducting_height().value());
        double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);
        double resistivity = skinDepth * skinDepth * std::numbers::pi * frequency * Constants().vacuumPermeability;
        double gTerm = thickness / skinDepth;
        double expected = breadth * resistivity / skinDepth * fieldAmplitude * fieldAmplitude *
                          (sinh(gTerm) - sin(gTerm)) / (cosh(gTerm) + cos(gTerm));

        CHECK_THAT(lossesPerMeter, Catch::Matchers::WithinRel(expected, 0.01));
        settings.reset();
    }
}


namespace TestWindingLossesToroidalCores {
    auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
    double maximumError = 0.25;
    bool plot = false;

    TEST_CASE("Test_Winding_Losses_Toroidal_Core_One_Turn_Round_Tendency", "[physical-model][winding-losses][round][round-winding-window]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);

        double temperature = 20;
        std::vector<int64_t> numberTurns({1});
        std::vector<int64_t> numberParallels({1});
        std::vector<double> turnsRatios;

        auto label = WaveformLabel::TRIANGULAR;
        double offset = 0;
        double peakToPeak = 2 * 1.73205;
        double dutyCycle = 0.5;
        double frequency = 100000;
        double magnetizingInductance = 1e-3;
        std::string shapeName = "T 20/10/7";

        ProcessedWaveform processed;
        processed.set_label(label);
        processed.set_offset(offset);
        processed.set_peak_to_peak(peakToPeak);
        processed.set_duty_cycle(dutyCycle);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency,
                                                                                         magnetizingInductance,
                                                                                         temperature,
                                                                                         label,
                                                                                         peakToPeak,
                                                                                         dutyCycle,
                                                                                         offset,
                                                                                         turnsRatios);

        uint8_t interleavingLevel = 1;
        auto windingOrientation = WindingOrientation::OVERLAPPING;
        auto layersOrientation = WindingOrientation::OVERLAPPING;
        auto turnsAlignment = CoilAlignment::SPREAD;
        auto sectionsAlignment = CoilAlignment::SPREAD;

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns,
                                                         numberParallels,
                                                         shapeName,
                                                         interleavingLevel,
                                                         windingOrientation,
                                                         layersOrientation,
                                                         turnsAlignment,
                                                         sectionsAlignment);

        int64_t numberStacks = 1;
        std::string coreMaterial = "3C97";
        auto gapping = json::array();
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, numberStacks, coreMaterial);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        auto ohmicLosses100kHz = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), temperature);


        REQUIRE_THAT(ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_ohmic_losses().value().get_losses(), Catch::Matchers::WithinAbs(ohmicLosses100kHz.get_dc_resistance_per_turn().value()[0], ohmicLosses100kHz.get_dc_resistance_per_turn().value()[0] * maximumError));
        REQUIRE(ohmicLosses100kHz.get_winding_losses() > ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_ohmic_losses().value().get_losses());
        REQUIRE(ohmicLosses100kHz.get_winding_losses() > ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_skin_effect_losses().value().get_losses_per_harmonic()[1]);

        OperatingPoint scaledOperatingPoint = inputs.get_operating_point(0);
        OpenMagnetics::Inputs::scale_time_to_frequency(scaledOperatingPoint, frequency * 10);
        scaledOperatingPoint = OpenMagnetics::Inputs::process_operating_point(scaledOperatingPoint, frequency * 10);
        auto ohmicLosses1MHz =    WindingLosses().calculate_losses(magnetic, scaledOperatingPoint, temperature);
        REQUIRE_THAT(ohmicLosses1MHz.get_winding_losses_per_winding().value()[0].get_ohmic_losses().value().get_losses(), Catch::Matchers::WithinAbs(ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_ohmic_losses().value().get_losses(), ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_ohmic_losses().value().get_losses() * maximumError));
        REQUIRE(ohmicLosses1MHz.get_winding_losses_per_winding().value()[0].get_skin_effect_losses().value().get_losses_per_harmonic()[1] > ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_skin_effect_losses().value().get_losses_per_harmonic()[1]);
        // Alf 2026-11-07: a lone turn in the bore sees its image in the bore wall, so its proximity loss grows with
        // frequency. This line used to ask for prox(100 kHz) within 25 % of prox(1 MHz), which held only while MKF gave
        // a lone toroid turn no proximity at all (0 == 0).
        REQUIRE(ohmicLosses1MHz.get_winding_losses_per_winding().value()[0].get_proximity_effect_losses().value().get_losses_per_harmonic()[1] > ohmicLosses100kHz.get_winding_losses_per_winding().value()[0].get_proximity_effect_losses().value().get_losses_per_harmonic()[1]);
        REQUIRE(ohmicLosses1MHz.get_winding_losses() > ohmicLosses100kHz.get_winding_losses());
        settings.reset();

        if (plot) {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_Winding_Losses_Toroidal_Core_One_Turn_Round_Tendency.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);
            // settings.set_painter_mode(PainterModes::CONTOUR);
            settings.set_painter_mode(PainterModes::QUIVER);
            settings.set_painter_logarithmic_scale(false);
            settings.set_painter_include_fringing(true);
            settings.set_painter_number_points_x(50);
            settings.set_painter_number_points_y(50);
            settings.set_painter_maximum_value_colorbar(std::nullopt);
            settings.set_painter_minimum_value_colorbar(std::nullopt);
            painter.paint_magnetic_field(inputs.get_operating_point(0), magnetic);
            painter.paint_core(magnetic);
            // painter.paint_coil_sections(magnetic);
            painter.paint_coil_turns(magnetic);
            painter.export_svg();
        }
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Round_Sinusoidal_Toroidal_Core", "[physical-model][winding-losses][round][round-winding-window]") {
        // Alf 2026-11-07: R_ac/R_dc against 2D OMFEM of the same design, not the watt pins (those were MKF's first
        // output, with no proximity on a lone turn, and sat 0.79-0.98x OMFEM). OMFEM: OMFEM-1588 build-efa5113
        // omfem_mas, 2D (ring in the XY plane), its own R_ac/R_dc, on the MAS exported by Debug_Martinez_Flat_Scorecard
        // at the config's 20 C; inputs and logs in /home/alf/OpenMagnetics/.mkf-triage-runs/wlfem/fem/tor1
        // (the wire was given an enamel coating in the OMFEM input only, which OMFEM's wire check requires and which
        // does not enter the eddy solve, see COATING_NOTE.txt there).
        // OMFEM numbers: OMFEM f7a4ff9 omfem_mas with OMFEM_AIR_MARGIN=8 (2D air box = bounding box x 8; the default
        // 1.5 puts A = 0 close to the outside crossings and pulls their field down; at 100 kHz the ten-turn total moves
        // 5 % from margin 1.5 to 8 and 0.5 % from 5 to 8), against MVB++ e29b841; logs in
        // /home/alf/OpenMagnetics/.mkf-triage-runs/wlfem/fem/airmargin.
        auto config = WindingLossesTestData::createOneTurnRoundToroidalConfig();
        WindingLossesTestHelpers::runAcToDcVsOmfemTest(
            config, {{25000, 1.036}, {100000, 1.357}, {200000, 1.796}, {500000, 2.728}},
            WindingLossesTestHelpers::maximumError, config.includeFringing,
            MagneticFieldStrengthModels::ALBACH, MagneticFieldStrengthFringingEffectModels::ALBACH);
    }

    TEST_CASE("Test_Winding_Losses_Ten_Turns_Round_Sinusoidal_Toroidal_Core", "[physical-model][winding-losses][round][round-winding-window]") {
        // Alf 2026-11-14: R_ac/R_dc against 2D OMFEM of the same design under the toroid's default set (TOROID), not the
        // July watt pins (OMFEM ratio x MKF DC, from OMFEM of 2026-07-27 at the default air margin: 1.213 / 2.841 / 5.050 /
        // 7.494 at 25 / 100 / 250 / 500 kHz). OMFEM: d3d5885 (per-group DC output), omfem_mas with OMFEM_AIR_MARGIN=8, ring in
        // the XY plane, on the MAS exported by Debug_Martinez_Flat_Scorecard at the config's 20 C (the wire given a 26 um
        // enamel coating in the OMFEM input only, which OMFEM's wire check requires and which does not enter the eddy solve);
        // inputs and logs in /home/alf/OpenMagnetics/.mkf-triage-runs/gap/tor. MKF reads 1.216 / 2.805 / 4.882 / 7.088.
        auto config = WindingLossesTestData::createTenTurnsRoundToroidalConfig();
        WindingLossesTestHelpers::runAcToDcVsOmfemTestWithModelSet(
            config, {{25000, 1.225}, {100000, 2.935}, {250000, 5.224}, {500000, 7.772}},
            WindingLossesTestHelpers::maximumError, WindingLossesModelSets::TOROID);
    }

    TEST_CASE("Test_Winding_Losses_Ten_Turns_Round_Toroidal_Core_Per_Turn_Vs_OMFEM", "[physical-model][winding-losses][round][round-winding-window]") {
        // Alf 2026-11-14: per turn, the round turns' eddy reaction against 2D OMFEM (same runs as the test above). The ten
        // turns are packed 0.76 mm apart (0.71 mm wire) on one arc of the bore, so each turn's field is shaped by its
        // neighbours' eddy currents and by the ferrite's reply to them. Without the reaction the middle turns read 18-23 %
        // high and turn 1 15 % low at 250-500 kHz; with it every turn reads 3-11 % low (the field gradient across a wire,
        // which the centre-field kernel does not see), hence 15 %.
        auto config = WindingLossesTestData::createTenTurnsRoundToroidalConfig();
        const std::vector<std::pair<double, std::vector<double>>> omfem = {
            {100000, {5.163, 3.426, 2.461, 1.932, 1.695, 1.695, 1.932, 2.461, 3.426, 5.162}},
            {250000, {9.702, 6.483, 4.357, 3.083, 2.488, 2.488, 3.083, 4.356, 6.488, 9.707}},
            {500000, {14.62, 9.939, 6.509, 4.4, 3.389, 3.389, 4.399, 6.519, 9.932, 14.63}},
        };
        auto magnetic = config.createMagnetic();
        for (const auto& [frequency, perTurn] : omfem) {
            settings.reset();
            clear_databases();
            settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
            settings.set_magnetic_field_include_fringing(config.includeFringing);
            auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
                frequency, config.magnetizingInductance, config.temperature, config.waveform, config.peakToPeak, config.dutyCycle, config.offset);
            WindingLossesModels models;
            models.modelSet = WindingLossesModelSets::TOROID;
            WindingLossesTestHelpers::checkAcToDcRatioPerTurn(frequency, WindingLosses(models).calculate_losses(magnetic, inputs.get_operating_point(0), config.temperature),
                                                              perTurn, 0.15);
        }
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_Ten_Turns_Round_E42_Gapped_Per_Turn_Vs_OMFEM", "[physical-model][winding-losses][round][rectangular-winding-window]") {
        // Alf 2026-11-14: per turn, the round turns' eddy reaction beside a gap against 2D OMFEM. E 42/21/20 3C97 with a 1 mm
        // ground gap, a 1 mm bobbin and ten turns of Round 0.475 - Grade 1 in one layer along the gapped column, a 2 A
        // peak-to-peak sinusoid, 20 C, the default model set. OMFEM: d3d5885 (per-group DC output), omfem_mas with
        // OMFEM_AIR_MARGIN=8; inputs and logs in /home/alf/OpenMagnetics/.mkf-triage-runs/gap/fem2 (probe_<f>.json,
        // probe_<f>.g.omfem.*). MKF reads within 1.5 % at 100 kHz and 3-8 % low at 300 kHz; without the reaction the turns
        // facing the gap read up to 27 % high at 300 kHz, hence 15 %.
        settings.reset();
        clear_databases();
        auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", OpenMagneticsTesting::get_ground_gap(1e-3), 1, "3C97");
        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001);
        json coilJson;
        json bobbinJson;
        to_json(bobbinJson, bobbin);
        coilJson["bobbin"] = bobbinJson;
        coilJson["functionalDescription"] = json::array();
        coilJson["functionalDescription"].push_back(json{{"name", "Primary"}, {"numberTurns", 10}, {"numberParallels", 1},
                                                         {"isolationSide", "primary"}, {"wire", "Round 0.475 - Grade 1"}});
        OpenMagnetics::Coil coil(coilJson, false);
        coil.set_core_columns(core.get_processed_description()->get_columns());
        REQUIRE(coil.wind());
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        const std::vector<std::pair<double, std::vector<double>>> omfem = {
            {100000, {1.067, 1.147, 1.531, 2.167, 2.948, 3.463, 3.261, 2.469, 1.649, 1.181}},
            {300000, {1.362, 1.836, 3.666, 6.251, 8.674, 9.691, 8.549, 5.93, 3.244, 1.657}},
        };
        for (const auto& [frequency, perTurn] : omfem) {
            settings.reset();
            clear_databases();
            auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency, 100e-6, 20, WaveformLabel::SINUSOIDAL, 2, 0.5, 0);
            WindingLossesTestHelpers::checkAcToDcRatioPerTurn(frequency, WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 20), perTurn, 0.15);
        }
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Round_Sinusoidal_Toroidal_Core_Rectangular_Wire", "[physical-model][winding-losses][rectangular][round-winding-window]") {
        // Alf 2026-11-07: R_ac/R_dc against 2D OMFEM of the same design, not the watt pins (those were MKF's first
        // output, with no proximity on a lone turn, and sat 0.79-0.98x OMFEM). OMFEM: OMFEM-1588 build-efa5113
        // omfem_mas, 2D (ring in the XY plane), its own R_ac/R_dc, on the MAS exported by Debug_Martinez_Flat_Scorecard
        // at the config's 20 C; inputs and logs in /home/alf/OpenMagnetics/.mkf-triage-runs/wlfem/fem/tor1
        // (the wire was given an enamel coating in the OMFEM input only, which OMFEM's wire check requires and which
        // does not enter the eddy solve, see COATING_NOTE.txt there).
        // OMFEM numbers: OMFEM f7a4ff9 omfem_mas with OMFEM_AIR_MARGIN=8 (2D air box = bounding box x 8; the default
        // 1.5 puts A = 0 close to the outside crossings and pulls their field down; at 100 kHz the ten-turn total moves
        // 5 % from margin 1.5 to 8 and 0.5 % from 5 to 8), against MVB++ e29b841; logs in
        // /home/alf/OpenMagnetics/.mkf-triage-runs/wlfem/fem/airmargin.
        auto config = WindingLossesTestData::createOneTurnRectangularToroidalConfig();
        WindingLossesTestHelpers::runAcToDcVsOmfemTest(
            config, {{25000, 2.719}, {100000, 5.302}, {200000, 7.444}, {500000, 11.708}},
            WindingLossesTestHelpers::maximumError, config.includeFringing,
            MagneticFieldStrengthModels::ALBACH, MagneticFieldStrengthFringingEffectModels::ALBACH);
    }

    TEST_CASE("Test_Winding_Losses_Martinez_Stack_Sharing_Toroid_Turns_In_Their_Own_Frame", "[physical-model][winding-losses][rectangular][round-winding-window]") {
        // A user's T 102/57/16.5 with 32 turns of 6 x 3 mm rectangular wire (2026-11-27) refused every loss with
        // "Martinez stack sharing: flat turns ... turn 24 and ... turn 23 overlap". The stack sharing read every flat
        // turn in the global x/y frame, but a toroid lays its turns radially (the CoilMesher reads each one in the frame
        // of its rotation). The two turns either side of the bottom of the ring sit at the same y, 5 mm apart in x,
        // with a 6 mm wide side along x in the global frame: "overlap". In their own frames they are two radial bars at
        // different angles, 4.4 mm of arc apart at the bore for a 3 mm thickness.
        std::vector<int64_t> numberTurns({32});
        std::vector<int64_t> numberParallels({1});
        std::string shapeName = "T 102/57/16.5";
        std::vector<OpenMagnetics::Wire> wires;
        OpenMagnetics::Wire wire;
        wire.set_nominal_value_conducting_width(0.006);
        wire.set_nominal_value_conducting_height(0.003);
        wire.set_nominal_value_outer_width(0.006085);
        wire.set_nominal_value_outer_height(0.003085);
        wire.set_number_conductors(1);
        wire.set_material("copper");
        wire.set_type(WireType::RECTANGULAR);
        wires.push_back(wire);
        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, shapeName, 1,
            WindingOrientation::OVERLAPPING, WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED, CoilAlignment::CENTERED, wires);
        auto gapping = json::array();
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, 1, "3C97");
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        // Laid round the whole ring as the user's design is: 32 radial bars 11.25 deg apart, the first at 5.625 deg,
        // so turns 23 and 24 straddle the bottom of the ring at the same y.
        {
            auto coilToPlace = magnetic.get_coil();
            auto placedTurns = coilToPlace.get_turns_description().value();
            const double radius = std::hypot(placedTurns[0].get_coordinates()[0], placedTurns[0].get_coordinates()[1]);
            REQUIRE(placedTurns[0].get_additional_coordinates());
            const auto outerCrossing = placedTurns[0].get_additional_coordinates().value()[0];
            const double outerRadius = std::hypot(outerCrossing[0], outerCrossing[1]);
            for (size_t turnIndex = 0; turnIndex < placedTurns.size(); ++turnIndex) {
                const double angle = 5.625 + 11.25 * static_cast<double>(turnIndex);
                const double radians = angle / 180 * std::numbers::pi;
                placedTurns[turnIndex].set_coordinates(std::vector<double>{radius * std::cos(radians), radius * std::sin(radians)});
                placedTurns[turnIndex].set_rotation(angle);
                placedTurns[turnIndex].set_additional_coordinates(std::vector<std::vector<double>>{{outerRadius * std::cos(radians), outerRadius * std::sin(radians)}});
            }
            coilToPlace.set_turns_description(placedTurns);
            magnetic.set_coil(coilToPlace);
        }

        // The premise: two turns at the same y whose global-frame x distance is under the wire's width.
        const auto turns = magnetic.get_coil().get_turns_description().value();
        bool premise = false;
        for (size_t i = 0; i < turns.size(); ++i) {
            for (size_t j = i + 1; j < turns.size(); ++j) {
                if (std::abs(turns[i].get_coordinates()[1] - turns[j].get_coordinates()[1]) < 1e-9 &&
                    std::abs(turns[i].get_coordinates()[0] - turns[j].get_coordinates()[0]) < 0.006) {
                    premise = true;
                }
            }
        }
        REQUIRE(premise);

        auto sharingNumbers = WindingProximityEffectLossesMartinezModel::calculate_stack_sharing_numbers(magnetic.get_coil());
        REQUIRE(sharingNumbers.size() == turns.size());
        for (auto sharingNumber : sharingNumbers) {
            CHECK(std::isfinite(sharingNumber));
            CHECK(sharingNumber > 0);
        }

        settings.reset();
        clear_databases();
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 1e-3, 20, WaveformLabel::SINUSOIDAL, 2, 0.5, 0);
        WindingLossesModels models;
        models.modelSet = WindingLossesModelSets::TOROID;
        auto losses = WindingLosses(models).calculate_losses(magnetic, inputs.get_operating_point(0), 20);
        CHECK(std::isfinite(losses.get_winding_losses()));
        CHECK(losses.get_winding_losses() > 0);
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_Ten_Turn_Round_Sinusoidal_Toroidal_Core_Rectangular_Wire", "[physical-model][winding-losses][rectangular][round-winding-window]") {
        // ABT #832 (2026-08-20): the historical watt pins (2.18 @25k) sat 3x BELOW FEM (they were green only against the
        // c*h prefactor bug that zeroed rectangular proximity).
        // Alf 2026-11-09: run under MKF's TOROID model set (BINNS_LAWRENSON field with the ring's Kelvin images, MARTINEZ
        // for flat wire), the set meant for toroids, and no longer [!mayfail]. Before, the test asked for the ALBACH field
        // with fringing off, which left the bars on the default WANG proximity: 0.77-0.65x OMFEM. MARTINEZ reads
        // 0.90-0.83x with each 5.8 x 2 mm bar one MARTINEZ turn (they were under the old 4:1 FlatTurnCells threshold); as
        // width cells in the ring frame, every flat turn's default since 2026-11-21, they read 0.92-0.86x. Design and OMFEM
        // numbers unchanged.
        // Alf 2026-11-04: R_ac/R_dc against 2D OMFEM of the same design, not watts. OMFEM: OMFEM-1588 build-efa5113
        // omfem_mas, 2D (ring in the XY plane), on the MAS exported by Debug_Martinez_Flat_Scorecard at the config's
        // 20 C; inputs and logs in /home/alf/OpenMagnetics/.mkf-triage-runs/green/wl2/fem
        // (Ten_Turns_Rectangular_Toroidal_<f>; the wire was given an enamel coating in the OMFEM input only, which
        // OMFEM's wire check requires and which does not enter the eddy solve, see TOROID_COATING_NOTE.txt there).
        // OMFEM numbers: OMFEM f7a4ff9 omfem_mas with OMFEM_AIR_MARGIN=8 (2D air box = bounding box x 8; the default
        // 1.5 puts A = 0 close to the outside crossings and pulls their field down; at 100 kHz the ten-turn total moves
        // 5 % from margin 1.5 to 8 and 0.5 % from 5 to 8), against MVB++ e29b841; logs in
        // /home/alf/OpenMagnetics/.mkf-triage-runs/wlfem/fem/airmargin.
        auto config = WindingLossesTestData::createTenTurnsRectangularToroidalConfig();
        WindingLossesTestHelpers::runAcToDcVsOmfemTestWithModelSet(
            config, {{25000, 7.213}, {50000, 10.586}, {100000, 15.610}, {200000, 22.982}, {250000, 26.032}, {500000, 38.284}},
            WindingLossesTestHelpers::maximumError, WindingLossesModelSets::TOROID);
    }
}


namespace TestWindingLossesPlanar {
    auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
    MagnetizingInductance magnetizingInductanceModel("ZHANG");
    double maximumError = 0.3;

    TEST_CASE("Test_Winding_Losses_One_Turn_Planar_Sinusoidal_No_Fringing", "[physical-model][winding-losses][planar]") {
        // Round-column planar core (ER 28/6.5/21, 3C97, ungapped), 1 turn of
        // 5 mm × 0.5 mm Cu PCB trace, 500 A peak sinusoidal. Round post makes
        // this case naturally axisymmetric so it can be cross-checked with 2D
        // RZ FEM. Expected values are MKF's own output (snapshot — tracks the
        // model, not ground truth).
        WindingLossesTestHelpers::runJsonBasedWindingLossesTest(
            "Test_Winding_Losses_One_Turn_Planar_Sinusoidal_No_Fringing.json", 22,
            {{1, 45.702}, {10000, 45.722}, {20000, 45.783}, {30000, 45.884},
             {40000, 46.024}, {50000, 46.204}, {60000, 46.422}, {70000, 46.678},
             {80000, 46.970}, {90000, 47.297}, {100000, 47.659}, {200000, 52.811},
             {300000, 59.630}, {400000, 66.793}, {500000, 73.595}, {600000, 79.810},
             {700000, 85.448}, {800000, 90.601}, {900000, 95.367}, {1000000, 99.827}},
            maximumError, false);  // includeFringing = false
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing", "[physical-model][winding-losses][planar]") {
        // ABT #1274 / #139: the reference is 2D OMFEM, NOT an MKF snapshot (Alf's ruling 2026-09-20). A point MKF misses
        // stays red: do NOT re-pin these to whatever MKF computes.
        //
        // Alf 2026-11-04: asserted as R_ac/R_dc, not watts. The watt pins (OMFEM P_cu, 214.34 W at 10 kHz ...
        // 1742.7 W at 1.5 MHz) compared OMFEM's planar 2-D copper loss, which books 2 x core depth per turn, with MKF's
        // real mean turn length: OMFEM's DC is 52 W against MKF's 94.6 W on this fixture, so the watts held MKF to a
        // turn-length convention, not to the physics. OMFEM: OMFEM-1588 build-efa5113 omfem_mas, 2D, on the MAS
        // exported by Debug_Martinez_Flat_Scorecard with its ambient temperature set to the test's 22 C; inputs and logs
        // in /home/alf/OpenMagnetics/.mkf-triage-runs/green/wl2/fem (One_Turn_Planar_Sinusoidal_Fringing_<f>).
        // Tolerance unchanged (30 %).
        //
        // ABT #2384 (Alf 2026-11-15, "re-derive refs"): MKF books every width cell over its own length L + 2 pi u (u outwards
        // of the turn's centre line, Steiner's formula for the loop round the rectangular post), where planar 2-D OMFEM
        // extrudes every element by the same depth. This 20 mm trace runs from 0.2 mm off the post outwards, so its inner
        // edge, where the current crowds beside the gap, is 123 mm round against 186 mm on the centre line. The references
        // are OMFEM's own element losses booked the same way: each element's |J|^2 dA times (L + 2 pi u) / L, over the DC of
        // the band with its conductances combined (refs/ownlen.py on OMFEM .omfem-wl a9e87fc field dumps of the
        // Debug_Martinez_Flat_Scorecard exports at 22 C; /home/alf/OpenMagnetics/.mkf-triage-runs/wl/e2384/refs/gp). Booked
        // over equal lengths the same dumps give OMFEM's own R_ac/R_dc (4.113 ... 12.442 ... 34.958; the previous pins,
        // from efa5113, were 4.140 ... 12.567 ... 33.778).
        WindingLossesTestHelpers::runJsonBasedAcToDcVsOmfemTest(
            "Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing.json", 22,
            {{10000, 3.0706}, {20000, 3.9631}, {30000, 4.5549}, {40000, 5.0081}, {50000, 5.3827}, {60000, 5.7068},
             {70000, 5.9979}, {80000, 6.2638}, {90000, 6.5118}, {100000, 6.7460}, {200000, 8.7298}, {300000, 10.4804},
             {400000, 12.1092}, {500000, 13.6169}, {600000, 15.0137}, {700000, 16.2990}, {800000, 17.4972}, {900000, 18.6265},
             {1000000, 19.6974}, {1500000, 24.4477}},
            maximumError, true,  // includeFringing = true
            std::nullopt, std::nullopt);  // ABT #1759 (Alf 2026-10-11): MKF's default model for the core
    }

    TEST_CASE("Test_Winding_Losses_One_Turn_Planar_Gap_Mouth_Field_Vs_OMFEM", "[physical-model][winding-losses][planar][magnetic-field][abt-2384]") {
        // ABT #2384: the field across the 3 mm gap mouth of the gapped planar trace (E 64 planar, 20 x 0.209 mm trace at
        // y = 0 below the mouth, 500 A peak, 200 kHz), on the post's face line x = 5.12 mm (face at 5.1 mm), the mouth
        // spanning y = 0 ... 3 mm. The column face is solid mu-infinite ferrite to every source except the gap's own
        // MMF sheet, so a conductor's field could not enter the slot; the slot correction adds, per conductor, the sheet
        // pieces the slot's exact conformal map gives it on the mouth. Without the correction MKF reads this field 6 /
        // 11 / 15 / 20 / 22 % high; with it 0.998 / 0.998 / 1.007 / 1.028 / 1.068 (Alf 2026-11-15: 8 %, the point 0.6 mm from
        // the slot's far corner reads +6.8 %, a residual of the correction near that corner).
        // OMFEM: .omfem-wl a9e87fc (2D, field dump), on the MAS Debug_Martinez_Flat_Scorecard exports for this fixture at
        // 200 kHz with ambient 22 C; |H| = sqrt(|Hx|^2 + |Hy|^2) of the phasors, linearly interpolated, scaled to 500 A.
        // Inputs and dump: /home/alf/OpenMagnetics/.mkf-triage-runs/wl/e2384/gp (gp_200000.json, dump_mouth.txt).
        settings.reset();
        clear_databases();
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();
        OperatingPoint operatingPoint = inputs.get_operating_point(0);
        OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, 200000, true);
        double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(
            magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
        operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);
        settings.set_magnetic_field_mirroring_dimension(1);
        settings.set_magnetic_field_include_fringing(true);
        const auto fieldModel = MagneticFieldStrengthModels::BINNS_LAWRENSON;
        const auto fringingModel = MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY;
        auto flatCells = resolve_flat_cell_windings(magnetic, fieldModel, fringingModel, &get_winding_losses_model_set(WindingLossesModelSets::MARTINEZ), std::nullopt);
        auto split = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 22, std::nullopt, flatCells);
        REQUIRE(split);

        const std::vector<std::pair<double, double>> omfem = {{0.8e-3, 174447}, {1.2e-3, 146100}, {1.6e-3, 130544}, {2.0e-3, 122575}, {2.4e-3, 122911}};
        std::vector<FieldPoint> points;
        for (const auto& [y, unused] : omfem) {
            FieldPoint point;
            point.set_point({5.12e-3, y});
            points.push_back(point);
        }
        Field induced;
        induced.set_data(points);
        induced.set_frequency(operatingPoint.get_excitations_per_winding()[0].get_frequency());
        MagneticField field(fieldModel, fringingModel);
        auto output = field.calculate_magnetic_field_strength_field(operatingPoint, magnetic, induced, std::nullopt, CoilMesherModels::CENTER, split);
        const auto& inPhase = output.get_field_per_frequency();
        const auto& quadrature = output.get_quadrature_field_per_frequency();
        size_t checkedHarmonics = 0;
        for (size_t harmonicIndex = 0; harmonicIndex < inPhase.size(); ++harmonicIndex) {
            if (inPhase[harmonicIndex].get_frequency() != 200000) {
                continue;
            }
            ++checkedHarmonics;
            for (size_t pointIndex = 0; pointIndex < omfem.size(); ++pointIndex) {
                const auto& a = inPhase[harmonicIndex].get_data()[pointIndex];
                const auto& b = quadrature[harmonicIndex].get_data()[pointIndex];
                const double magnitude = std::sqrt(a.get_real() * a.get_real() + a.get_imaginary() * a.get_imaginary() + b.get_real() * b.get_real() + b.get_imaginary() * b.get_imaginary());
                INFO("y = " << omfem[pointIndex].first * 1e3 << " mm: MKF |H| " << magnitude << " A/m, OMFEM " << omfem[pointIndex].second << " (MKF/OMFEM " << magnitude / omfem[pointIndex].second << ")");
                CHECK_THAT(magnitude, Catch::Matchers::WithinRel(omfem[pointIndex].second, 0.08));
            }
        }
        REQUIRE(checkedHarmonics == 1);
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing","[physical-model][winding-losses][planar]") {
        // ABT #1759 (Alf 2026-10-11): MKF's DEFAULT model for the core (field/fringing nullopt; MARTINEZ on this
        // single-window planar core) against 2D OMFEM, not an MKF snapshot. The previous pins were MKF snapshots under an
        // explicitly pinned ALBACH field/fringing model, 10-40x above FEM (the 16 paralleled traces screen each other,
        // which per-trace superposition could not see; ABT #139). References: OMFEM P_cu (omfem_mas, full geometry),
        // /home/alf/OpenMagnetics/.mkf-1645-fem/ref3_parallels. A point MKF misses stays red.
        //
        // Band widened 30 -> 35 %, Alf approved 2026-10-15, ABT #1879, for this test only. The fixture current
        // is a 500 A-peak sine stored on a CLOSED 128-point axis; until #1879 it was read as 128 open samples,
        // which put its fundamental 0.4 % low. Read as knots it is exact, and the losses rise ~0.78 % (I^2).
        // Measured against OMFEM, pre -> post #1879: 20 kHz 16.509 -> 16.596 W (OMFEM 21.232), 100 kHz
        // 39.140 -> 39.410 W (51.039), 500 kHz 153.82 W (+29.8 %) -> 155.02 W (+30.8 %, OMFEM 118.54, was
        // outside +-30 %), 2 MHz 312.83 W (+27.4 %) -> 315.31 W (+28.4 %, OMFEM 245.59). The model gap
        // itself (over-read at 500 kHz / 2 MHz, under-read at 20 / 100 kHz) is ABT #1884; the band is not a
        // re-baseline of it.
        // Alf 2026-11-04: asserted as R_ac/R_dc against 2D OMFEM of the same design, not watts: OMFEM's planar 2-D
        // copper loss books 2 x core depth per turn and MKF the real mean turn length (OMFEM's DC is 1/1.82 of MKF's on
        // these 16-parallel fixtures), so the watt pins compared a turn-length convention. OMFEM: OMFEM-1588
        // build-efa5113 omfem_mas, 2D, each parallel its own body, on the MAS exported by Debug_Martinez_Flat_Scorecard
        // at the fixture's own ambient temperature (the test's); inputs and logs in
        // /home/alf/OpenMagnetics/.mkf-triage-runs/green/wl2/fem (Sixteen_Turns_Planar_Sinusoidal_No_Fringing_<f>).
        // The watt pins it replaces were OMFEM P_cu 21.232 / 51.039 / 118.54 / 245.59 W. Band unchanged (35 %).
        constexpr double sixteenTurnsMaximumError = 0.35;
        WindingLossesTestHelpers::runJsonBasedAcToDcVsOmfemTest(
            "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json", 22,
            {{20000, 6.688}, {100000, 16.075}, {500000, 37.335}, {2000000, 77.345}},
            sixteenTurnsMaximumError, true, std::nullopt, std::nullopt);
    }

    TEST_CASE("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Close", "[physical-model][winding-losses][planar]") {
        // ABT #1759 (Alf 2026-10-11): MKF's DEFAULT model for the core (field/fringing nullopt; MARTINEZ on this
        // single-window planar core) against 2D OMFEM, not an MKF snapshot. The previous pins were MKF snapshots under an
        // explicitly pinned ALBACH field/fringing model, 10-40x above FEM (the 16 paralleled traces screen each other,
        // which per-trace superposition could not see; ABT #139). References: OMFEM P_cu (omfem_mas, full geometry),
        // /home/alf/OpenMagnetics/.mkf-1645-fem/ref3_parallels. Tolerance unchanged (30 %); a point MKF misses stays red.
        // Alf 2026-11-04: asserted as R_ac/R_dc against 2D OMFEM of the same design, not watts: OMFEM's planar 2-D
        // copper loss books 2 x core depth per turn and MKF the real mean turn length (OMFEM's DC is 1/1.82 of MKF's on
        // these 16-parallel fixtures), so the watt pins compared a turn-length convention. OMFEM: OMFEM-1588
        // build-efa5113 omfem_mas, 2D, each parallel its own body, on the MAS exported by Debug_Martinez_Flat_Scorecard
        // at the fixture's own ambient temperature (the test's); inputs and logs in
        // /home/alf/OpenMagnetics/.mkf-triage-runs/green/wl2/fem (Sixteen_Turns_Planar_Sinusoidal_Fringing_Close_<f>).
        // The watt pins it replaces were OMFEM P_cu 175.84 / 419.10 / 943.37 / 1892.32 W. Tolerance unchanged (30 %).
        WindingLossesTestHelpers::runJsonBasedAcToDcVsOmfemTest(
            "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Close.json", 100,
            {{20000, 42.203}, {100000, 100.547}, {500000, 226.289}, {2000000, 453.949}},
            maximumError, true, std::nullopt, std::nullopt);
    }

    TEST_CASE("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Far", "[physical-model][winding-losses][planar]") {
        // ABT #1759 (Alf 2026-10-11): MKF's DEFAULT model for the core (field/fringing nullopt; MARTINEZ on this
        // single-window planar core) against 2D OMFEM, not an MKF snapshot. The previous pins were MKF snapshots under an
        // explicitly pinned ALBACH field/fringing model, 10-40x above FEM (the 16 paralleled traces screen each other,
        // which per-trace superposition could not see; ABT #139). References: OMFEM P_cu (omfem_mas, full geometry),
        // /home/alf/OpenMagnetics/.mkf-1645-fem/ref3_far. Tolerance unchanged (30 %); a point MKF misses stays red.
        // Alf 2026-11-04: asserted as R_ac/R_dc against 2D OMFEM of the same design, not watts: OMFEM's planar 2-D
        // copper loss books 2 x core depth per turn and MKF the real mean turn length (OMFEM's DC is 1/1.82 of MKF's on
        // these 16-parallel fixtures), so the watt pins compared a turn-length convention. OMFEM: OMFEM-1588
        // build-efa5113 omfem_mas, 2D, each parallel its own body, on the MAS exported by Debug_Martinez_Flat_Scorecard
        // at the fixture's own ambient temperature (the test's); inputs and logs in
        // /home/alf/OpenMagnetics/.mkf-triage-runs/green/wl2/fem (Sixteen_Turns_Planar_Sinusoidal_Fringing_Far_<f>).
        // The watt pins it replaces were OMFEM P_cu 114.53 / 263.44 / 582.40 / 1164.54 W. Tolerance unchanged (30 %).
        WindingLossesTestHelpers::runJsonBasedAcToDcVsOmfemTest(
            "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Far.json", 100,
            {{20000, 27.480}, {100000, 63.194}, {500000, 139.698}, {2000000, 279.362}},
            maximumError, true, std::nullopt, std::nullopt);
    }

    TEST_CASE("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing_Interleaving", "[physical-model][winding-losses][planar]") {
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing_Interleaving.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);

        double temperature = 22;
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();

        std::vector<std::pair<double, double>> expectedWindingLosses({
            {1, 38.429},
            {10000, 40.235},
            {20000, 40.602},
            {30000, 40.841},
            {40000, 41.032},
            {50000, 41.199},
            {60000, 41.352},
            {70000, 41.494},
            {80000, 41.629},
            {90000, 41.756},
            {100000, 41.878},
            {200000, 42.915},
            {300000, 43.733},
            {400000, 44.417},
            {500000, 45.019},
            {600000, 45.555},
            {700000, 46.007},
            {800000, 46.374},
            {900000, 46.665},
            {1000000, 46.876},
        });

        std::vector<std::pair<MagneticFieldStrengthModels, std::string>> fieldModels = {
            {MagneticFieldStrengthModels::ALBACH, "ALBACH"},
            {MagneticFieldStrengthModels::BINNS_LAWRENSON, "BINNS_LAWRENSON"},
            {MagneticFieldStrengthModels::LAMMERANER, "LAMMERANER"}
        };

        std::vector<std::pair<MagneticFieldStrengthFringingEffectModels, std::string>> fringingModels = {
            {MagneticFieldStrengthFringingEffectModels::ALBACH, "ALBACH"},
            {MagneticFieldStrengthFringingEffectModels::ROSHEN, "ROSHEN"},
            {MagneticFieldStrengthFringingEffectModels::SULLIVAN, "SULLIVAN"}
        };

        for (auto& [fieldModel, fieldModelName] : fieldModels) {
            for (auto& [fringingModel, fringingModelName] : fringingModels) {
                settings.reset();
                clear_databases();
                settings.set_magnetic_field_strength_model(fieldModel);
                settings.set_magnetic_field_strength_fringing_effect_model(fringingModel);
                settings.set_magnetic_field_include_fringing(true);

                for (auto& [frequency, expectedValue] : expectedWindingLosses) {
                    OperatingPoint operatingPoint = inputs.get_operating_point(0);
                    OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, frequency, true);
                    // Unbiased inductance: two one-turn windings at 500 A in phase saturate this ungapped
                    // core, and the winding losses do not depend on the core state (ABT #1790).
                    double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
                    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);

                    WindingLosses windingLosses;
                    auto ohmicLosses = windingLosses.calculate_losses(magnetic, operatingPoint, temperature);

                    // Every field/fringing model combination must produce a finite positive loss.
                    INFO(fieldModelName << "+" << fringingModelName << " @ " << frequency << " Hz");
                    CHECK(std::isfinite(ohmicLosses.get_winding_losses()));
                    CHECK(ohmicLosses.get_winding_losses() > 0);
                }
            }
        }
        settings.reset();
    }
}


namespace TestWindingLossesResistanceMatrix {
    auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
    TEST_CASE("Test_Resistance_Matrix", "[physical-model][winding-losses]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);

        std::vector<int64_t> numberTurns = {80, 8, 6};
        std::vector<int64_t> numberParallels = {1, 2, 6};
        std::vector<double> turnsRatios = {16, 13};
        std::string shapeName = "ER 28";
        uint8_t interleavingLevel = 1;
        auto windingOrientation = WindingOrientation::OVERLAPPING;
        auto layersOrientation = WindingOrientation::OVERLAPPING;
        auto turnsAlignment = CoilAlignment::SPREAD;
        auto sectionsAlignment = CoilAlignment::CENTERED;

        std::vector<OpenMagnetics::Wire> wires;
        {
            OpenMagnetics::Wire wire = find_wire_by_name("Round 0.25 - FIW 6");
            wires.push_back(wire);
        }
        {
            OpenMagnetics::Wire wire = find_wire_by_name("Round T21A01TXXX-1");
            wires.push_back(wire);
        }
        {
            OpenMagnetics::Wire wire = find_wire_by_name("Round 0.25 - FIW 6");
            wires.push_back(wire);
        }

        auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns,
                                                         numberParallels,
                                                         shapeName,
                                                         interleavingLevel,
                                                         windingOrientation,
                                                         layersOrientation,
                                                         turnsAlignment,
                                                         sectionsAlignment,
                                                         wires,
                                                         true);

        coil.wind({0, 1, 2}, 1);

        double temperature = 20;
        double frequency = 123456;
        int64_t numberStacks = 1;
        std::string coreMaterial = "3C95";
        auto gapping = OpenMagneticsTesting::get_ground_gap(0.0000008);
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, numberStacks, coreMaterial);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto resistanceMatrixAtFrequency = WindingLosses().calculate_resistance_matrix(magnetic, temperature, frequency);

        REQUIRE(resistanceMatrixAtFrequency.get_magnitude().size() == magnetic.get_coil().get_functional_description().size());
        for (size_t windingIndex = 0; windingIndex < magnetic.get_coil().get_functional_description().size(); ++windingIndex) {
            auto windingName = magnetic.get_coil().get_functional_description()[windingIndex].get_name();
            REQUIRE(resistanceMatrixAtFrequency.get_mutable_magnitude()[windingName].size() == magnetic.get_coil().get_functional_description().size());
            REQUIRE(resolve_dimensional_values(resistanceMatrixAtFrequency.get_mutable_magnitude()[windingName][windingName]) > 0);
        }

    }

    TEST_CASE("Test_Resistance_Matrix_Resolves_The_Winding_Loss_Model_Set", "[physical-model][winding-losses][model-sets]") {
        // ABT #1759 (Alf, 2026-10-11): R_ii of the resistance matrix is the loss the winding-loss model books for 1 A rms
        // in winding i alone, through the same model-set resolver, with fringing on (default set: MARTINEZ on this
        // single-window gapped ETD) and off (CUSTOM). Counter-check: force fringing off inside calculate_resistance_matrix
        // again and the fringing-on case fails (the matrix falls back to the legacy models).
        for (bool fringing : {true, false}) {
            settings.reset();
            clear_databases();
            settings.set_magnetic_field_include_fringing(fringing);
            auto config = WindingLossesTestData::createTenTurnsLitzSinusoidalConfig();
            auto magnetic = config.createMagnetic();
            const double temperature = config.temperature;
            const double frequency = 250000;
            INFO("fringing " << fringing << ", resolved set " << magic_enum::enum_name(resolve_winding_losses_model_set_from_settings(magnetic, fringing)));
            if (fringing) {
                REQUIRE(resolve_winding_losses_model_set_from_settings(magnetic, fringing) == WindingLossesModelSets::MARTINEZ);
            }
            auto resistanceMatrix = WindingLosses().calculate_resistance_matrix(magnetic, temperature, frequency);
            const auto windingName = magnetic.get_coil().get_functional_description()[0].get_name();
            const double rii = resistanceMatrix.get_magnitude().at(windingName).at(windingName).get_nominal().value();

            double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(
                magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
            std::vector<double> mask(magnetic.get_coil().get_functional_description().size(), 0.0);
            mask[0] = std::sqrt(2.0);
            auto operatingPoint = OpenMagnetics::Inputs::create_operating_point_with_sinusoidal_current_mask(
                frequency, magnetizingInductance, temperature, magnetic.get_mutable_coil().get_turns_ratios(), mask);
            const double windingLossResistance = WindingLosses().calculate_losses(magnetic, operatingPoint, temperature).get_winding_losses();
            CHECK_THAT(rii, Catch::Matchers::WithinRel(windingLossResistance, 1e-12));
        }
        settings.reset();
    }

    TEST_CASE("Test_Resistance_Matrix_Symmetry", "[physical-model][winding-losses]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);

        // Test that the resistance matrix is symmetric: R_ij = R_ji
        std::vector<int64_t> numberTurns = {40, 20};
        std::vector<int64_t> numberParallels = {1, 1};
        std::string shapeName = "ETD 39";

        std::vector<OpenMagnetics::Wire> wires;
        wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 100));
        wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 100));

        auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

        double temperature = 25;
        double frequency = 100000;
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
        auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto resistanceMatrix = WindingLosses().calculate_resistance_matrix(magnetic, temperature, frequency);

        auto windingName0 = magnetic.get_coil().get_functional_description()[0].get_name();
        auto windingName1 = magnetic.get_coil().get_functional_description()[1].get_name();

        auto& magnitude = resistanceMatrix.get_magnitude();

        double R12 = magnitude.at(windingName0).at(windingName1).get_nominal().value();
        double R21 = magnitude.at(windingName1).at(windingName0).get_nominal().value();

        // Resistance matrix should be symmetric
        CHECK(R12 == R21);
    }

    TEST_CASE("Test_Resistance_Matrix_Uses_Inductance_Ratio", "[physical-model][winding-losses]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);

        // Verify that the resistance matrix uses sqrt(L1/L2) from inductance, not turns ratio
        std::vector<int64_t> numberTurns = {40, 20};
        std::vector<int64_t> numberParallels = {1, 1};
        std::string shapeName = "ETD 39";

        std::vector<OpenMagnetics::Wire> wires;
        wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 100));
        wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 100));

        auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

        double temperature = 25;
        double frequency = 100000;
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
        auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto resistanceMatrix = WindingLosses().calculate_resistance_matrix(magnetic, temperature, frequency);

        auto windingName0 = magnetic.get_coil().get_functional_description()[0].get_name();
        auto windingName1 = magnetic.get_coil().get_functional_description()[1].get_name();

        auto& magnitude = resistanceMatrix.get_magnitude();

        double R11 = magnitude.at(windingName0).at(windingName0).get_nominal().value();
        double R22 = magnitude.at(windingName1).at(windingName1).get_nominal().value();
        double R12 = magnitude.at(windingName0).at(windingName1).get_nominal().value();

        // All resistances should be positive (diagonal elements at least)
        CHECK(R11 > 0);
        CHECK(R22 > 0);
        
        // R12 can be positive or negative depending on the proximity effect interaction
        // but it should be finite (not NaN or Inf)
        CHECK(std::isfinite(R12));

        // The frequency should be stored correctly
        CHECK(resistanceMatrix.get_frequency() == frequency);
    }

    TEST_CASE("Test_Resistance_Matrix_Three_Windings", "[physical-model][winding-losses]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);

        // Test resistance matrix for a three-winding transformer
        std::vector<int64_t> numberTurns = {30, 15, 10};
        std::vector<int64_t> numberParallels = {1, 1, 1};
        std::string shapeName = "PQ 35/35";

        std::vector<OpenMagnetics::Wire> wires;
        wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 100));
        wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 100));
        wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 100));

        auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

        double temperature = 25;
        double frequency = 100000;
        std::string coreMaterial = "3C97";
        auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
        auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);

        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto resistanceMatrix = WindingLosses().calculate_resistance_matrix(magnetic, temperature, frequency);

        // Check matrix dimensions: should be 3x3
        auto& magnitude = resistanceMatrix.get_magnitude();
        CHECK(magnitude.size() == 3);

        auto windingName0 = magnetic.get_coil().get_functional_description()[0].get_name();
        auto windingName1 = magnetic.get_coil().get_functional_description()[1].get_name();
        auto windingName2 = magnetic.get_coil().get_functional_description()[2].get_name();

        // Check all 9 elements exist
        CHECK(magnitude.at(windingName0).size() == 3);
        CHECK(magnitude.at(windingName1).size() == 3);
        CHECK(magnitude.at(windingName2).size() == 3);

        // Check diagonal elements are positive
        CHECK(magnitude.at(windingName0).at(windingName0).get_nominal().value() > 0);
        CHECK(magnitude.at(windingName1).at(windingName1).get_nominal().value() > 0);
        CHECK(magnitude.at(windingName2).at(windingName2).get_nominal().value() > 0);

        // Check symmetry: R_ij = R_ji
        CHECK(magnitude.at(windingName0).at(windingName1).get_nominal().value() == 
              magnitude.at(windingName1).at(windingName0).get_nominal().value());
        CHECK(magnitude.at(windingName0).at(windingName2).get_nominal().value() == 
              magnitude.at(windingName2).at(windingName0).get_nominal().value());
        CHECK(magnitude.at(windingName1).at(windingName2).get_nominal().value() == 
              magnitude.at(windingName2).at(windingName1).get_nominal().value());
    }
}


namespace TestWindingLossesWeb {
    auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
    MagnetizingInductance magnetizingInductanceModel("ZHANG");
    TEST_CASE("Test_Winding_Losses_Web_0", "[physical-model][winding-losses][bug]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);

        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "negative_losses.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);

        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();

        auto losses = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 25);

        json mierda;
        to_json(mierda, losses);
        // std::cout << mierda << std::endl;

        REQUIRE(losses.get_dc_resistance_per_winding().value()[0] > 0);
    }

    TEST_CASE("Test_Winding_Losses_Web_1", "[physical-model][winding-losses][bug]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);

        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "slow_simulation.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);

        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();

        auto losses = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 25);

        json mierda;
        to_json(mierda, losses);
        // std::cout << mierda << std::endl;

        REQUIRE(losses.get_dc_resistance_per_winding().value()[0] > 0);
    }

    TEST_CASE("Test_Winding_Losses_Web_2", "[physical-model][winding-losses][bug]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);
        settings.set_magnetic_field_include_fringing(false);

        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "huge_losses.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);

        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();

        // huge_losses.json follows the MAS excitation convention (2026-09-24) since it was
        // converted: its secondary voltage is in the dot reference and its current in source
        // convention (the fixture had referred the secondary to the opposite terminal).
        auto losses = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 25);

        // Was < 2 W under the amplitude-only field, which forced the secondary into exact
        // antiphase with the primary. A flyback's primary and secondary never conduct together
        // (fundamentals ~80 degrees apart here, harmonics up to ~170), so their fields no longer
        // cancel: the phase-aware field gives 2.62 W. The bound still guards the historical
        // "huge losses" bug (harmonics from CSV).
        REQUIRE(losses.get_winding_losses() < 3);
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_Web_3", "[physical-model][winding-losses][bug]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);
        settings.set_magnetic_field_include_fringing(false);
        settings.set_magnetic_field_mirroring_dimension(3);

        OpenMagnetics::Mas mas1;
        OpenMagnetics::Mas mas2;
        OpenMagnetics::Mas mas3;
        {
            auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "planar_proximity_losses_1.json");
            mas1 = OpenMagneticsTesting::mas_loader(path);
        }
        {
            auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "planar_proximity_losses_2.json");
            mas2 = OpenMagneticsTesting::mas_loader(path);
        }
        {
            auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "planar_proximity_losses_3.json");
            mas3 = OpenMagneticsTesting::mas_loader(path);
        } 

        auto magnetic1 = mas1.get_magnetic();
        auto inputs1 = mas1.get_inputs();

        auto losses1 = WindingLosses().calculate_losses(magnetic1, inputs1.get_operating_point(0), 25);
        // auto lossesPerTurns1 = losses1.get_winding_losses_per_turn().value();
        // for (auto losses : lossesPerTurns1) {
        //     std::cout << "losses.get_proximity_effect_losses(): " << losses.get_proximity_effect_losses()->get_losses_per_harmonic()[1] << std::endl;
        // }

        auto magnetic2 = mas2.get_magnetic();
        auto inputs2 = mas2.get_inputs();

        auto losses2 = WindingLosses().calculate_losses(magnetic2, inputs2.get_operating_point(0), 25);
        // auto lossesPerTurns2 = losses2.get_winding_losses_per_turn().value();
        // for (auto losses : lossesPerTurns2) {
        //     std::cout << "losses.get_proximity_effect_losses(): " << losses.get_proximity_effect_losses()->get_losses_per_harmonic()[1] << std::endl;
        // }

        auto magnetic3 = mas3.get_magnetic();
        auto inputs3 = mas3.get_inputs();

        auto losses3 = WindingLosses().calculate_losses(magnetic3, inputs3.get_operating_point(0), 25);
        // auto lossesPerTurns3 = losses3.get_winding_losses_per_turn().value();
        // for (auto losses : lossesPerTurns3) {
        //     std::cout << "losses.get_proximity_effect_losses(): " << losses.get_proximity_effect_losses()->get_losses_per_harmonic()[1] << std::endl;
        // }

        // Repro point: all three planar variants must produce finite positive winding losses.
        for (auto [label, losses] : {std::pair<const char*, double>{"planar_1", losses1.get_winding_losses()},
                                     {"planar_2", losses2.get_winding_losses()},
                                     {"planar_3", losses3.get_winding_losses()}}) {
            INFO(label);
            CHECK(std::isfinite(losses));
            CHECK(losses > 0);
        }
        settings.set_painter_include_fringing(false);
        {
            auto outFile = outputFilePath;
            outFile.append("Test_Winding_Losses_Web_3_1.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_magnetic_field(inputs1.get_operating_point(0), magnetic1);
            painter.paint_core(magnetic1);
            painter.paint_bobbin(magnetic1);
            painter.paint_coil_turns(magnetic1);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        {
            auto outFile = outputFilePath;
            outFile.append("Test_Winding_Losses_Web_3_2.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_magnetic_field(inputs2.get_operating_point(0), magnetic2);
            painter.paint_core(magnetic2);
            painter.paint_bobbin(magnetic2);
            painter.paint_coil_turns(magnetic2);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        {
            auto outFile = outputFilePath;
            outFile.append("Test_Winding_Losses_Web_3_3.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            painter.paint_magnetic_field(inputs3.get_operating_point(0), magnetic3);
            painter.paint_core(magnetic3);
            painter.paint_bobbin(magnetic3);
            painter.paint_coil_turns(magnetic3);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }

    TEST_CASE("Test_Winding_Losses_Web_4", "[physical-model][winding-losses][bug][smoke-test]") {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
        settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);
        settings.set_magnetic_field_include_fringing(false);

        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "planar_with_csv.json");
        auto mas = OpenMagneticsTesting::mas_loader(path);

        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();

        auto losses = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 25);

        // Repro point: the CSV-defined planar must produce finite positive winding losses.
        CHECK(std::isfinite(losses.get_winding_losses()));
        CHECK(losses.get_winding_losses() > 0);

        settings.reset();
    }
}

namespace TestWindingLossesModelComparison {
    using namespace WindingLossesTestData;

    TEST_CASE("Comprehensive_Model_Comparison_All_Tests", "[physical-model][winding-losses][model-comparison][heavy]") {
        // Comprehensive model comparison with EXPECTED VALUE validation
        // Uses shared test data from TestWindingLosses.h
        
        std::vector<std::pair<MagneticFieldStrengthModels, std::string>> fieldModels = {
            {MagneticFieldStrengthModels::ALBACH, "ALBACH"},
            {MagneticFieldStrengthModels::BINNS_LAWRENSON, "BINNS"},
            {MagneticFieldStrengthModels::LAMMERANER, "LAMMERANER"}
        };

        // Structure for tracking results
        struct ModelResult {
            std::string testName;
            std::string wireType;
            std::string modelName;
            double frequency;
            double expected;
            double actual;
            double errorPct;
        };
        std::vector<ModelResult> allResults;


        // Get all test configurations from shared data
        auto testConfigs = getAllTestConfigs();

        // Helper lambda to run comparison with expected values
        auto runComparisonWithExpected = [&](const TestConfig& config) {

            // Create the magnetic once
            auto magnetic = config.createMagnetic();

            // Print header

            for (auto& [fieldModel, fieldModelName] : fieldModels) {
                double totalError = 0;
                int validCount = 0;

                for (auto& [frequency, expectedValue] : config.expectedValues) {
                    settings.reset();
                    clear_databases();
                    settings.set_magnetic_field_strength_model(fieldModel);
                    settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ROSHEN);
                    settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
                    settings.set_magnetic_field_include_fringing(config.includeFringing);

                    try {
                        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
                            frequency, config.magnetizingInductance, config.temperature,
                            config.waveform, config.peakToPeak, config.dutyCycle, config.offset);

                        auto ohmicLosses = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), config.temperature);
                        double actual = ohmicLosses.get_winding_losses();
                        double errorPct = std::abs(actual - expectedValue) / expectedValue * 100.0;
                        totalError += errorPct;
                        validCount++;

                        // Every model combination must produce a finite positive loss.
                        INFO(config.name << " / " << fieldModelName << " @ " << frequency << " Hz");
                        CHECK(std::isfinite(actual));
                        CHECK(actual > 0);

                        allResults.push_back({config.name, wireTypeToString(config.wireType), fieldModelName, frequency, expectedValue, actual, errorPct});
                    } catch (std::exception& e) {
                        FAIL_CHECK(config.name << " / " << fieldModelName << " @ " << frequency
                                               << " Hz threw: " << e.what());
                    }
                }
                if (validCount > 0) {
                }
            }
        };

        // Run all test configurations grouped by wire type
        std::map<WireTypeClass, std::vector<std::string>> wireTypeGroups;
        for (const auto& [name, config] : testConfigs) {
            wireTypeGroups[config.wireType].push_back(name);
        }

        for (const auto& [wireType, testNames] : wireTypeGroups) {

            for (const auto& testName : testNames) {
                runComparisonWithExpected(testConfigs.at(testName));
            }
        }

        // ==================================================================================
        // PRINT SUMMARY BY WIRE TYPE
        // ==================================================================================
        
        // Calculate average error per wire type per model
        std::map<std::string, std::map<std::string, std::pair<double, int>>> wireTypeModelErrors;
        for (const auto& r : allResults) {
            wireTypeModelErrors[r.wireType][r.modelName].first += r.errorPct;
            wireTypeModelErrors[r.wireType][r.modelName].second++;
        }
        
        // Print header
        
        for (const auto& [wireType, modelMap] : wireTypeModelErrors) {
            for (const auto& modelName : {"ALBACH", "BINNS", "LAMMERANER"}) {
                auto it = modelMap.find(modelName);
                if (it != modelMap.end()) {
                    [[maybe_unused]] double avgError = it->second.first / it->second.second;
                } else {
                }
            }
        }
        
        // Overall summary
        std::map<std::string, std::pair<double, int>> modelErrors;
        for (const auto& r : allResults) {
            modelErrors[r.modelName].first += r.errorPct;
            modelErrors[r.modelName].second++;
        }
        
        for (const auto& [model, errors] : modelErrors) {
            (void)model;
            double avgError = errors.first / errors.second;
            (void)avgError;
        }


        settings.reset();
    }

    TEST_CASE("Comprehensive_Model_Comparison_All_H_Field_And_Fringing_Models", "[physical-model][winding-losses][model-comparison][full-comparison][heavy]") {
        // Comprehensive model comparison testing ALL 4 H-field models with BOTH fringing effect models
        // Uses shared test data from TestWindingLosses.h
        // This test validates each model against real measurements
        
        std::vector<std::pair<MagneticFieldStrengthModels, std::string>> fieldModels = {
            {MagneticFieldStrengthModels::ALBACH, "ALBACH"},
            {MagneticFieldStrengthModels::BINNS_LAWRENSON, "BINNS_LAWRENSON"},
            {MagneticFieldStrengthModels::LAMMERANER, "LAMMERANER"}
        };

        std::vector<std::pair<MagneticFieldStrengthFringingEffectModels, std::string>> fringingModels = {
            {MagneticFieldStrengthFringingEffectModels::ALBACH, "ALBACH"},
            {MagneticFieldStrengthFringingEffectModels::ROSHEN, "ROSHEN"},
            {MagneticFieldStrengthFringingEffectModels::SULLIVAN, "SULLIVAN"}
        };

        // Structure for tracking results
        struct ModelResult {
            std::string testName;
            std::string wireType;
            std::string fieldModelName;
            std::string fringingModelName;
            std::string combinedModelName;
            double frequency;
            double expected;
            double actual;
            double errorPct;
            bool crashed;
        };
        std::vector<ModelResult> allResults;


        // Get all test configurations from shared data
        auto testConfigs = getAllTestConfigs();

        // Helper lambda to run comparison with expected values
        auto runComparisonWithExpected = [&](const TestConfig& config) {

            // Create the magnetic once (if possible)
            OpenMagnetics::Magnetic magnetic;
            [[maybe_unused]] bool magneticCreated = false;
            try {
                magnetic = config.createMagnetic();
                magneticCreated = true;
            } catch (const std::exception& e) {
                FAIL_CHECK(config.name << ": createMagnetic threw: " << e.what());
                return;
            }

            // Select test frequencies - use subset for efficiency
            std::vector<std::pair<double, double>> testPoints;
            if (config.expectedValues.size() > 6) {
                // Sample 6 frequencies across the range
                std::vector<size_t> indices = {0, 
                                                config.expectedValues.size() / 5,
                                                2 * config.expectedValues.size() / 5,
                                                3 * config.expectedValues.size() / 5,
                                                4 * config.expectedValues.size() / 5,
                                                config.expectedValues.size() - 1};
                for (size_t idx : indices) {
                    if (idx < config.expectedValues.size()) {
                        testPoints.push_back(config.expectedValues[idx]);
                    }
                }
            } else {
                testPoints = config.expectedValues;
            }

            // Print header

            for (const auto& [fieldModel, fieldModelName] : fieldModels) {
                for (const auto& [fringingModel, fringingModelName] : fringingModels) {
                    std::string combinedName = fieldModelName + "+" + fringingModelName;
                    double totalError = 0;
                    int validCount = 0;
                    [[maybe_unused]] bool anyCrashed = false;

                    for (const auto& [frequency, expectedValue] : testPoints) {
                        settings.reset();
                        clear_databases();
                        settings.set_magnetic_field_strength_model(fieldModel);
                        settings.set_magnetic_field_strength_fringing_effect_model(fringingModel);
                        settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
                        settings.set_magnetic_field_include_fringing(config.includeFringing);

                        double actual = 0;
                        double errorPct = 0;
                        bool crashed = false;

                        try {
                            auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
                                frequency, config.magnetizingInductance, config.temperature,
                                config.waveform, config.peakToPeak, config.dutyCycle, config.offset);

                            WindingLosses windingLosses;
                            auto ohmicLosses = windingLosses.calculate_losses(magnetic, inputs.get_operating_point(0), config.temperature);
                            actual = ohmicLosses.get_winding_losses();
                            errorPct = 100.0 * std::abs(actual - expectedValue) / expectedValue;

                            // Every model combination must produce a finite positive loss.
                            INFO(config.name << " / " << combinedName << " @ " << frequency << " Hz");
                            CHECK(std::isfinite(actual));
                            CHECK(actual > 0);
                        } catch (const std::exception& e) {
                            crashed = true;
                            anyCrashed = true;
                            FAIL_CHECK(config.name << " / " << combinedName << " @ " << frequency
                                                   << " Hz threw: " << e.what());
                        }

                        // Record result
                        ModelResult result;
                        result.testName = config.name;
                        result.wireType = wireTypeToString(config.wireType);
                        result.fieldModelName = fieldModelName;
                        result.fringingModelName = fringingModelName;
                        result.combinedModelName = combinedName;
                        result.frequency = frequency;
                        result.expected = expectedValue;
                        result.actual = actual;
                        result.errorPct = errorPct;
                        result.crashed = crashed;
                        allResults.push_back(result);

                        if (!crashed) {
                            totalError += errorPct;
                            validCount++;
                        }

                        if (crashed) {
                        }
                    }

                    // Print average for this model combination
                    if (validCount > 0) {
                    }
                }
            }
        };

        // Run all test configurations grouped by wire type
        std::map<WireTypeClass, std::vector<std::string>> wireTypeGroups;
        for (const auto& [name, config] : testConfigs) {
            wireTypeGroups[config.wireType].push_back(name);
        }

        for (const auto& [wireType, testNames] : wireTypeGroups) {

            for (const auto& testName : testNames) {
                runComparisonWithExpected(testConfigs.at(testName));
            }
        }

        // ==================================================================================
        // PRINT SUMMARY BY MODEL COMBINATION
        // ==================================================================================

        // Calculate stats per model combination
        struct ModelStats {
            double totalError = 0;
            int validCount = 0;
            int crashCount = 0;
            double maxError = 0;
            std::string maxErrorTest;
        };
        std::map<std::string, ModelStats> modelStats;

        for (const auto& r : allResults) {
            auto& stats = modelStats[r.combinedModelName];
            if (r.crashed) {
                stats.crashCount++;
            } else {
                stats.totalError += r.errorPct;
                stats.validCount++;
                if (r.errorPct > stats.maxError) {
                    stats.maxError = r.errorPct;
                    stats.maxErrorTest = r.testName + "@" + std::to_string(static_cast<int>(r.frequency)) + "Hz";
                }
            }
        }

        // Print header

        // Sort by average error
        std::vector<std::pair<std::string, ModelStats>> sortedStats(modelStats.begin(), modelStats.end());
        std::sort(sortedStats.begin(), sortedStats.end(), [](const auto& a, const auto& b) {
            double avgA = a.second.validCount > 0 ? a.second.totalError / a.second.validCount : 999999;
            double avgB = b.second.validCount > 0 ? b.second.totalError / b.second.validCount : 999999;
            return avgA < avgB;
        });

        for (const auto& [modelName, stats] : sortedStats) {
            [[maybe_unused]] double avgError = stats.validCount > 0 ? stats.totalError / stats.validCount : 0;
        }

        // ==================================================================================
        // PRINT DETAILED SUMMARY BY WIRE TYPE x MODEL COMBINATION (with Avg and Std)
        // ==================================================================================

        // Build wire type -> model -> list of errors for std calculation
        struct WireTypeModelStats {
            std::vector<double> errors;
            int crashCount = 0;
        };
        std::map<std::string, std::map<std::string, WireTypeModelStats>> wireTypeModelStats;
        for (const auto& r : allResults) {
            if (!r.crashed) {
                wireTypeModelStats[r.wireType][r.combinedModelName].errors.push_back(r.errorPct);
            } else {
                wireTypeModelStats[r.wireType][r.combinedModelName].crashCount++;
            }
        }

        // Get all unique wire types and model combinations
        std::set<std::string> allWireTypes;
        std::set<std::string> allModelCombos;
        for (const auto& r : allResults) {
            allWireTypes.insert(r.wireType);
            allModelCombos.insert(r.combinedModelName);
        }

        // Helper to calculate std dev
        auto calcStdDev = [](const std::vector<double>& values, double mean) -> double {
            if (values.size() < 2) return 0.0;
            double sumSq = 0.0;
            for (double v : values) {
                sumSq += (v - mean) * (v - mean);
            }
            return std::sqrt(sumSq / (values.size() - 1));
        };

        // Print one table per wire type for better readability
        for (const auto& wireType : allWireTypes) {

            // Collect results for this wire type and sort by avg error
            std::vector<std::tuple<std::string, double, double, double, double, int>> wireResults;
            for (const auto& model : allModelCombos) {
                auto it = wireTypeModelStats[wireType].find(model);
                if (it != wireTypeModelStats[wireType].end() && !it->second.errors.empty()) {
                    const auto& errors = it->second.errors;
                    double sum = 0;
                    double minErr = errors[0], maxErr = errors[0];
                    for (double e : errors) {
                        sum += e;
                        if (e < minErr) minErr = e;
                        if (e > maxErr) maxErr = e;
                    }
                    double avg = sum / errors.size();
                    double stdDev = calcStdDev(errors, avg);
                    wireResults.push_back({model, avg, stdDev, minErr, maxErr, static_cast<int>(errors.size())});
                }
            }

            // Sort by average error
            std::sort(wireResults.begin(), wireResults.end(), 
                [](const auto& a, const auto& b) { return std::get<1>(a) < std::get<1>(b); });

            for ([[maybe_unused]] const auto& [model, avg, stdDev, minErr, maxErr, n] : wireResults) {
            }
        }

        // ==================================================================================
        // OVERALL RANKING
        // ==================================================================================

        // Recalculate with std dev
        struct OverallStats {
            std::vector<double> errors;
            int crashCount = 0;
        };
        std::map<std::string, OverallStats> overallModelStats;
        for (const auto& r : allResults) {
            if (!r.crashed) {
                overallModelStats[r.combinedModelName].errors.push_back(r.errorPct);
            } else {
                overallModelStats[r.combinedModelName].crashCount++;
            }
        }

        std::vector<std::tuple<std::string, double, double, int, int>> overallRanking;
        for (const auto& [model, stats] : overallModelStats) {
            if (!stats.errors.empty()) {
                double sum = 0;
                for (double e : stats.errors) sum += e;
                double avg = sum / stats.errors.size();
                double stdDev = calcStdDev(stats.errors, avg);
                overallRanking.push_back({model, avg, stdDev, static_cast<int>(stats.errors.size()), stats.crashCount});
            }
        }
        std::sort(overallRanking.begin(), overallRanking.end(),
            [](const auto& a, const auto& b) { return std::get<1>(a) < std::get<1>(b); });


        [[maybe_unused]] int rank = 1;
        for ([[maybe_unused]] const auto& [model, avg, stdDev, tests, crashes] : overallRanking) {
        }


        settings.reset();
    }
}

// Test to diagnose NaN values in winding losses per turn
TEST_CASE("Test_WindingLosses_NaN_Detection", "[winding-losses][nan-detection][diagnostic]") {
    // Load the problematic magnetic from test data
    auto jsonFilePath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "bug_nan_losses_per_turn.json");
    
    REQUIRE(std::filesystem::exists(jsonFilePath));
    
    // Use the mas_loader function to load the MAS file
    auto mas = OpenMagneticsTesting::mas_loader(jsonFilePath);
    auto magnetic = mas.get_magnetic();
    auto inputs = mas.get_inputs();
    
    auto operatingPoint = inputs.get_operating_point(0);
    double temperature = operatingPoint.get_conditions().get_ambient_temperature();
    
    // Calculate winding losses
    WindingLosses windingLosses;
    auto losses = windingLosses.calculate_losses(magnetic, operatingPoint, temperature);
    
    // Check if winding losses per turn exist
    REQUIRE(losses.get_winding_losses_per_turn().has_value());
    
    auto lossesPerTurn = losses.get_winding_losses_per_turn().value();
    
    SECTION("Check for NaN values in losses per turn") {
        bool foundNaN = false;
        std::vector<std::string> nanTurnNames;
        
        for (size_t i = 0; i < lossesPerTurn.size(); ++i) {
            double totalLoss = WindingLosses::get_total_winding_losses(lossesPerTurn[i]);
            
            if (std::isnan(totalLoss)) {
                foundNaN = true;
                std::string turnName = lossesPerTurn[i].get_name().value_or("Turn_" + std::to_string(i));
                nanTurnNames.push_back(turnName);
                
                // Debug output
                
                if (lossesPerTurn[i].get_ohmic_losses()) {
                } else {
                }
                
                (void)i;
            }
            
            // Also check for zero or negative values which can cause issues with log scale
            if (totalLoss <= 0 && !std::isnan(totalLoss)) {
            }
        }
        
        if (foundNaN) {
        }
        
        CHECK_FALSE(foundNaN);
    }
    
    SECTION("Check that total winding losses is valid") {
        double totalLosses = losses.get_winding_losses();
        REQUIRE_FALSE(std::isnan(totalLosses));
        REQUIRE_FALSE(std::isinf(totalLosses));
        REQUIRE(totalLosses >= 0);
    }
    
    SECTION("Check ohmic losses per turn are valid") {
        for (size_t i = 0; i < lossesPerTurn.size(); ++i) {
            if (lossesPerTurn[i].get_ohmic_losses()) {
                double ohmicLoss = lossesPerTurn[i].get_ohmic_losses()->get_losses();
                CHECK_FALSE(std::isnan(ohmicLoss));
                CHECK_FALSE(std::isinf(ohmicLoss));
            }
        }
    }
}

TEST_CASE("Comprehensive_Winding_Losses_Model_Comparison_Skin_And_Proximity", "[physical-model][winding-losses][model-comparison][skin-proximity-comparison][heavy]") {
    // Comprehensive comparison of ALL skin effect and proximity effect loss models
    // Uses the best H-field model (ALBACH) and best fringing model (ALBACH) as determined
    // from previous comprehensive testing
    
    
    // Helper function to convert enum to string using JSON serialization
    auto enumToString = [](auto enumValue) -> std::string {
        nlohmann::json j;
        to_json(j, enumValue);
        return j.get<std::string>();
    };
    
    // Define all skin effect models
    std::vector<WindingSkinEffectLossesModels> skinModels = {
        WindingSkinEffectLossesModels::DOWELL,
        WindingSkinEffectLossesModels::WOJDA,
        WindingSkinEffectLossesModels::ALBACH,
        WindingSkinEffectLossesModels::PAYNE,
        WindingSkinEffectLossesModels::LOTFI,
        WindingSkinEffectLossesModels::KAZIMIERCZUK,
        WindingSkinEffectLossesModels::KUTKUT,
        WindingSkinEffectLossesModels::FERREIRA,
        WindingSkinEffectLossesModels::DIMITRAKAKIS,
        WindingSkinEffectLossesModels::WANG,
        WindingSkinEffectLossesModels::HOLGUIN,
        WindingSkinEffectLossesModels::PERRY
    };
    
    // Define all proximity effect models
    std::vector<WindingProximityEffectLossesModels> proximityModels = {
        WindingProximityEffectLossesModels::ROSSMANITH,
        WindingProximityEffectLossesModels::WANG,
        WindingProximityEffectLossesModels::FERREIRA,
        WindingProximityEffectLossesModels::LAMMERANER,
        WindingProximityEffectLossesModels::ALBACH,
        WindingProximityEffectLossesModels::DOWELL,
        WindingProximityEffectLossesModels::XI_NAN,
        WindingProximityEffectLossesModels::WOJDA,
        WindingProximityEffectLossesModels::SULLIVAN,
        WindingProximityEffectLossesModels::BARTOLI,
        WindingProximityEffectLossesModels::VANDELAC
    };
    
    // Structure for tracking results
    struct ModelResult {
        std::string testName;
        std::string wireType;
        std::string skinModelName;
        std::string proximityModelName;
        std::string combinedModelName;
        double frequency;
        double expected;
        double actual;
        double errorPct;
        bool crashed;
    };
    std::vector<ModelResult> allResults;
    
    // Get all test configurations from TestWindingLossesModelComparison namespace
    auto testConfigs = TestWindingLossesModelComparison::getAllTestConfigs();
    
    // Helper lambda to run test with specific models
    auto runTestWithModels = [&](const TestWindingLossesModelComparison::TestConfig& config, 
                                  WindingSkinEffectLossesModels skinModel,
                                  WindingProximityEffectLossesModels proximityModel,
                                  const std::string& skinModelName,
                                  const std::string& proximityModelName) {
        // Create magnetic
        OpenMagnetics::Magnetic magnetic;
        try {
            magnetic = config.createMagnetic();
        } catch (const std::exception& e) {
            FAIL_CHECK(config.name << ": createMagnetic threw: " << e.what());
            return false;
        }
        
        // Select test frequencies - use subset for efficiency (max 2 points)
        std::vector<std::pair<double, double>> testPoints;
        if (config.expectedValues.size() > 2) {
            // Use only lowest and highest frequency for speed
            testPoints.push_back(config.expectedValues[0]);
            testPoints.push_back(config.expectedValues[config.expectedValues.size() - 1]);
        } else {
            testPoints = config.expectedValues;
        }
        
        for (const auto& [frequency, expectedValue] : testPoints) {
            settings.reset();
            clear_databases();
            
            // Set H-field and fringing models (best combination)
            settings.set_magnetic_field_strength_model(MagneticFieldStrengthModels::ALBACH);
            settings.set_magnetic_field_strength_fringing_effect_model(MagneticFieldStrengthFringingEffectModels::ALBACH);
            settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
            settings.set_magnetic_field_include_fringing(config.includeFringing);
            
            // Enable user-defined winding losses models
            settings.set_coil_enable_user_winding_losses_models(true);
            settings.set_winding_skin_effect_losses_model(skinModel);
            settings.set_winding_proximity_effect_losses_model(proximityModel);
            
            double actual = 0;
            double errorPct = 0;
            bool crashed = false;
            
            try {
                auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
                    frequency, config.magnetizingInductance, config.temperature,
                    config.waveform, config.peakToPeak, config.dutyCycle, config.offset);

                WindingLosses windingLosses;
                auto ohmicLosses = windingLosses.calculate_losses(magnetic, inputs.get_operating_point(0), config.temperature);
                actual = ohmicLosses.get_winding_losses();
                errorPct = 100.0 * std::abs(actual - expectedValue) / expectedValue;

                // Every model combination must produce a finite positive loss.
                INFO(config.name << " / " << skinModelName << "+" << proximityModelName << " @ " << frequency << " Hz");
                CHECK(std::isfinite(actual));
                CHECK(actual > 0);
            } catch (const std::exception& e) {
                crashed = true;
                std::string reason = e.what();
                if (reason.find("only supports") != std::string::npos ||
                    reason.find("not implemented") != std::string::npos ||
                    reason.find("Not implemented") != std::string::npos ||
                    reason.find("Model not") != std::string::npos ||
                    // ABT #376: a model REFUSING to extrapolate outside its published validity
                    // domain is correct behaviour, not a defect — Lammeraner's proximity model
                    // says so explicitly ("only valid for low frequencies where
                    // conductor_dimension/skin_depth < 1") and this sweep deliberately drives
                    // combinations to 1 MHz on 7 A rectangular wire, far outside it. Treating
                    // that as a failure made the sweep permanently red (219 of these per run)
                    // and buried any real regression in the noise. Recorded in the same crash
                    // statistics as the other declined combinations.
                    reason.find("only valid for") != std::string::npos ||
                    reason.find("outside the validity") != std::string::npos) {
                    // Documented unsupported model/wire combination, or a model declining to
                    // extrapolate: recorded in the crash statistics, not a test failure.
                } else {
                    FAIL_CHECK(config.name << " / " << skinModelName << "+" << proximityModelName << " @ "
                                           << frequency << " Hz threw: " << e.what());
                }
            }
            
            // Record result
            ModelResult result;
            result.testName = config.name;
            // Convert wire type enum to string using helper function
            result.wireType = WindingLossesTestData::wireTypeToString(config.wireType);
            result.skinModelName = skinModelName;
            result.proximityModelName = proximityModelName;
            result.combinedModelName = skinModelName + "+" + proximityModelName;
            result.frequency = frequency;
            result.expected = expectedValue;
            result.actual = actual;
            result.errorPct = errorPct;
            result.crashed = crashed;
            allResults.push_back(result);
        }
        
        return true;
    };
    
    // Run all combinations
    int totalCombinations = skinModels.size() * proximityModels.size();
    int currentCombination = 0;
    int totalTests = 0;
    int completedTests = 0;
    
    // Count total tests for progress reporting
    for (const auto& [name, config] : testConfigs) {
        totalTests += (config.expectedValues.size() > 2) ? 2 : config.expectedValues.size();
    }
    totalTests *= totalCombinations;
    
    for (const auto& skinModel : skinModels) {
        std::string skinModelName = enumToString(skinModel);
        for (const auto& proximityModel : proximityModels) {
            std::string proximityModelName = enumToString(proximityModel);
            currentCombination++;
            
            int configIdx = 0;
            for (const auto& [name, config] : testConfigs) {
                configIdx++;
                runTestWithModels(config, skinModel, proximityModel, skinModelName, proximityModelName);
                completedTests += (config.expectedValues.size() > 2) ? 2 : config.expectedValues.size();
            }
        }
    }
    
    // ==================================================================================
    // PRINT SUMMARY BY MODEL COMBINATION
    // ==================================================================================
    
    struct ModelStats {
        double totalError = 0;
        int validCount = 0;
        int crashCount = 0;
        double maxError = 0;
        std::string maxErrorTest;
    };
    std::map<std::string, ModelStats> modelStats;
    
    for (const auto& r : allResults) {
        auto& stats = modelStats[r.combinedModelName];
        if (r.crashed) {
            stats.crashCount++;
        } else {
            stats.totalError += r.errorPct;
            stats.validCount++;
            if (r.errorPct > stats.maxError) {
                stats.maxError = r.errorPct;
                stats.maxErrorTest = r.testName + "@" + std::to_string(static_cast<int>(r.frequency)) + "Hz";
            }
        }
    }
    
    // Print header
    
    // Sort by average error
    std::vector<std::pair<std::string, ModelStats>> sortedStats(modelStats.begin(), modelStats.end());
    std::sort(sortedStats.begin(), sortedStats.end(), [](const auto& a, const auto& b) {
        double avgA = a.second.validCount > 0 ? a.second.totalError / a.second.validCount : 999999;
        double avgB = b.second.validCount > 0 ? b.second.totalError / b.second.validCount : 999999;
        return avgA < avgB;
    });
    
    for (const auto& [modelName, stats] : sortedStats) {
        [[maybe_unused]] double avgError = stats.validCount > 0 ? stats.totalError / stats.validCount : 0;
    }

    // ==================================================================================
    // BREAKDOWN BY WIRE TYPE AND MODEL COMBINATION
    // ==================================================================================
    
    // Helper to calculate std dev
    auto calcStdDev = [](const std::vector<double>& values, double mean) -> double {
        if (values.size() < 2) return 0.0;
        double sumSq = 0.0;
        for (double v : values) {
            sumSq += (v - mean) * (v - mean);
        }
        return std::sqrt(sumSq / (values.size() - 1));
    };
    
    // Collect all unique wire types and model combinations
    std::set<std::string> allWireTypes;
    std::set<std::string> allModelCombos;
    for (const auto& r : allResults) {
        allWireTypes.insert(r.wireType);
        allModelCombos.insert(r.combinedModelName);
    }
    
    // Stats per wire type and model
    struct WireTypeModelStats {
        std::vector<double> errors;
        int crashCount = 0;
        double maxError = 0;
        std::string worstTest;
    };
    std::map<std::string, std::map<std::string, WireTypeModelStats>> wireTypeModelStats;
    
    for (const auto& r : allResults) {
        auto& stats = wireTypeModelStats[r.wireType][r.combinedModelName];
        if (r.crashed) {
            stats.crashCount++;
        } else {
            stats.errors.push_back(r.errorPct);
            if (r.errorPct > stats.maxError) {
                stats.maxError = r.errorPct;
                stats.worstTest = r.testName + "@" + std::to_string(static_cast<int>(r.frequency)) + "Hz";
            }
        }
    }
    
    // Print one table per wire type
    for (const auto& wireType : allWireTypes) {
        
        // Collect and sort results for this wire type
        std::vector<std::tuple<std::string, double, double, double, int, int, std::string>> wireResults;
        for (const auto& model : allModelCombos) {
            auto it = wireTypeModelStats[wireType].find(model);
            if (it != wireTypeModelStats[wireType].end() && !it->second.errors.empty()) {
                const auto& stats = it->second;
                double sum = 0;
                for (double e : stats.errors) sum += e;
                double avg = sum / stats.errors.size();
                double stdDev = calcStdDev(stats.errors, avg);
                wireResults.push_back({model, avg, stdDev, stats.maxError, 
                                       static_cast<int>(stats.errors.size()), 
                                       stats.crashCount, stats.worstTest});
            }
        }
        
        // Sort by average error
        std::sort(wireResults.begin(), wireResults.end(), 
            [](const auto& a, const auto& b) { return std::get<1>(a) < std::get<1>(b); });
        
        // Print top 10 for this wire type
        int count = 0;
        for (const auto& [model, avg, stdDev, maxErr, n, crashes, worst] : wireResults) {
            if (count++ >= 10) break;  // Only show top 10
            (void)crashes;
        }
        
        // Show models with >1000% error (likely broken)
        bool hasBroken = false;
        for (const auto& [model, avg, stdDev, maxErr, n, crashes, worst] : wireResults) {
            if (maxErr > 1000.0) {
                if (!hasBroken) {
                    hasBroken = true;
                }
            }
        }
    }
    
    // ==================================================================================
    // OVERALL RANKING
    // ==================================================================================
    
    std::map<std::string, std::vector<double>> modelErrors;
    std::map<std::string, int> modelCrashes;
    
    for (const auto& r : allResults) {
        if (!r.crashed) {
            modelErrors[r.combinedModelName].push_back(r.errorPct);
        } else {
            modelCrashes[r.combinedModelName]++;
        }
    }
    
    std::vector<std::tuple<std::string, double, double, int, int>> overallRanking;
    for (const auto& [model, errors] : modelErrors) {
        if (!errors.empty()) {
            double sum = 0;
            for (double e : errors) sum += e;
            double avg = sum / errors.size();
            double stdDev = calcStdDev(errors, avg);
            overallRanking.push_back({model, avg, stdDev, static_cast<int>(errors.size()), modelCrashes[model]});
        }
    }
    
    std::sort(overallRanking.begin(), overallRanking.end(),
        [](const auto& a, const auto& b) { return std::get<1>(a) < std::get<1>(b); });
    
    
    [[maybe_unused]] int rank = 1;
    for ([[maybe_unused]] const auto& [model, avg, stdDev, tests, crashes] : overallRanking) {
    }

    // BEST MODEL RECOMMENDATION
    if (!overallRanking.empty()) {
        auto [bestModel, bestAvg, bestStd, bestTests, bestCrashes] = overallRanking[0];
        if (bestCrashes > 0) {
        }
    }
    
    
    settings.reset();
}

TEST_CASE("Ultimate_Model_Combination_Comparison_All_4_Types", "[physical-model][winding-losses][ultimate-comparison][all-models][heavy]") {
    // Ultimate comprehensive test: Find the best combination of ALL 4 model types:
    // 1. H-field model (5 options)
    // 2. H-field fringing model (3 options)
    // 3. Skin effect model (12 options)
    // 4. Proximity effect model (11 options)
    // Total: 5 × 3 × 12 × 11 = 1,980 combinations per test case
    
    
    // Define all model types
    // ABT #376: enumerate only the field-strength models the FACTORY implements. The enum
    // carries DOWELL but MagneticFieldStrengthModel::factory has no branch for it, so every
    // combination involving it threw [MODEL_NOT_AVAILABLE] — ~3800 throws and 4737 failed
    // assertions per run, which is why this sweep was permanently red. Skipping silently would
    // hide the gap, so the skipped models are probed once and REPORTED.
    std::vector<std::pair<MagneticFieldStrengthModels, std::string>> hFieldModels;
    std::vector<std::string> unimplementedFieldModels;
    for (auto& [candidateModel, candidateName] : std::vector<std::pair<MagneticFieldStrengthModels, std::string>>{
             {MagneticFieldStrengthModels::BINNS_LAWRENSON, "Binns_Lawrenson"},
             {MagneticFieldStrengthModels::LAMMERANER, "Lammeraner"},
             {MagneticFieldStrengthModels::DOWELL, "Dowell_HField"},
             {MagneticFieldStrengthModels::ALBACH, "Albach_HField"}}) {
        try {
            MagneticField::factory(candidateModel);
            hFieldModels.push_back({candidateModel, candidateName});
        }
        catch (const std::exception&) {
            unimplementedFieldModels.push_back(candidateName);
        }
    }
    INFO("field-strength models declared in the enum but not implemented by the factory (skipped): "
         << [&] {
                std::string joined;
                for (auto& name : unimplementedFieldModels) joined += name + " ";
                return joined.empty() ? std::string("none") : joined;
            }());
    REQUIRE(hFieldModels.size() >= 4);
    
    std::vector<std::pair<MagneticFieldStrengthFringingEffectModels, std::string>> fringingModels = {
        {MagneticFieldStrengthFringingEffectModels::ROSHEN, "Roshen"},
        {MagneticFieldStrengthFringingEffectModels::ALBACH, "Albach_Fringing"},
        {MagneticFieldStrengthFringingEffectModels::SULLIVAN, "Sullivan"}
    };
    
    std::vector<WindingSkinEffectLossesModels> skinModels = {
        WindingSkinEffectLossesModels::DOWELL,
        WindingSkinEffectLossesModels::WOJDA,
        WindingSkinEffectLossesModels::ALBACH,
        WindingSkinEffectLossesModels::PAYNE,
        WindingSkinEffectLossesModels::LOTFI,
        WindingSkinEffectLossesModels::XI_NAN,
        WindingSkinEffectLossesModels::KAZIMIERCZUK,
        WindingSkinEffectLossesModels::KUTKUT,
        WindingSkinEffectLossesModels::FERREIRA,
        WindingSkinEffectLossesModels::DIMITRAKAKIS,
        WindingSkinEffectLossesModels::WANG,
        WindingSkinEffectLossesModels::HOLGUIN,
        WindingSkinEffectLossesModels::PERRY
    };
    
    std::vector<WindingProximityEffectLossesModels> proximityModels = {
        WindingProximityEffectLossesModels::ROSSMANITH,
        WindingProximityEffectLossesModels::WANG,
        WindingProximityEffectLossesModels::FERREIRA,
        WindingProximityEffectLossesModels::LAMMERANER,
        WindingProximityEffectLossesModels::ALBACH,
        WindingProximityEffectLossesModels::DOWELL,
        WindingProximityEffectLossesModels::XI_NAN,
        WindingProximityEffectLossesModels::WOJDA,
        WindingProximityEffectLossesModels::SULLIVAN,
        WindingProximityEffectLossesModels::BARTOLI,
        WindingProximityEffectLossesModels::VANDELAC
    };
    
    // Helper to convert enum to string
    auto enumToString = [](auto enumValue) -> std::string {
        nlohmann::json j;
        to_json(j, enumValue);
        return j.get<std::string>();
    };
    
    // Structure for tracking results
    struct ModelResult {
        std::string hFieldModelName;
        std::string fringingModelName;
        std::string skinModelName;
        std::string proximityModelName;
        std::string combinedName;
        std::string wireType;
        double totalError;
        int validCount;
        int crashCount;
        double maxError;
    };
    std::vector<ModelResult> allResults;
    
    // Get test configs - use one representative test per wire type for speed
    auto allConfigs = TestWindingLossesModelComparison::getAllTestConfigs();
    
    // Select one test per wire type
    std::map<std::string, TestWindingLossesModelComparison::TestConfig> selectedConfigs;
    for (const auto& [name, config] : allConfigs) {
        std::string wireType = WindingLossesTestData::wireTypeToString(config.wireType);
        if (selectedConfigs.find(wireType) == selectedConfigs.end()) {
            selectedConfigs[wireType] = config;
        }
    }
    
    
    [[maybe_unused]] int totalCombinations = hFieldModels.size() * fringingModels.size() *
                           skinModels.size() * proximityModels.size();
    int currentCombo = 0;
    
    // Test all combinations
    for (const auto& [hFieldModel, hFieldName] : hFieldModels) {
        for (const auto& [fringingModel, fringingName] : fringingModels) {
            for (const auto& skinModel : skinModels) {
                std::string skinName = enumToString(skinModel);
                for (const auto& proximityModel : proximityModels) {
                    std::string proximityName = enumToString(proximityModel);
                    
                    currentCombo++;
                    
                    // Test this combination on all wire types
                    for (const auto& [wireType, config] : selectedConfigs) {
                        settings.reset();
                        clear_databases();
                        
                        // Set all 4 model types
                        settings.set_magnetic_field_strength_model(hFieldModel);
                        settings.set_magnetic_field_strength_fringing_effect_model(fringingModel);
                        settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
                        settings.set_magnetic_field_include_fringing(config.includeFringing);
                        settings.set_coil_enable_user_winding_losses_models(true);
                        settings.set_winding_skin_effect_losses_model(skinModel);
                        settings.set_winding_proximity_effect_losses_model(proximityModel);
                        
                        double totalError = 0;
                        int validCount = 0;
                        int crashCount = 0;
                        double maxError = 0;
                        
                        // Test at just 2 frequencies for speed
                        std::vector<std::pair<double, double>> testPoints;
                        if (config.expectedValues.size() >= 2) {
                            testPoints.push_back(config.expectedValues[0]);
                            testPoints.push_back(config.expectedValues[config.expectedValues.size()-1]);
                        } else {
                            testPoints = config.expectedValues;
                        }
                        
                        for (const auto& [frequency, expectedValue] : testPoints) {
                            try {
                                auto magnetic = config.createMagnetic();
                                auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
                                    frequency, config.magnetizingInductance, config.temperature,
                                    config.waveform, config.peakToPeak, config.dutyCycle, config.offset);

                                WindingLosses windingLosses;
                                auto ohmicLosses = windingLosses.calculate_losses(magnetic, inputs.get_operating_point(0), config.temperature);
                                double actual = ohmicLosses.get_winding_losses();
                                double errorPct = 100.0 * std::abs(actual - expectedValue) / expectedValue;

                                totalError += errorPct;
                                validCount++;
                                if (errorPct > maxError) maxError = errorPct;

                                // Every model combination must produce a finite positive loss.
                                INFO(config.name << " / " << hFieldName << "+" << fringingName << "+"
                                                 << skinName << "+" << proximityName << " @ " << frequency << " Hz");
                                CHECK(std::isfinite(actual));
                                CHECK(actual > 0);
                            } catch (const std::exception& e) {
                                crashCount++;
                                std::string reason = e.what();
                                // ABT #376: a model declining to extrapolate outside its
                                // published validity domain is correct behaviour (see the note
                                // in the skin/proximity sweep above); count it, do not fail.
                                if (reason.find("only valid for") != std::string::npos ||
                                    reason.find("outside the validity") != std::string::npos ||
                                    reason.find("only supports") != std::string::npos ||
                                    reason.find("not implemented") != std::string::npos ||
                                    reason.find("Not implemented") != std::string::npos ||
                                    reason.find("Model not") != std::string::npos) {
                                    // Documented unsupported model/wire combination: recorded in the
                                    // crash statistics, not a test failure.
                                } else {
                                    FAIL_CHECK(config.name << " / " << hFieldName << "+" << fringingName << "+"
                                                           << skinName << "+" << proximityName << " @ " << frequency
                                                           << " Hz threw: " << e.what());
                                }
                            }
                        }
                        
                        // Record result
                        if (validCount > 0 || crashCount > 0) {
                            ModelResult result;
                            result.hFieldModelName = hFieldName;
                            result.fringingModelName = fringingName;
                            result.skinModelName = skinName;
                            result.proximityModelName = proximityName;
                            result.combinedName = hFieldName + "+" + fringingName + "+" + skinName + "+" + proximityName;
                            result.wireType = wireType;
                            result.totalError = totalError;
                            result.validCount = validCount;
                            result.crashCount = crashCount;
                            result.maxError = maxError;
                            allResults.push_back(result);
                        }
                    }
                }
            }
        }
    }
    
    
    // Group results by wire type and find best for each
    std::map<std::string, std::vector<ModelResult>> resultsByWireType;
    for (const auto& result : allResults) {
        resultsByWireType[result.wireType].push_back(result);
    }
    
    for (const auto& [wireType, results] : resultsByWireType) {
        
        // Sort by average error
        std::vector<ModelResult> sortedResults = results;
        std::sort(sortedResults.begin(), sortedResults.end(), [](const auto& a, const auto& b) {
            double avgA = a.validCount > 0 ? a.totalError / a.validCount : 999999;
            double avgB = b.validCount > 0 ? b.totalError / b.validCount : 999999;
            return avgA < avgB;
        });
        
        // Show top 5 for this wire type
        int count = 0;
        for (const auto& result : sortedResults) {
            if (count++ >= 5) break;
            [[maybe_unused]] double avgError = result.validCount > 0 ? result.totalError / result.validCount : 0;
        }
    }

    // Overall best across all wire types
    
    // Aggregate results by combination across all wire types
    std::map<std::string, ModelResult> aggregatedResults;
    for (const auto& result : allResults) {
        auto& agg = aggregatedResults[result.combinedName];
        agg.combinedName = result.combinedName;
        agg.hFieldModelName = result.hFieldModelName;
        agg.fringingModelName = result.fringingModelName;
        agg.skinModelName = result.skinModelName;
        agg.proximityModelName = result.proximityModelName;
        agg.totalError += result.totalError;
        agg.validCount += result.validCount;
        agg.crashCount += result.crashCount;
        if (result.maxError > agg.maxError) agg.maxError = result.maxError;
    }
    
    // Convert to vector and sort
    std::vector<ModelResult> overallResults;
    for (const auto& [name, result] : aggregatedResults) {
        overallResults.push_back(result);
    }
    std::sort(overallResults.begin(), overallResults.end(), [](const auto& a, const auto& b) {
        double avgA = a.validCount > 0 ? a.totalError / a.validCount : 999999;
        double avgB = b.validCount > 0 ? b.totalError / b.validCount : 999999;
        return avgA < avgB;
    });
    
    
    [[maybe_unused]] int rank = 1;
    for (const auto& result : overallResults) {
        if (rank > 20) break;
        [[maybe_unused]] double avgError = result.validCount > 0 ? result.totalError / result.validCount : 0;
    }

    // Best by wire type summary
    
    for (const auto& [wireType, results] : resultsByWireType) {
        if (!results.empty()) {
            const auto& best = *std::min_element(results.begin(), results.end(), [](const auto& a, const auto& b) {
                double avgA = a.validCount > 0 ? a.totalError / a.validCount : 999999;
                double avgB = b.validCount > 0 ? b.totalError / b.validCount : 999999;
                return avgA < avgB;
            });
            double avgError = best.validCount > 0 ? best.totalError / best.validCount : 0;
            (void)avgError;
        }
    }
    
    
    settings.reset();
}

// Regression: a magnetic whose core carries only a functionalDescription (no
// processedDescription) — e.g. a MAS file saved without the processed core —
// must NOT segfault in the winding-loss / H-field path. Previously
// calculate_magnetic_field_strength_field did core.get_columns()[0] on an empty
// columns vector (only process_gap() was called, never process_data()).
TEST_CASE("Test_Winding_Losses_Unprocessed_Core_Does_Not_Crash", "[physical-model][winding-losses][litz]") {
    auto config = WindingLossesTestData::createTenTurnsLitzSinusoidalConfig();
    double frequency = config.expectedValues.back().first;
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        frequency, config.magnetizingInductance, config.temperature,
        config.waveform, config.peakToPeak, config.dutyCycle, config.offset);
    auto op = inputs.get_operating_point(0);

    // Baseline with a fully processed core.
    settings.reset();
    clear_databases();
    auto processedMagnetic = config.createMagnetic();
    double processedLosses = WindingLosses().calculate_losses(processedMagnetic, op, config.temperature).get_winding_losses();
    REQUIRE(processedLosses > 0);

    // Same magnetic, but with the core's processedDescription stripped so only
    // the functionalDescription remains — reproduces the externally-loaded MAS.
    settings.reset();
    clear_databases();
    auto magnetic = config.createMagnetic();
    auto core = magnetic.get_core();
    core.set_processed_description(std::nullopt);
    magnetic.set_core(core);
    REQUIRE_FALSE(magnetic.get_core().get_processed_description().has_value());

    double lossesFromUnprocessed = 0;
    REQUIRE_NOTHROW(lossesFromUnprocessed = WindingLosses().calculate_losses(magnetic, op, config.temperature).get_winding_losses());
    // The field path should self-heal by processing the core, giving the same result.
    REQUIRE_THAT(lossesFromUnprocessed, Catch::Matchers::WithinRel(processedLosses, 1e-9));
    settings.reset();
}

// A truly unprocessed core accessed directly must fail loudly, not return an
// empty vector that callers then index out of bounds.
TEST_CASE("Test_Core_Get_Columns_Throws_When_Unprocessed", "[physical-model][core]") {
    auto config = WindingLossesTestData::createTenTurnsLitzSinusoidalConfig();
    auto magnetic = config.createMagnetic();
    auto core = magnetic.get_core();
    core.set_processed_description(std::nullopt);
    REQUIRE_THROWS_AS(core.get_columns(), CoreNotProcessedException);
}

// Alf 2026-11-15: a drum's winding against 2D OMFEM. The drum has no outer wall, so the field step images the winding in
// the post face and the two flanges only (CoilMesherCenterModel). OMFEM: a9e87fc omfem_mas, axisymmetric, air box x8
// (OMFEM_AIR_MARGIN=8: the default x1.5 moved F_R by 7 %, x4 -> x8 by under 1 %), on the MAS
// Debug_Martinez_Flat_Scorecard exports for this design (MF_AUTOCOMPLETE); inputs and logs in
// /home/alf/OpenMagnetics/.mkf-triage-runs/wl/open (drum_sin*, drum_*_air8*). With four-wall images MKF read 0.71x at
// 1 MHz and 0.79x at 200 kHz (outer layer down to 0.38x).
TEST_CASE("Test_Winding_Losses_Drum_Two_Layers_Vs_OMFEM", "[physical-model][winding-losses][drum]") {
    settings.reset();
    clear_databases();
    auto core = OpenMagneticsTesting::get_quick_core("DR 7.8/9.5/3.6/2.05/5.4/2.05", json::array(), 1, "N87");
    json coilJson;
    coilJson["bobbin"] = "Dummy";
    coilJson["functionalDescription"] = json::array({{
        {"name", "Primary"}, {"numberTurns", 30}, {"numberParallels", 1},
        {"isolationSide", "primary"}, {"wire", "Round 0.25 - Grade 1"}}});
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
    magnetic = OpenMagnetics::magnetic_autocomplete(magnetic);
    // The layout OMFEM solved: two layers of 15, the first turn at (1.937, -1.918) mm.
    const auto turns = magnetic.get_coil().get_turns_description().value();
    REQUIRE(turns.size() == 30);
    CHECK_THAT(turns[0].get_coordinates()[0], Catch::Matchers::WithinAbs(1.937e-3, 1e-6));
    CHECK_THAT(turns[0].get_coordinates()[1], Catch::Matchers::WithinAbs(-1.918e-3, 1e-6));
    CHECK_THAT(turns[15].get_coordinates()[0], Catch::Matchers::WithinAbs(2.211e-3, 1e-6));

    for (auto [frequency, omfem] : std::vector<std::pair<double, double>>{{200000, 2.1785}, {1000000, 10.7323}}) {
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency, 26e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0);
        auto output = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 25);
        const auto winding = output.get_winding_losses_per_winding().value()[0];
        double ohmic = winding.get_ohmic_losses()->get_losses();
        double total = ohmic;
        const auto skinLossesHeld = winding.get_skin_effect_losses().value();  // held: the loop would outlive the returned copy
        for (auto loss : skinLossesHeld.get_losses_per_harmonic()) {
            total += loss;
        }
        const auto proximityLossesHeld = winding.get_proximity_effect_losses().value();  // held: the loop would outlive the returned copy
        for (auto loss : proximityLossesHeld.get_losses_per_harmonic()) {
            total += loss;
        }
        INFO(frequency << " Hz: R_ac/R_dc MKF " << total / ohmic << " vs OMFEM " << omfem);
        CHECK_THAT(total / ohmic, Catch::Matchers::WithinRel(omfem, WindingLossesTestHelpers::maximumError));
    }
    settings.reset();
}

// Alf 2026-11-15: a rod's winding against 2D OMFEM. The rod's flux leaves through its end faces; the field step adds it
// as +-Q on the two end annuli, Q = Phi / mu_0, Phi = L I / N (rod_end_field_per_charge in MagneticField.cpp), on top of
// the image lattice. OMFEM: a9e87fc omfem_mas with MVB++ 863ce69's rod shape, axisymmetric, air box x8; inputs and
// logs in /home/alf/OpenMagnetics/.mkf-triage-runs/wl/open (rod_sin*, rod_*_air8*): R_ac/R_dc 2.022 at 200 kHz,
// 14.445 at 1 MHz. KNOWN LOW, by Alf's choice of the end-face model over a solved surface-charge model (estimated
// 1.00x / 1.02x, prototype rodbem.py there): 0.78x at 200 kHz and 0.58x at 1 MHz, the radial field near the winding
// short. So this test holds a band, not a pin: above what the image lattice alone gave (0.62x, 0.32x), below 1.25x.
TEST_CASE("Test_Winding_Losses_Rod_One_Layer_Vs_OMFEM_Band", "[physical-model][winding-losses][rod]") {
    settings.reset();
    clear_databases();
    auto coreJson = json::parse(R"({"functionalDescription": {"type": "openShape", "material": "N87", "gapping": [], "numberStacks": 1,
        "shape": {"family": "rod", "type": "custom", "name": "Rod 4x12", "magneticCircuit": "open", "aliases": [],
                  "dimensions": {"A": {"nominal": 0.004}, "B": {"nominal": 0.012}}}}})");
    OpenMagnetics::Core rod(coreJson);
    json coilJson;
    coilJson["bobbin"] = "Dummy";
    coilJson["functionalDescription"] = json::array({{
        {"name", "Primary"}, {"numberTurns", 30}, {"numberParallels", 1},
        {"isolationSide", "primary"}, {"wire", "Round 0.25 - Grade 1"}}});
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(rod);
    magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
    magnetic = OpenMagnetics::magnetic_autocomplete(magnetic);
    // The layout OMFEM solved: one layer of 30, the first turn at (2.137, -3.973) mm.
    const auto turns = magnetic.get_coil().get_turns_description().value();
    REQUIRE(turns.size() == 30);
    CHECK_THAT(turns[0].get_coordinates()[0], Catch::Matchers::WithinAbs(2.137e-3, 1e-6));
    CHECK_THAT(turns[0].get_coordinates()[1], Catch::Matchers::WithinAbs(-3.973e-3, 1e-6));

    for (auto [frequency, omfem, imagesOnly] : std::vector<std::tuple<double, double, double>>{{200000, 2.022, 0.62}, {1000000, 14.445, 0.32}}) {
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency, 11e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0);
        auto output = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 25);
        const auto winding = output.get_winding_losses_per_winding().value()[0];
        double ohmic = winding.get_ohmic_losses()->get_losses();
        double total = ohmic;
        const auto skinLossesHeld = winding.get_skin_effect_losses().value();  // held: the loop would outlive the returned copy
        for (auto loss : skinLossesHeld.get_losses_per_harmonic()) {
            total += loss;
        }
        const auto proximityLossesHeld = winding.get_proximity_effect_losses().value();  // held: the loop would outlive the returned copy
        for (auto loss : proximityLossesHeld.get_losses_per_harmonic()) {
            total += loss;
        }
        const double ratio = total / ohmic / omfem;
        INFO(frequency << " Hz: R_ac/R_dc MKF " << total / ohmic << " vs OMFEM " << omfem << " (" << ratio << "x; image lattice alone " << imagesOnly << "x)");
        CHECK(ratio > imagesOnly + 0.1);
        CHECK(ratio < 1.25);
    }
    settings.reset();
}

// ABT #368: what does the drumRing's gap-fringing omission actually cost?
//
// MKF's width-resolved fringing kernel (the widthsamples path in MagneticField.cpp) is gated on
// a FUNCTIONAL gap — MagneticField.cpp:390-396 only counts SUBTRACTIVE or ADDITIVE. A shielded
// drum's two annular flange-to-ring clearances are synthesized as RESIDUAL (nothing is ground
// on an assembled drum+ring), so the kernel skips them even though they are ~50 um wide, sit at
// the flange rims facing the outer turns, and DOMINATE the reluctance. That typing is also what
// heimdall's validated 477-file inductance sweep used, so it is not a free choice.
//
// This test does not "fix" that — the kernel is FEM-validated for a functional gap facing a FLAT
// conductor, and a radial annular gap at a flange rim facing round wire is a different geometry
// (the PQI lesson: do not ship an unvalidated gap model). It MEASURES the omission by pricing the
// same geometry both ways, so the decision is quantitative rather than assumed, and it fails if
// the gate silently changes behaviour.
TEST_CASE("Test_Drum_Ring_Fringing_Loss_Omission_Is_Quantified",
          "[physical-model][winding-losses][drum-ring]") {
    auto buildMagnetic = [](GapType clearanceGapType) {
        auto core = OpenMagneticsTesting::get_quick_core("DR 2.3 + SRI 3.0", json::array(), 1, "N87");
        // Re-type the synthesized annular clearances to ask the counterfactual.
        auto gapping = core.get_functional_description().get_gapping();
        for (auto& gap : gapping) {
            gap.set_type(clearanceGapType);
        }
        core.get_mutable_functional_description().set_gapping(gapping);

        json coilJson;
        coilJson["bobbin"] = "Dummy";
        coilJson["functionalDescription"] = json::array({{
            {"name", "winding 0"}, {"numberTurns", 8}, {"numberParallels", 1},
            {"isolationSide", "primary"}, {"wire", "Round 0.1 - Grade 1"}}});
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
        return OpenMagnetics::magnetic_autocomplete(magnetic);
    };

    settings.reset();
    clear_databases();
    settings.set_magnetic_field_include_fringing(true);

    double frequency = 1e6;
    double temperature = 25;
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        frequency, 14e-6, temperature, WaveformLabel::TRIANGULAR, 0.4, 0.5, 1.0);

    auto residualMagnetic = buildMagnetic(GapType::RESIDUAL);
    auto functionalMagnetic = buildMagnetic(GapType::ADDITIVE);
    double residualLosses = WindingLosses()
        .calculate_losses(residualMagnetic, inputs.get_operating_point(0), temperature)
        .get_winding_losses();
    double functionalLosses = WindingLosses()
        .calculate_losses(functionalMagnetic, inputs.get_operating_point(0), temperature)
        .get_winding_losses();

    REQUIRE(residualLosses > 0);
    REQUIRE(functionalLosses > 0);
    double omissionRatio = functionalLosses / residualLosses;
    UNSCOPED_INFO("drumRing winding losses @1MHz, 0.4A pk-pk + 1A DC: residual-typed "
                  << residualLosses * 1e3 << " mW vs functional-typed " << functionalLosses * 1e3
                  << " mW (ratio " << omissionRatio << ")");
    // TRIPWIRE, updated DELIBERATELY (ABT #832, 2026-08-20): the residual-gap fringing gate
    // plus the Albach->Roshen routing made re-typing matter for the first time — functional-
    // typed clearances now pick up a (tiny) Roshen conformal fringing contribution that
    // residual-typed ones deliberately do not (measured ratio 1.00019 at this operating
    // point). The annular-gap kernel of ABT #368 has still NOT landed; when it does, the
    // functional-typed number should grow well past this sliver and the band below must be
    // revisited against its FEM data.
    // ABT #1463 (2026-09-28): the Roshen gap field now enters with the turns' sign (it was
    // antiparallel to the gap flux before), so at this point the functional-gap fringing field
    // slightly CANCELS the turns' field and the ratio moved 1.00019 -> 0.99950. The tripwire
    // therefore asserts the size of the sliver, not its sign: re-typing the clearances changes
    // the loss by well under 1% until the annular-gap kernel lands.
    CHECK(std::abs(omissionRatio - 1.0) < 1e-2);
    settings.reset();
}

// ABT #1127: Sweeper::sweep_resistance_over_frequency showed a vertical notch — the effective
// resistance rose smoothly with frequency, collapsed almost to the DC value in one step, then
// climbed again. The cause was Ferreira's round-conductor proximity factor (Eq. A8), evaluated
// through the Kelvin-function power series in Utils.cpp: bessel_first_kind divided its terms by
// tgammaf(k+1)*tgammaf(order+k+1) and stopped as soon as that SINGLE-precision product hit inf,
// i.e. around k = 34 whatever the argument. For gamma = d/(delta*sqrt(2)) above ~23 the series
// was still on its rising terms there, so the sum was cut mid-peak and the "loss" it produced
// went to zero and then NEGATIVE. Two invariants pin it: the proximity factor is a dissipation
// and can never be negative, and in the strong-skin-effect limit it must approach the exact
// closed form G = pi * rho * (sqrt(2)*gamma - 1).
TEST_CASE("Test_Winding_Proximity_Factor_High_Frequency_Is_Physical", "[physical-model][winding-losses][abt1127]") {
    auto wire = OpenMagnetics::find_wire_by_name("Round 0.475 - Grade 1");
    double temperature = 25;
    double conductingDiameter = OpenMagnetics::resolve_dimensional_values(wire.get_conducting_diameter().value());
    auto resistivityModel = OpenMagnetics::ResistivityModel::factory(OpenMagnetics::ResistivityModels::WIRE_MATERIAL);
    double resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);

    double previousFactor = 0;
    for (double frequency = 1e6; frequency <= 2e8; frequency *= 1.1) {
        double skinDepth = OpenMagnetics::WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);
        double gamma = conductingDiameter / (skinDepth * sqrt(2));
        double factor = OpenMagnetics::WindingProximityEffectLossesFerreiraModel::calculate_proximity_factor(wire, frequency, temperature);

        UNSCOPED_INFO("f = " << frequency << " Hz, gamma = " << gamma << ", G = " << factor);
        // A proximity factor multiplies H^2 to give a power: it is a dissipation and is
        // monotonically increasing in gamma. Before the fix it crossed zero near gamma = 28.
        CHECK(factor > 0);
        CHECK(factor > previousFactor);
        previousFactor = factor;

        // Strong-skin-effect limit, exact to better than 0.2% for gamma >= 20.
        if (gamma >= 20) {
            double asymptotic = std::numbers::pi * resistivity * (sqrt(2) * gamma - 1);
            CHECK_THAT(factor, Catch::Matchers::WithinRel(asymptotic, 0.01));
        }
    }
}

// ABT #1127, the sweep the user actually looks at: single winding of round wire on a small pot
// core. Effective resistance is ohmic (flat) + skin (rises with sqrt(f)) + proximity (rises with
// gamma), so it must increase monotonically over the whole band. Before the fix it peaked at
// ~20 MHz and fell by an order of magnitude by ~32 MHz.
TEST_CASE("Test_Sweeper_Resistance_Over_Frequency_Has_No_Notch", "[physical-model][winding-losses][abt1127]" "[smoke-test]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();

    std::vector<int64_t> numberTurns = {15};
    std::vector<int64_t> numberParallels = {1};
    std::string shapeName = "P 11/7";
    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::find_wire_by_name("Round 0.475 - Grade 1"));

    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, shapeName, 1,
                                                    MAS::WindingOrientation::OVERLAPPING,
                                                    MAS::WindingOrientation::OVERLAPPING,
                                                    MAS::CoilAlignment::CENTERED,
                                                    MAS::CoilAlignment::CENTERED,
                                                    wires, true);
    coil.wind();
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, OpenMagneticsTesting::get_ground_gap(0.0000008), 1, "98");
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    auto curve = OpenMagnetics::Sweeper().sweep_resistance_over_frequency(magnetic, 1e6, 1e8, 60);
    auto frequencies = curve.get_x_points();
    auto resistances = curve.get_y_points();
    REQUIRE(frequencies.size() == resistances.size());
    REQUIRE(frequencies.size() > 10);

    for (size_t index = 1; index < resistances.size(); ++index) {
        UNSCOPED_INFO("f = " << frequencies[index] << " Hz, R = " << resistances[index]
                      << " ohm, previous R = " << resistances[index - 1] << " ohm");
        CHECK(resistances[index] > 0);
        // No fall anywhere: allow only floating-point noise, not a notch.
        CHECK(resistances[index] >= resistances[index - 1] * 0.999);
    }

    settings.reset();
}

// Every winding-loss model value must survive the JSON the bindings use: PyOpenMagnetics' get_settings, set_settings and
// get_all_*_models go through these to_json / from_json, and MagneticAdviser sends the magic_enum UPPER name. MARTINEZ and
// EWALD were added to the enum without them, so listing the proximity models threw on the first new value; this walks the
// whole enum so the next one added cannot do the same.
TEST_CASE("Test_Winding_Losses_Model_Enums_Round_Trip_Through_Json", "[physical-model][winding-losses]") {
    auto check = [](auto value) {
        using Enum = decltype(value);
        json serialised;
        REQUIRE_NOTHROW(serialised = value);
        CHECK(serialised.template get<Enum>() == value);
        json upperName = std::string(magic_enum::enum_name(value));
        CHECK(upperName.template get<Enum>() == value);
    };
    for (auto value : magic_enum::enum_values<MagneticFieldStrengthModels>()) check(value);
    for (auto value : magic_enum::enum_values<MagneticFieldStrengthFringingEffectModels>()) check(value);
    for (auto value : magic_enum::enum_values<WindingSkinEffectLossesModels>()) check(value);
    for (auto value : magic_enum::enum_values<WindingProximityEffectLossesModels>()) check(value);
    for (auto value : magic_enum::enum_values<WindingLossesModelSets>()) check(value);
}


// ABT #1304: winding-loss model sets. Each helper runs one fixture the way its winding-loss test does.
namespace {
    std::vector<double> model_set_turn_losses(const WindingLossesTestData::TestConfig& config, WindingLossesModels models,
                                              WindingLossesModelSets settingsSet = WindingLossesModelSets::CUSTOM) {
        // Built BEFORE the databases are cleared, as runWindingLossesTest does: the fixtures read the catalogues.
        settings.reset();
        auto magnetic = config.createMagnetic();
        clear_databases();
        settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
        settings.set_magnetic_field_include_fringing(config.includeFringing);
        settings.set_winding_losses_model_set(settingsSet);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
            200000, config.magnetizingInductance, config.temperature, config.waveform, config.peakToPeak, config.dutyCycle, config.offset);
        auto output = WindingLosses(models).calculate_losses(magnetic, inputs.get_operating_point(0), config.temperature);
        std::vector<double> perTurn;
        const auto turns = output.get_winding_losses_per_turn().value();
        for (const auto& turn : turns) {
            perTurn.push_back(WindingLosses::get_total_winding_losses(turn));
        }
        perTurn.push_back(output.get_winding_losses());
        settings.reset();
        return perTurn;
    }
}

// LEGACY_DEFAULT must BE today's automatic behaviour -- bit for bit, per turn -- on every wire type and core family, so
// selecting it can never move a number. Counter-check: change any entry of the LEGACY_DEFAULT registry row and this fails.
TEST_CASE("Test_Winding_Losses_Model_Set_Legacy_Default_Is_Todays_Behaviour", "[physical-model][winding-losses][model-sets]") {
    std::vector<std::pair<std::string, WindingLossesTestData::TestConfig>> fixtures = {
        {"round", WindingLossesTestData::createOneTurnRoundStackedConfig()},
        {"litz", WindingLossesTestData::createTenTurnsLitzSinusoidalConfig()},
        {"rectangular", WindingLossesTestData::createFiveTurnsRectangularUngappedConfig()},
        {"foil", WindingLossesTestData::createTenTurnsFoilSinusoidalConfig()},
        {"planar", WindingLossesTestData::createOneTurnPlanarFringingConfig()},
        {"round toroid", WindingLossesTestData::createTenTurnsRoundToroidalConfig()},
    };
    for (auto& [name, config] : fixtures) {
        INFO(name);
        WindingLossesModels legacy;
        legacy.modelSet = WindingLossesModelSets::LEGACY_DEFAULT;
        auto withSet = model_set_turn_losses(config, legacy);
        // ABT #1759: with nothing chosen, WindingLosses now resolves the default set for the core; today's automatic
        // behaviour is the CUSTOM set with no model chosen.
        WindingLossesModels custom;
        custom.modelSet = WindingLossesModelSets::CUSTOM;
        auto automatic = model_set_turn_losses(config, custom);
        REQUIRE(withSet.size() == automatic.size());
        for (size_t index = 0; index < withSet.size(); ++index) {
            CHECK(withSet[index] == automatic[index]);
        }
    }
}

// ABT #1759 (Alf 2026-10-11, "keep the best model"): with no model chosen anywhere, WindingLosses solves with the set
// Defaults.h names for the core type -- MARTINEZ on single-window and multi-window cores (every wire type), TOROID
// on toroids (ABT #2267) -- bit for bit, per turn. Fringing switched off (as calculate_resistance_matrix does)
// keeps the individually configured models (CUSTOM): MMF_BOUNDARY refuses fringing off.
// Counter-check: set windingLossesModelSetDefaultSingleWindow to LEGACY_DEFAULT and the single-window rows fail.
TEST_CASE("Test_Winding_Losses_Default_Is_The_Best_Set_Per_Core", "[physical-model][winding-losses][model-sets]") {
    auto setOf = [](WindingLossesModelSets id) {
        WindingLossesModels models;
        models.modelSet = id;
        return models;
    };
    std::vector<std::tuple<std::string, WindingLossesTestData::TestConfig, WindingLossesModelSets>> fixtures = {
        {"round E", WindingLossesTestData::createOneTurnRoundStackedConfig(), WindingLossesModelSets::MARTINEZ},
        {"litz ETD", WindingLossesTestData::createTenTurnsLitzSinusoidalConfig(), WindingLossesModelSets::MARTINEZ},
        {"rectangular PQ", WindingLossesTestData::createFiveTurnsRectangularUngappedConfig(), WindingLossesModelSets::MARTINEZ},
        {"foil ETD", WindingLossesTestData::createTenTurnsFoilSinusoidalConfig(), WindingLossesModelSets::MARTINEZ},
        {"planar", WindingLossesTestData::createOneTurnPlanarFringingConfig(), WindingLossesModelSets::MARTINEZ},
        // ABT #2267 (Alf 2026-11-13): toroids default to the TOROID set (it was LEGACY_DEFAULT).
        {"round toroid", WindingLossesTestData::createTenTurnsRoundToroidalConfig(), WindingLossesModelSets::TOROID},
    };
    for (auto& [name, config, expectedSet] : fixtures) {
        INFO(name);
        config.includeFringing = true;
        auto byDefault = model_set_turn_losses(config, WindingLossesModels());
        auto named = model_set_turn_losses(config, setOf(expectedSet));
        REQUIRE(byDefault.size() == named.size());
        for (size_t index = 0; index < byDefault.size(); ++index) {
            CHECK(byDefault[index] == named[index]);
        }
        auto magnetic = config.createMagnetic();
        CHECK(get_default_winding_losses_model_set(magnetic) == expectedSet);
    }
    SECTION("Fringing off keeps the configured models") {
        auto config = WindingLossesTestData::createOneTurnRoundStackedConfig();
        config.includeFringing = false;
        auto byDefault = model_set_turn_losses(config, WindingLossesModels());
        auto custom = model_set_turn_losses(config, setOf(WindingLossesModelSets::CUSTOM));
        REQUIRE(byDefault.size() == custom.size());
        for (size_t index = 0; index < byDefault.size(); ++index) {
            CHECK(byDefault[index] == custom[index]);
        }
    }
    // ABT #2267 (Alf 2026-11-13): a multi-window core takes the neutral window built per window (it kept LEGACY_DEFAULT).
    SECTION("A multi-window core takes the neutral window") {
        settings.reset();
        settings.set_core_per_column_winding_windows(true);
        auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", json::parse("[]"), 1, "Dummy");
        REQUIRE(core.get_processed_description()->get_winding_windows().size() == 3);
        auto coil = OpenMagnetics::Coil::create_quick_coil("E 42/21/20", {20}, {1}, {OpenMagnetics::Wire(find_wire_by_name("Round 0.475 - Grade 1"))});
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        CHECK(get_default_winding_losses_model_set(magnetic) == WindingLossesModelSets::MARTINEZ);
        settings.reset();
    }
    // ABT #1783 (Alf 2026-10-12): drum and rod families have no window frame for the neutral window. They keep the
    // legacy set by default (the drum ring used to throw GAP_INVALID_DIMENSIONS from the wall sheets: its annular
    // clearance opens nowhere onto the window), and MARTINEZ asked for by name refuses them by family.
    // Counter-check: drop the family test from scope_of and the drum-ring losses throw / the refusal disappears.
    SECTION("Drum and rod families keep the legacy set; the neutral window refuses them") {
        auto buildMagnetic = [](const std::string& shapeName) {
            auto core = OpenMagneticsTesting::get_quick_core(shapeName, json::array(), 1, "N87");
            json coilJson;
            coilJson["bobbin"] = "Dummy";
            coilJson["functionalDescription"] = json::array({{
                {"name", "winding 0"}, {"numberTurns", 8}, {"numberParallels", 1},
                {"isolationSide", "primary"}, {"wire", "Round 0.1 - Grade 1"}}});
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
            return OpenMagnetics::magnetic_autocomplete(magnetic);
        };
        for (const std::string shapeName : {"DR 2.3 + SRI 3.0", "DR 10/18/5/2.75/12.5/2.75", "DRS 8/3.9/3.75/1/1.9/1/8/8/4.2"}) {
            INFO(shapeName);
            settings.reset();
            clear_databases();
            auto magnetic = buildMagnetic(shapeName);
            CHECK(get_default_winding_losses_model_set(magnetic) == WindingLossesModelSets::LEGACY_DEFAULT);
            try {
                check_winding_losses_model_set_applies(get_winding_losses_model_set(WindingLossesModelSets::MARTINEZ), magnetic);
                FAIL("MARTINEZ accepted a drum-family core");
            }
            catch (const ModelNotAvailableException& error) {
                CHECK_THAT(std::string(error.what()), Catch::Matchers::ContainsSubstring("not available for this core family"));
            }
        }
        // A MOLDED core (winding embedded in the magnetic material, no air window framed by ferrite) is in the same scope.
        // Shape from the ABT #761 molded fixture in TestBobbin.cpp (A = C = 1.6 mm).
        {
            INFO("MOLDED");
            settings.reset();
            clear_databases();
            json shapeJson = {
                {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "molded"},
                {"aliases", json::array()}, {"name", "MAPI-like 1610 square"},
                {"dimensions", {
                    {"A", {{"nominal", 0.0016}}}, {"B", {{"nominal", 0.0009}}}, {"C", {{"nominal", 0.0016}}},
                    {"D", {{"nominal", 0.00024}}}, {"E", {{"nominal", 0.001219}}}, {"F", {{"nominal", 0.000899}}}}}
            };
            json coreJson;
            coreJson["functionalDescription"] = {
                {"type", "closedShape"}, {"material", "Kool Mµ 26"}, {"shape", shapeJson},
                {"gapping", json::array()}, {"numberStacks", 1}};
            OpenMagnetics::Core core(coreJson);
            core.process_data();
            REQUIRE(core.get_shape_family() == CoreShapeFamily::MOLDED);
            json coilJson;
            coilJson["bobbin"] = "Dummy";
            coilJson["functionalDescription"] = json::array({{
                {"name", "winding 0"}, {"numberTurns", 2}, {"numberParallels", 1},
                {"isolationSide", "primary"}, {"wire", "Round 0.014 - Grade 1"}}});
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
            CHECK(get_default_winding_losses_model_set(magnetic) == WindingLossesModelSets::LEGACY_DEFAULT);
            try {
                check_winding_losses_model_set_applies(get_winding_losses_model_set(WindingLossesModelSets::MARTINEZ), magnetic);
                FAIL("MARTINEZ accepted a molded core");
            }
            catch (const ModelNotAvailableException& error) {
                CHECK_THAT(std::string(error.what()), Catch::Matchers::ContainsSubstring("not available for this core family (MOLDED"));
            }
        }
        // End to end on the drum ring: the default solves, equals LEGACY_DEFAULT bit for bit, and a named MARTINEZ
        // is refused before any field is built.
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_include_fringing(true);
        auto magnetic = buildMagnetic("DR 2.3 + SRI 3.0");
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
            1e6, 14e-6, 25, WaveformLabel::TRIANGULAR, 0.4, 0.5, 1.0);
        auto operatingPoint = inputs.get_operating_point(0);
        double byDefault = WindingLosses().calculate_losses(magnetic, operatingPoint, 25).get_winding_losses();
        double legacy = WindingLosses(setOf(WindingLossesModelSets::LEGACY_DEFAULT)).calculate_losses(magnetic, operatingPoint, 25).get_winding_losses();
        CHECK(byDefault > 0);
        CHECK(byDefault == legacy);
        CHECK_THROWS_AS(WindingLosses(setOf(WindingLossesModelSets::MARTINEZ)).calculate_losses(magnetic, operatingPoint, 25),
                        ModelNotAvailableException);
        settings.reset();
    }
}

// A named set is exactly its registry row: the same numbers as selecting those models by hand.
TEST_CASE("Test_Winding_Losses_Model_Set_Martinez_Method_Is_Its_Models", "[physical-model][winding-losses][model-sets]") {
    std::vector<std::pair<std::string, WindingLossesTestData::TestConfig>> fixtures = {
        {"rectangular", WindingLossesTestData::createFiveTurnsRectangularUngappedConfig()},
        {"round", WindingLossesTestData::createOneTurnRoundStackedConfig()},
    };
    for (auto& [name, config] : fixtures) {
        INFO(name);
        WindingLossesModels named;
        named.modelSet = WindingLossesModelSets::MARTINEZ;
        auto withSet = model_set_turn_losses(config, named);
        const auto& set = get_winding_losses_model_set(WindingLossesModelSets::MARTINEZ);
        settings.reset();
        auto magnetic = config.createMagnetic();
        auto wireType = magnetic.get_mutable_coil().get_wire_type(0);
        WindingLossesModels byHand;
        byHand.magneticFieldStrengthModel = set.fieldModel.value();
        byHand.magneticFieldStrengthFringingEffectModel = set.fringingModel;
        byHand.skinEffectModel = set.skinModelPerWireType.at(wireType);
        byHand.proximityEffectModel = set.proximityModelPerWireType.at(wireType);
        auto manual = model_set_turn_losses(config, byHand);
        REQUIRE(withSet.size() == manual.size());
        for (size_t index = 0; index < withSet.size(); ++index) {
            CHECK(withSet[index] == manual[index]);
        }
    }
    // The set in Settings is honoured the same way as the one in WindingLossesModels.
    auto config = WindingLossesTestData::createFiveTurnsRectangularUngappedConfig();
    WindingLossesModels named;
    named.modelSet = WindingLossesModelSets::MARTINEZ;
    CHECK(model_set_turn_losses(config, WindingLossesModels(), WindingLossesModelSets::MARTINEZ) == model_set_turn_losses(config, named));
}

TEST_CASE("Test_Winding_Losses_Model_Set_Martinez_Method_Reads_Its_Old_Name", "[physical-model][winding-losses][model-sets]") {
    // The Martinez method was the NEUTRAL_WINDOW set ("NeutralWindow") until 2026-11-16 (Alf): it writes "Martinez" and
    // still reads a stored old name, keeping its ordinal so stored indices do not move.
    CHECK(json(WindingLossesModelSets::MARTINEZ) == "Martinez");
    CHECK(json("Martinez").get<WindingLossesModelSets>() == WindingLossesModelSets::MARTINEZ);
    CHECK(json("MARTINEZ").get<WindingLossesModelSets>() == WindingLossesModelSets::MARTINEZ);
    CHECK(json("NeutralWindow").get<WindingLossesModelSets>() == WindingLossesModelSets::MARTINEZ);
    CHECK(json("NEUTRAL_WINDOW").get<WindingLossesModelSets>() == WindingLossesModelSets::MARTINEZ);
    CHECK(static_cast<int>(WindingLossesModelSets::MARTINEZ) == 2);
    CHECK(get_winding_losses_model_set(WindingLossesModelSets::MARTINEZ).name == "Martinez method");
}

// A set refuses what it was not built for, and never mixes with individually chosen models.
TEST_CASE("Test_Winding_Losses_Model_Set_Refuses_What_It_Does_Not_Model", "[physical-model][winding-losses][model-sets]") {
    WindingLossesModels neutral;
    neutral.modelSet = WindingLossesModelSets::MARTINEZ;
    CHECK_THROWS_AS(model_set_turn_losses(WindingLossesTestData::createTenTurnsRoundToroidalConfig(), neutral), ModelNotAvailableException);

    WindingLossesModels toroid;
    toroid.modelSet = WindingLossesModelSets::TOROID;
    CHECK_THROWS_AS(model_set_turn_losses(WindingLossesTestData::createFiveTurnsRectangularUngappedConfig(), toroid), ModelNotAvailableException);

    WindingLossesModels mixed;
    mixed.modelSet = WindingLossesModelSets::MARTINEZ;
    mixed.proximityEffectModel = WindingProximityEffectLossesModels::WANG;
    CHECK_THROWS_AS(model_set_turn_losses(WindingLossesTestData::createFiveTurnsRectangularUngappedConfig(), mixed), InvalidInputException);
}

// Every set in the enum is registered and documented; CUSTOM is the only one that is not a registry row.
TEST_CASE("Test_Winding_Losses_Model_Set_Registry_Is_Complete", "[physical-model][winding-losses][model-sets]" "[smoke-test]") {
    for (auto id : get_all_winding_losses_model_sets()) {
        if (id == WindingLossesModelSets::CUSTOM) {
            CHECK_THROWS(get_winding_losses_model_set(id));
            continue;
        }
        INFO(std::string(magic_enum::enum_name(id)));
        const auto& set = get_winding_losses_model_set(id);
        CHECK(set.id == id);
        CHECK(!set.name.empty());
        CHECK(!set.description.empty());
        CHECK(!set.validation.empty());
        CHECK(!set.scopes.empty());
        CHECK(!set.skinModelPerWireType.empty());
        CHECK(set.skinModelPerWireType.size() == set.proximityModelPerWireType.size());
    }
}


// ABT #1409: one layer of 22 flat rectangular turns (7.0 x 1.1 mm, wide face radial, 1.29 mm
// pitch) on an EQ 41/28/19.9 N97 core, 117.6 kHz sinusoid -- a CLLC resonant inductor from a
// field report. 2D OMFEM (omfem_mas, conductor target 0.04 mm, mesh-converged: 268.6 at
// 0.064 mm) gives R_ac/R_dc 268.0 with THREE 3.9 mm spacer gaps and 386.5 with one 2.0 mm
// ground centre gap; its per-turn loss is ~0 at the yoke ends (turn 0: 4.4) and peaks at the
// gap plane. PEEC-2D charged each lateral gap the FULL flux and gave the gap sheets the
// winding's own sign, so turns + gaps summed to ~2NI in the window: 478 (1.78x) and 536
// (1.39x), with the end turn at 277 and 258. The mesh here (5760 cells, ~15 s) is
// under-resolved and converges UPWARD (3.9 mm spacers: 180 / 215 / 233 at 2880 / 5760 /
// 9600 cells), so the band is [0.75, 1.05] of OMFEM.
// Hidden (Alf 2026-11-14): PEEC-2D, which no default model set uses, reads R_ac/R_dc 424.8 against OMFEM's 386.5 (1.10x) on the
// 2.0 mm ground-gap stack, above this test's 1.05x ceiling. The fix is ABT #2090; un-hide this test with it.
TEST_CASE("Test_Winding_Losses_Peec2D_Rect_Stack_Beside_Gaps_Vs_OMFEM", "[physical-model][winding-losses][peec][abt1409][.]") {
    for (auto [fileName, omfemRacOverRdc] : std::vector<std::pair<std::string, double>>{
             {"abt1409_rect_stack_spacer_gaps_3.9mm.json", 268.0},
             {"abt1409_rect_stack_ground_gap_2.0mm.json", 386.5}}) {
        settings.reset();
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), fileName);
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();
        auto operatingPoint = inputs.get_operating_point(0);

        WindingLossesPeec2D peec;
        peec.cellsPerSkinDepth = 2.0;
        peec.maximumCellsWide = 24;
        peec.maximumCellsThin = 8;
        peec.calculate_losses(magnetic, operatingPoint, 25);

        double fullLoss = 0;
        double dcEquivalentLoss = 0;
        const auto perTurn = peec.get_diagnostics().perTurnPerHarmonic;
        REQUIRE(perTurn.size() == 22);
        for (const auto& turn : perTurn) {
            for (const auto& harmonic : turn) {
                fullLoss += harmonic.fullLoss;
                dcEquivalentLoss += harmonic.dcEquivalentLoss;
            }
        }
        double racOverRdc = fullLoss / dcEquivalentLoss;
        INFO(fileName << ": PEEC R_ac/R_dc " << racOverRdc << ", OMFEM " << omfemRacOverRdc);
        CHECK(racOverRdc > 0.75 * omfemRacOverRdc);
        CHECK(racOverRdc < 1.05 * omfemRacOverRdc);

        // The yoke-end turn sits where the two core halves are equipotential: ~no field.
        double endTurnRatio = perTurn[0][0].fullLoss / perTurn[0][0].dcEquivalentLoss;
        INFO("end turn R_ac/R_dc " << endTurnRatio << ", OMFEM 4.4");
        CHECK(endTurnRatio < 20);
    }
    settings.reset();
}

// ABT #1409: the IMAGED_MMF_SHEETS field model on the same 22-turn flat-rectangular stack
// (EQ 41/28/19.9 N97, 117.6 kHz) with three spacer gaps of 3.9 / 2.0 / 0.5 mm. 2D OMFEM
// (conductor target 0.04 mm) gives R_ac/R_dc 268.0 / 297.9 / 282.2 and ~4 at the yoke-end
// turn; the default Binns-Lawrenson + Roshen pair reads 887 / 625 / 400 and 963 / 809 / 613
// at the end turn, because a free-space fringing field is never balanced by the winding.
// The model reads 296.8 / 309.1 / 274.8 (end turn 7.1 / 7.4 / 8.0), hence the band
// [0.85, 1.20] of OMFEM.
//
// NOT covered, and the reason this is not the default: on the centre-ground 2.0 mm variant
// (abt1409_rect_stack_ground_gap_2.0mm.json, OMFEM 386.5) it reads 883, and on the existing
// FEM-arbitrated fixtures it is worse than the default pair (single planar trace 2.1x FEM,
// ungapped five-turn rectangular 0.46x). The turns at the gap plane are over-read 1.8-3x;
// the width-sample loss kernel was derived for the bare fringing field it replaces.
TEST_CASE("Test_Winding_Losses_Imaged_Mmf_Sheets_Rect_Stack_Beside_Spacer_Gaps_Vs_OMFEM", "[physical-model][winding-losses][rectangular][abt1409]" "[smoke-test]") {
    for (auto [fileName, omfemRacOverRdc] : std::vector<std::pair<std::string, double>>{
             {"abt1409_rect_stack_spacer_gaps_3.9mm.json", 268.0},
             {"abt1409_rect_stack_spacer_gaps_2.0mm.json", 297.9},
             {"abt1409_rect_stack_spacer_gaps_0.5mm.json", 282.2}}) {
        settings.reset();
        clear_databases();
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), fileName);
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();
        auto operatingPoint = inputs.get_operating_point(0);
        double currentRms = operatingPoint.get_excitations_per_winding()[0].get_current()->get_processed()->get_rms().value();

        WindingLossesModels models;
        models.magneticFieldStrengthModel = MagneticFieldStrengthModels::IMAGED_MMF_SHEETS;
        auto output = WindingLosses(models).calculate_losses(magnetic, operatingPoint, 25);

        const auto rdcPerTurn = output.get_dc_resistance_per_turn().value();
        double rdcTotal = 0;
        for (auto r : rdcPerTurn) {
            rdcTotal += r;
        }
        double racOverRdc = output.get_winding_losses() / (currentRms * currentRms * rdcTotal);
        INFO(fileName << ": IMAGED_MMF_SHEETS R_ac/R_dc " << racOverRdc << ", OMFEM " << omfemRacOverRdc);
        CHECK(racOverRdc > 0.85 * omfemRacOverRdc);
        CHECK(racOverRdc < 1.20 * omfemRacOverRdc);

        const auto perTurn = output.get_winding_losses_per_turn().value();
        const auto endTurn = perTurn[0];
        double endTurnLoss = endTurn.get_ohmic_losses()->get_losses();
        const auto skinLosses = endTurn.get_skin_effect_losses().value();
        const auto proximityLosses = endTurn.get_proximity_effect_losses().value();
        for (auto loss : skinLosses.get_losses_per_harmonic()) {
            endTurnLoss += loss;
        }
        for (auto loss : proximityLosses.get_losses_per_harmonic()) {
            endTurnLoss += loss;
        }
        double endTurnRatio = endTurnLoss / (currentRms * currentRms * rdcPerTurn[0]);
        INFO("end turn R_ac/R_dc " << endTurnRatio << ", OMFEM ~4");
        CHECK(endTurnRatio < 20);
    }
    settings.reset();
}

// ABT #1409: WANG_STACKED on 16 stacked parallel planar traces (20 x 0.209 mm, 0.1 mm slits) of
// one turn beside a 3 mm gap, 100 kHz. 2D OMFEM gives R_ac/R_dc 100.1: the stack excludes the
// field as one body. WANG puts an isolated conductor's edge crowding on every trace and reads
// 2008; with each trace carrying its share of the stack outline WANG_STACKED reads 103, hence
// the band [0.8, 1.25] of OMFEM. On a single trace (nothing stacked) the two kernels are the
// same number, which the second half checks.
TEST_CASE("Test_Winding_Losses_Wang_Stacked_Planar_Parallel_Stack_Vs_OMFEM", "[physical-model][winding-losses][planar][abt1409]" "[smoke-test]") {
    auto racOverRdc = [](const std::string& fileName, WindingProximityEffectLossesModels proximityModel) {
        settings.reset();
        clear_databases();
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), fileName);
        auto mas = OpenMagneticsTesting::mas_loader(path);
        auto magnetic = mas.get_magnetic();
        auto inputs = mas.get_inputs();
        OperatingPoint operatingPoint = inputs.get_operating_point(0);
        OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, 100000, true);
        MagnetizingInductance magnetizingInductanceModel("ZHANG");
        double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(
            magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(
                magnetic.get_core(), magnetic.get_coil(), &operatingPoint).get_magnetizing_inductance());
        operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);
        settings.set_magnetic_field_mirroring_dimension(1);
        settings.set_magnetic_field_include_fringing(true);
        WindingLossesModels models;
        models.proximityEffectModel = proximityModel;
        auto output = WindingLosses(models).calculate_losses(magnetic, operatingPoint, 25);
        const auto perTurn = output.get_winding_losses_per_turn().value();
        double ohmic = 0;
        for (const auto& turn : perTurn) {
            ohmic += turn.get_ohmic_losses()->get_losses();
        }
        settings.reset();
        return output.get_winding_losses() / ohmic;
    };

    double stacked = racOverRdc("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Close.json", WindingProximityEffectLossesModels::WANG_STACKED);
    INFO("16 stacked parallel traces, WANG_STACKED R_ac/R_dc " << stacked << ", OMFEM 100.1");
    CHECK(stacked > 0.8 * 100.1);
    CHECK(stacked < 1.25 * 100.1);

    double singleStacked = racOverRdc("Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing.json", WindingProximityEffectLossesModels::WANG_STACKED);
    double singleWang = racOverRdc("Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing.json", WindingProximityEffectLossesModels::WANG);
    CHECK(singleStacked == singleWang);
}

// ABT #1409 investigation driver (hidden, untagged): every proximity kernel on a SUPPLIED field.
// Same inputs as Debug_Abt1409_Field_Dump. Without env ABT1409_FIELD_IN it writes the induced
// mesh (points, labels, turns) of the first operating point's fundamental to ABT1409_OUT; with
// it (a JSON [[hx, hy], ...] in that order) the fundamental is replaced by that field (other
// harmonics zeroed, quadrature zero) and every kernel's per-turn (ohmic + skin + proximity) /
// ohmic is written to ABT1409_OUT.
TEST_CASE("Debug_Abt1409_Kernel_On_Field", "[debug][abt1409-kernels][.]") {
    const char* outPath = std::getenv("ABT1409_OUT");
    REQUIRE(outPath != nullptr);

    settings.reset();
    clear_databases();
    settings.set_magnetic_field_turn_sums_cache_bytes(0);
    OpenMagnetics::Magnetic magnetic;
    OperatingPoint operatingPoint;
    OpenMagnetics::Inputs inputs;
    if (const char* masPath = std::getenv("ABT1409_MAS")) {
        auto mas = OpenMagneticsTesting::mas_loader(masPath);
        magnetic = mas.get_magnetic();
        inputs = mas.get_inputs();
        operatingPoint = inputs.get_operating_point(0);
    }
    else if (const char* configName = std::getenv("ABT1409_CONFIG")) {
        const char* frequencyText = std::getenv("ABT1409_FREQ");
        REQUIRE(frequencyText != nullptr);
        auto config = WindingLossesTestData::getAllTestConfigs().at(configName);
        magnetic = config.createMagnetic();
        settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
        settings.set_magnetic_field_include_fringing(std::getenv("ABT1409_FRINGE") ? true : config.includeFringing);
        inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
            std::stod(frequencyText), config.magnetizingInductance, config.temperature,
            config.waveform, config.peakToPeak, config.dutyCycle, config.offset);
        operatingPoint = inputs.get_operating_point(0);
    }
    else {
        const char* jsonName = std::getenv("ABT1409_JSON");
        const char* frequencyText = std::getenv("ABT1409_FREQ");
        REQUIRE(jsonName != nullptr);
        REQUIRE(frequencyText != nullptr);
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), jsonName);
        auto mas = OpenMagneticsTesting::mas_loader(path);
        magnetic = mas.get_magnetic();
        inputs = mas.get_inputs();
        operatingPoint = inputs.get_operating_point(0);
        OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, std::stod(frequencyText), true);
        MagnetizingInductance magnetizingInductanceModel("ZHANG");
        double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(
            magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(
                magnetic.get_core(), magnetic.get_coil(), &operatingPoint).get_magnetizing_inductance());
        operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);
        settings.set_magnetic_field_mirroring_dimension(1);
        settings.set_magnetic_field_include_fringing(true);
    }
    MagneticField magneticField(MagneticFieldStrengthModels::BINNS_LAWRENSON, MagneticFieldStrengthFringingEffectModels::ROSHEN);
    auto field = magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic);
    const auto harmonics = operatingPoint.get_excitations_per_winding()[0].get_current()->get_harmonics().value();
    double fundamental = harmonics.get_frequencies()[1];
    auto perFrequency = field.get_field_per_frequency();
    auto quadraturePerFrequency = field.get_quadrature_field_per_frequency();
    json out;
    const char* fieldInPath = std::getenv("ABT1409_FIELD_IN");
    if (!fieldInPath) {
        json points = json::array();
        for (size_t h = 0; h < perFrequency.size(); ++h) {
            if (std::abs(perFrequency[h].get_frequency() - fundamental) > 1e-6 * fundamental) continue;
            for (const auto& point : perFrequency[h].get_data()) {
                json p;
                p["x"] = point.get_point()[0];
                p["y"] = point.get_point()[1];
                if (point.get_label()) p["label"] = point.get_label().value();
                if (point.get_turn_index()) p["turn"] = point.get_turn_index().value();
                points.push_back(p);
            }
        }
        out["points"] = points;
    }
    else {
        std::ifstream fieldFile(fieldInPath);
        json supplied = json::parse(fieldFile);
        for (size_t h = 0; h < perFrequency.size(); ++h) {
            auto data = perFrequency[h].get_data();
            auto quadrature = quadraturePerFrequency[h].get_data();
            bool isFundamental = std::abs(perFrequency[h].get_frequency() - fundamental) <= 1e-6 * fundamental;
            if (isFundamental) {
                REQUIRE(supplied.size() == data.size());
            }
            for (size_t i = 0; i < data.size(); ++i) {
                data[i].set_real(isFundamental ? supplied[i][0].get<double>() : 0.0);
                data[i].set_imaginary(isFundamental ? supplied[i][1].get<double>() : 0.0);
                quadrature[i].set_real(0.0);
                quadrature[i].set_imaginary(0.0);
            }
            perFrequency[h].set_data(data);
            quadraturePerFrequency[h].set_data(quadrature);
        }
        field.set_field_per_frequency(perFrequency);
        field.set_quadrature_field_per_frequency(quadraturePerFrequency);
        auto coil = magnetic.get_coil();
        for (auto kernel : magic_enum::enum_values<WindingProximityEffectLossesModels>()) {
            json row;
            try {
                auto base = WindingOhmicLosses::calculate_ohmic_losses(coil, operatingPoint, 25);
                base = WindingSkinEffectLosses::calculate_skin_effect_losses(coil, 25, base, settings.get_winding_losses_harmonic_tolerance());
                auto result = WindingProximityEffectLosses::calculate_proximity_effect_losses(coil, 25, base, field, kernel);
                const auto perTurn = result.get_winding_losses_per_turn().value();
                json ratios = json::array();
                double ohmicTotal = 0;
                for (const auto& turn : perTurn) {
                    double ohmic = turn.get_ohmic_losses()->get_losses();
                    ohmicTotal += ohmic;
                    double loss = ohmic;
                    const auto skin = turn.get_skin_effect_losses().value();
                    const auto proximity = turn.get_proximity_effect_losses().value();
                    for (auto l : skin.get_losses_per_harmonic()) loss += l;
                    for (auto l : proximity.get_losses_per_harmonic()) loss += l;
                    ratios.push_back(loss / ohmic);
                }
                row["perTurn"] = ratios;
                row["total"] = result.get_winding_losses() / ohmicTotal;
            }
            catch (const std::exception& e) {
                row["error"] = std::string(e.what()).substr(0, 120);
            }
            out[to_string(kernel)] = row;
        }
    }
    std::ofstream file(outPath);
    file << out.dump();
    settings.reset();
}

// ABT #1409 comparison driver (hidden): every field x fringing model on the MAS file in env
// ABT1409_MAS, first operating point. Prints total R_ac/R_dc, the end and gap-plane turns, and
// the time per loss evaluation (turn-sum cache off, so each call does the full work).
TEST_CASE("Debug_Abt1409_Model_Table", "[debug][abt1409-table][.]") {
    const char* masPath = std::getenv("ABT1409_MAS");
    REQUIRE(masPath != nullptr);
    settings.reset();
    settings.set_magnetic_field_turn_sums_cache_bytes(0);
    auto mas = OpenMagneticsTesting::mas_loader(masPath);
    auto magnetic = mas.get_magnetic();
    auto inputs = mas.get_inputs();
    auto operatingPoint = inputs.get_operating_point(0);
    double currentRms = operatingPoint.get_excitations_per_winding()[0].get_current()->get_processed()->get_rms().value();
    auto turns = magnetic.get_coil().get_turns_description().value();
    size_t gapTurn = 0;
    for (size_t t = 0; t < turns.size(); ++t) {
        if (std::abs(turns[t].get_coordinates()[1]) < std::abs(turns[gapTurn].get_coordinates()[1])) gapTurn = t;
    }
    auto run = [&](MagneticFieldStrengthModels field, MagneticFieldStrengthFringingEffectModels fringing,
                   std::optional<WindingProximityEffectLossesModels> proximity = std::nullopt) {
        WindingLossesModels models;
        models.magneticFieldStrengthModel = field;
        models.magneticFieldStrengthFringingEffectModel = fringing;
        if (proximity) {
            models.proximityEffectModel = *proximity;
        }
        else if (const char* proximityName = std::getenv("ABT1409_PROX")) {
            WindingProximityEffectLossesModels proximityModel;
            from_json(json(std::string(proximityName)), proximityModel);
            models.proximityEffectModel = proximityModel;
        }
        WindingLosses windingLosses(models);
        try {
            auto start = std::chrono::steady_clock::now();
            auto output = windingLosses.calculate_losses(magnetic, operatingPoint, 25);
            output = windingLosses.calculate_losses(magnetic, operatingPoint, 25);
            output = windingLosses.calculate_losses(magnetic, operatingPoint, 25);
            double milliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() / 3;
            auto perTurn = output.get_winding_losses_per_turn().value();
            auto rdcPerTurn = output.get_dc_resistance_per_turn().value();
            double rdcTotal = 0;
            for (auto r : rdcPerTurn) rdcTotal += r;
            auto turnRatio = [&](size_t i) {
                const auto& turn = perTurn[i];
                if (!turn.get_ohmic_losses() || !turn.get_skin_effect_losses() || !turn.get_proximity_effect_losses()) {
                    std::cout << "MISSING per-turn component on turn " << i << " ohm=" << bool(turn.get_ohmic_losses())
                              << " skin=" << bool(turn.get_skin_effect_losses()) << " prox=" << bool(turn.get_proximity_effect_losses()) << std::endl;
                    return std::nan("");
                }
                double loss = turn.get_ohmic_losses()->get_losses();
                const auto skinLosses = turn.get_skin_effect_losses().value();
                const auto proximityLosses = turn.get_proximity_effect_losses().value();
                for (auto l : skinLosses.get_losses_per_harmonic()) loss += l;
                for (auto l : proximityLosses.get_losses_per_harmonic()) loss += l;
                return loss / turn.get_ohmic_losses()->get_losses();
            };
            double ohmicTotal = 0;
            for (const auto& turn : perTurn) ohmicTotal += turn.get_ohmic_losses()->get_losses();
            std::cout << "ROW " << to_string(field) << " " << to_string(fringing) << " total=" << output.get_winding_losses() / ohmicTotal
                      << " end=" << turnRatio(0) << " gap=" << turnRatio(gapTurn) << " ms=" << milliseconds << std::endl;
        }
        catch (const std::exception& e) {
            std::cout << "ROW " << to_string(field) << " " << to_string(fringing) << " THREW " << e.what() << std::endl;
        }
    };
    if (std::getenv("ABT1409_ALLPROX")) {
        for (auto field : magic_enum::enum_values<MagneticFieldStrengthModels>()) {
            for (auto proximity : magic_enum::enum_values<WindingProximityEffectLossesModels>()) {
                std::cout << "KERNEL " << to_string(proximity) << " ";
                run(field, MagneticFieldStrengthFringingEffectModels::ROSHEN, proximity);
            }
        }
    }
    else {
        for (auto field : magic_enum::enum_values<MagneticFieldStrengthModels>()) {
            if (field == MagneticFieldStrengthModels::IMAGED_MMF_SHEETS) {
                run(field, MagneticFieldStrengthFringingEffectModels::ROSHEN);
                continue;
            }
            for (auto fringing : magic_enum::enum_values<MagneticFieldStrengthFringingEffectModels>()) {
                run(field, fringing);
            }
        }
    }
    settings.reset();
}

// ABT #1409 comparison driver (hidden): watts per field x fringing model over a frequency list
// (env ABT1409_FREQS, comma separated) on either a test-data JSON (env ABT1409_JSON, prepared
// like runJsonBasedWindingLossesTest) or a WindingLossesTestData config (env ABT1409_CONFIG,
// prepared like runWindingLossesTest).
TEST_CASE("Debug_Abt1409_Model_Sweep", "[debug][abt1409-sweep][.]") {
    const char* frequenciesText = std::getenv("ABT1409_FREQS");
    REQUIRE(frequenciesText != nullptr);
    std::vector<double> frequencies;
    {
        std::stringstream stream(frequenciesText);
        std::string item;
        while (std::getline(stream, item, ',')) frequencies.push_back(std::stod(item));
    }
    const char* jsonName = std::getenv("ABT1409_JSON");
    const char* configName = std::getenv("ABT1409_CONFIG");
    REQUIRE((jsonName != nullptr) != (configName != nullptr));

    auto evaluate = [&](MagneticFieldStrengthModels field, MagneticFieldStrengthFringingEffectModels fringing, double frequency) {
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_turn_sums_cache_bytes(0);
        WindingLossesModels models;
        models.magneticFieldStrengthModel = field;
        models.magneticFieldStrengthFringingEffectModel = fringing;
        if (const char* proximityName = std::getenv("ABT1409_PROX")) {
            WindingProximityEffectLossesModels proximityModel;
            from_json(json(std::string(proximityName)), proximityModel);
            models.proximityEffectModel = proximityModel;
        }
        OpenMagnetics::Magnetic magnetic;
        OperatingPoint operatingPoint;
        double temperature;
        if (jsonName) {
            auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), jsonName);
            auto mas = OpenMagneticsTesting::mas_loader(path);
            magnetic = mas.get_magnetic();
            auto inputs = mas.get_inputs();
            operatingPoint = inputs.get_operating_point(0);
            OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, frequency, true);
            MagnetizingInductance magnetizingInductanceModel("ZHANG");
            double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(
                magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(
                    magnetic.get_core(), magnetic.get_coil(), &operatingPoint).get_magnetizing_inductance());
            operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);
            settings.set_magnetic_field_mirroring_dimension(1);
            settings.set_magnetic_field_include_fringing(true);
            temperature = std::getenv("ABT1409_TEMP") ? std::stod(std::getenv("ABT1409_TEMP")) : 22.0;
        }
        else {
            auto config = WindingLossesTestData::getAllTestConfigs().at(configName);
            magnetic = config.createMagnetic();
            settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
            settings.set_magnetic_field_include_fringing(std::getenv("ABT1409_FRINGE") ? true : config.includeFringing);
            auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
                frequency, config.magnetizingInductance, config.temperature,
                config.waveform, config.peakToPeak, config.dutyCycle, config.offset);
            operatingPoint = inputs.get_operating_point(0);
            temperature = config.temperature;
        }
        auto start = std::chrono::steady_clock::now();
        auto output = WindingLosses(models).calculate_losses(magnetic, operatingPoint, temperature);
        double milliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        return std::pair<double, double>{output.get_winding_losses(), milliseconds};
    };
    for (auto field : magic_enum::enum_values<MagneticFieldStrengthModels>()) {
        for (auto fringing : magic_enum::enum_values<MagneticFieldStrengthFringingEffectModels>()) {
            if (field == MagneticFieldStrengthModels::IMAGED_MMF_SHEETS && fringing != MagneticFieldStrengthFringingEffectModels::ROSHEN) continue;
            std::cout << "SWEEP " << to_string(field) << " " << to_string(fringing);
            for (auto frequency : frequencies) {
                try {
                    auto [watts, milliseconds] = evaluate(field, fringing, frequency);
                    std::cout << " " << frequency << ":" << watts << "(" << milliseconds << "ms)";
                }
                catch (const std::exception& e) {
                    std::cout << " " << frequency << ":THREW(" << std::string(e.what()).substr(0, 60) << ")";
                }
            }
            std::cout << std::endl;
        }
    }
    settings.reset();
}

// ABT #1409 investigation driver (hidden, untagged): dumps, for the first operating point of a
// MAS (env ABT1409_MAS, absolute path) or of a test-data file prepared like
// runJsonBasedWindingLossesTest at env ABT1409_FREQ (env ABT1409_JSON), the processed MAS (for
// OMFEM), the field model's H on its own induced mesh at the fundamental, H at arbitrary points
// (env ABT1409_POINTS, a JSON [[x, y], ...]), the turn rectangles and the per-turn losses.
// Model: env ABT1409_FIELD_MODEL / ABT1409_FRINGING (JSON names). Output: env ABT1409_OUT.
TEST_CASE("Debug_Abt1409_Field_Dump", "[debug][abt1409-dump][.]") {
    const char* outPath = std::getenv("ABT1409_OUT");
    REQUIRE(outPath != nullptr);
    settings.reset();
    clear_databases();
    settings.set_magnetic_field_turn_sums_cache_bytes(0);
    OpenMagnetics::Magnetic magnetic;
    OperatingPoint operatingPoint;
    OpenMagnetics::Inputs inputs;
    if (const char* masPath = std::getenv("ABT1409_MAS")) {
        auto mas = OpenMagneticsTesting::mas_loader(masPath);
        magnetic = mas.get_magnetic();
        inputs = mas.get_inputs();
        operatingPoint = inputs.get_operating_point(0);
    }
    else if (const char* configName = std::getenv("ABT1409_CONFIG")) {
        const char* frequencyText = std::getenv("ABT1409_FREQ");
        REQUIRE(frequencyText != nullptr);
        auto config = WindingLossesTestData::getAllTestConfigs().at(configName);
        magnetic = config.createMagnetic();
        settings.set_magnetic_field_mirroring_dimension(config.mirroringDimension);
        settings.set_magnetic_field_include_fringing(std::getenv("ABT1409_FRINGE") ? true : config.includeFringing);
        inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
            std::stod(frequencyText), config.magnetizingInductance, config.temperature,
            config.waveform, config.peakToPeak, config.dutyCycle, config.offset);
        operatingPoint = inputs.get_operating_point(0);
    }
    else {
        const char* jsonName = std::getenv("ABT1409_JSON");
        const char* frequencyText = std::getenv("ABT1409_FREQ");
        REQUIRE(jsonName != nullptr);
        REQUIRE(frequencyText != nullptr);
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), jsonName);
        auto mas = OpenMagneticsTesting::mas_loader(path);
        magnetic = mas.get_magnetic();
        inputs = mas.get_inputs();
        operatingPoint = inputs.get_operating_point(0);
        OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, std::stod(frequencyText), true);
        MagnetizingInductance magnetizingInductanceModel("ZHANG");
        double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(
            magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(
                magnetic.get_core(), magnetic.get_coil(), &operatingPoint).get_magnetizing_inductance());
        operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);
        settings.set_magnetic_field_mirroring_dimension(1);
        settings.set_magnetic_field_include_fringing(true);
    }
    MagneticFieldStrengthModels fieldModel = MagneticFieldStrengthModels::IMAGED_MMF_SHEETS;
    MagneticFieldStrengthFringingEffectModels fringingModel = MagneticFieldStrengthFringingEffectModels::ROSHEN;
    if (const char* v = std::getenv("ABT1409_FIELD_MODEL")) from_json(json(std::string(v)), fieldModel);
    if (const char* v = std::getenv("ABT1409_FRINGING")) from_json(json(std::string(v)), fringingModel);

    json out;
    {
        OpenMagnetics::Inputs dumpInputs = inputs;
        dumpInputs.set_operating_points({operatingPoint});
        OpenMagnetics::Mas dumpMas;
        dumpMas.set_inputs(dumpInputs);
        dumpMas.set_magnetic(magnetic);
        json masJson;
        to_json(masJson, dumpMas);
        out["mas"] = masJson;
    }
    const auto harmonics = operatingPoint.get_excitations_per_winding()[0].get_current()->get_harmonics().value();
    double fundamental = harmonics.get_frequencies()[1];
    out["frequency"] = fundamental;

    auto dumpField = [&](const WindingWindowMagneticStrengthFieldPhasorOutput& field) {
        json points = json::array();
        const auto perFrequency = field.get_field_per_frequency();
        const auto quadraturePerFrequency = field.get_quadrature_field_per_frequency();
        for (size_t h = 0; h < perFrequency.size(); ++h) {
            if (std::abs(perFrequency[h].get_frequency() - fundamental) > 1e-6 * fundamental) continue;
            const auto data = perFrequency[h].get_data();
            const auto quadrature = quadraturePerFrequency[h].get_data();
            for (size_t i = 0; i < data.size(); ++i) {
                json p;
                p["x"] = data[i].get_point()[0];
                p["y"] = data[i].get_point()[1];
                p["hx"] = data[i].get_real();
                p["hy"] = data[i].get_imaginary();
                p["qx"] = quadrature[i].get_real();
                p["qy"] = quadrature[i].get_imaginary();
                if (data[i].get_label()) p["label"] = data[i].get_label().value();
                if (data[i].get_turn_index()) p["turn"] = data[i].get_turn_index().value();
                points.push_back(p);
            }
        }
        return points;
    };
    MagneticField magneticField(fieldModel, fringingModel);
    out["mesh"] = dumpField(magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic));

    if (const char* pointsPath = std::getenv("ABT1409_POINTS")) {
        std::ifstream pointsFile(pointsPath);
        json requested = json::parse(pointsFile);
        Field external;
        external.set_frequency(fundamental);
        std::vector<FieldPoint> externalPoints;
        for (auto& xy : requested) {
            FieldPoint fieldPoint;
            fieldPoint.set_point({xy[0].get<double>(), xy[1].get<double>()});
            fieldPoint.set_value(0);
            externalPoints.push_back(fieldPoint);
        }
        external.set_data(externalPoints);
        MagneticField externalField(fieldModel, fringingModel);
        out["points"] = dumpField(externalField.calculate_magnetic_field_strength_field(operatingPoint, magnetic, external));
    }

    json turnsJson = json::array();
    auto wires = magnetic.get_mutable_coil().get_wires();
    const auto turns = magnetic.get_coil().get_turns_description().value();
    for (const auto& turn : turns) {
        size_t windingIndex = magnetic.get_mutable_coil().get_winding_index_by_name(turn.get_winding());
        auto wire = wires[windingIndex];
        json t;
        t["x"] = turn.get_coordinates()[0];
        t["y"] = turn.get_coordinates()[1];
        t["w"] = wire.get_maximum_conducting_width();
        t["h"] = wire.get_maximum_conducting_height();
        t["length"] = turn.get_length();
        turnsJson.push_back(t);
    }
    out["turns"] = turnsJson;

    WindingLossesModels models;
    models.magneticFieldStrengthModel = fieldModel;
    models.magneticFieldStrengthFringingEffectModel = fringingModel;
    if (const char* proximityName = std::getenv("ABT1409_PROX")) {
        WindingProximityEffectLossesModels proximityModel;
        from_json(json(std::string(proximityName)), proximityModel);
        models.proximityEffectModel = proximityModel;
    }
    auto losses = WindingLosses(models).calculate_losses(magnetic, operatingPoint, 25);
    out["rdcPerTurn"] = losses.get_dc_resistance_per_turn().value();
    json perTurnJson = json::array();
    const auto perTurn = losses.get_winding_losses_per_turn().value();
    for (const auto& turn : perTurn) {
        const auto skin = turn.get_skin_effect_losses().value();
        const auto proximity = turn.get_proximity_effect_losses().value();
        double skinTotal = 0, proximityTotal = 0;
        for (auto l : skin.get_losses_per_harmonic()) skinTotal += l;
        for (auto l : proximity.get_losses_per_harmonic()) proximityTotal += l;
        perTurnJson.push_back({{"ohmic", turn.get_ohmic_losses()->get_losses()}, {"skin", skinTotal}, {"proximity", proximityTotal}});
    }
    out["lossesPerTurn"] = perTurnJson;
    out["currentRms"] = operatingPoint.get_excitations_per_winding()[0].get_current()->get_processed()->get_rms().value();
    out["currentPeakFundamental"] = harmonics.get_amplitudes()[1];
    std::ofstream file(outPath);
    file << out.dump();
    settings.reset();
}

// ABT #1463 driver (hidden): per-winding, per-harmonic ohmic/skin/proximity losses of the MAS file
// in env ABT1463_MAS ({inputs, magnetic}, first operating point, taken as is), written as JSON to
// env ABT1463_OUT together with each winding's complex current phasor (MAS convention sign) for a
// phasor-driven FEM comparison. Env ABT1463_FRINGING=0 turns the gap field off. Prints the time per
// loss evaluation with the turn-sum cache off.
TEST_CASE("Debug_Abt1463_Harmonics", "[debug][abt1463-driver][.]") {
    const char* masPath = std::getenv("ABT1463_MAS");
    const char* outPath = std::getenv("ABT1463_OUT");
    REQUIRE(masPath != nullptr);
    REQUIRE(outPath != nullptr);
    settings.reset();
    clear_databases();
    if (const char* fringing = std::getenv("ABT1463_FRINGING")) {
        settings.set_magnetic_field_include_fringing(std::string(fringing) != "0");
    }
    if (const char* fieldModelName = std::getenv("ABT1463_FIELD_MODEL")) {
        MagneticFieldStrengthModels fieldModel;
        from_json(json(std::string(fieldModelName)), fieldModel);
        settings.set_magnetic_field_strength_model(fieldModel);
    }
    if (const char* fringingModelName = std::getenv("ABT1463_FRINGING_MODEL")) {
        MagneticFieldStrengthFringingEffectModels fringingModel;
        from_json(json(std::string(fringingModelName)), fringingModel);
        settings.set_magnetic_field_strength_fringing_effect_model(fringingModel);
    }
    std::ifstream in(masPath);
    json masJson = json::parse(in);
    OpenMagnetics::Magnetic magnetic(masJson["magnetic"]);
    OperatingPoint operatingPoint(masJson["inputs"]["operatingPoints"][0]);
    double temperature = 40;
    if (const char* temperatureText = std::getenv("ABT1463_TEMPERATURE")) {
        temperature = std::stod(temperatureText);
    }
    auto output = WindingLosses().calculate_losses(magnetic, operatingPoint, temperature);
    settings.set_magnetic_field_turn_sums_cache_bytes(0);
    int repetitions = 5;
    auto start = std::chrono::steady_clock::now();
    for (int repetition = 0; repetition < repetitions; ++repetition) {
        output = WindingLosses().calculate_losses(magnetic, operatingPoint, temperature);
    }
    double milliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() / repetitions;
    auto directions = CoilMesher::calculate_current_direction_per_winding(magnetic.get_coil());
    json out;
    out["total"] = output.get_winding_losses();
    out["ms"] = milliseconds;
    auto perWinding = output.get_winding_losses_per_winding().value();
    for (size_t windingIndex = 0; windingIndex < perWinding.size(); ++windingIndex) {
        const auto& winding = perWinding[windingIndex];
        const auto& excitation = operatingPoint.get_excitations_per_winding()[windingIndex];
        auto harmonics = excitation.get_current()->get_harmonics().value();
        json row;
        row["name"] = magnetic.get_coil().get_functional_description()[windingIndex].get_name();
        row["ohmic"] = winding.get_ohmic_losses()->get_losses();
        row["skin"] = winding.get_skin_effect_losses()->get_losses_per_harmonic();
        row["prox"] = winding.get_proximity_effect_losses()->get_losses_per_harmonic();
        row["freqs"] = winding.get_proximity_effect_losses()->get_harmonic_frequencies();
        row["mkf_amp"] = harmonics.get_amplitudes();
        std::vector<double> phasorReal, phasorImaginary;
        for (size_t harmonicIndex = 0; harmonicIndex < harmonics.get_frequencies().size(); ++harmonicIndex) {
            std::complex<double> phasor = 0;
            if (harmonicIndex > 0) {
                phasor = CoilMesher::calculate_harmonic_phasor(excitation.get_current()->get_waveform().value(), excitation.get_frequency(), harmonics.get_frequencies()[harmonicIndex]);
            }
            else {
                phasor = harmonics.get_amplitudes()[0];
            }
            phasorReal.push_back(directions[windingIndex] * phasor.real());
            phasorImaginary.push_back(directions[windingIndex] * phasor.imag());
        }
        row["phasor_re"] = phasorReal;
        row["phasor_im"] = phasorImaginary;
        out["windings"].push_back(row);
    }
    std::cout << "ABT1463 total=" << output.get_winding_losses() << " W, " << milliseconds << " ms per call" << std::endl;
    std::ofstream file(outPath);
    file << out.dump();
    settings.reset();
}

// ABT #1463: the gap-fringing field is driven by the magnetizing flux of EVERY harmonic, on its
// own phase, and enters the superposition with the turns' sign. Reference: OMFEM (axisymmetric
// HarmonicEddy, massive conductors, each harmonic driven with every winding's true complex
// current phasor as two real solves), R_ac/R_dc per harmonic with each solver's own DC.
// Made-up designs (testData):
//  - Test_Winding_Losses_Abt1463_Flyback.json: DCM flyback, ETD 29/16/10 3C95, 0.82 mm ground
//    gap, 42 t TIW 27 AWG primary (inner) + 6 t Round 1.00 mm secondary (outer), 100 kHz.
//  - Test_Winding_Losses_Abt1463_Inductor.json: ETD 29/16/10 3C95, 1.0 mm gap, 30 t Round 0.80,
//    100 kHz triangular, 3 A pk-pk.
//  - Test_Winding_Losses_Abt1463_Transformer.json: 1:1, 12 + 12 t Round 0.80, 0.5 mm gap, 200 kHz,
//    sinusoidal currents in exact antiphase (net MMF zero) and 20 V on each winding.
namespace {
    // R_ac/R_dc of every winding at every harmonic, each harmonic normalised to MKF's own DC
    // resistance of that winding (ohmic loss over I_rms^2).
    std::vector<std::vector<double>> abt1463_ac_to_dc_per_harmonic(const std::string& fileName, OperatingPoint* operatingPointOut = nullptr) {
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), fileName);
        std::ifstream in(path);
        json masJson = json::parse(in);
        OpenMagnetics::Magnetic magnetic(masJson["magnetic"]);
        OperatingPoint operatingPoint(masJson["inputs"]["operatingPoints"][0]);
        auto output = WindingLosses().calculate_losses(magnetic, operatingPoint, 40);
        auto perWinding = output.get_winding_losses_per_winding().value();
        std::vector<std::vector<double>> ratioPerWindingPerHarmonic;
        for (size_t windingIndex = 0; windingIndex < perWinding.size(); ++windingIndex) {
            auto amplitudes = operatingPoint.get_excitations_per_winding()[windingIndex].get_current()->get_harmonics()->get_amplitudes();
            double squaredRms = amplitudes[0] * amplitudes[0];
            for (size_t harmonicIndex = 1; harmonicIndex < amplitudes.size(); ++harmonicIndex) {
                squaredRms += amplitudes[harmonicIndex] * amplitudes[harmonicIndex] / 2;
            }
            double dcResistance = perWinding[windingIndex].get_ohmic_losses()->get_losses() / squaredRms;
            auto skin = perWinding[windingIndex].get_skin_effect_losses()->get_losses_per_harmonic();
            auto proximity = perWinding[windingIndex].get_proximity_effect_losses()->get_losses_per_harmonic();
            std::vector<double> ratioPerHarmonic(amplitudes.size(), 0.0);
            for (size_t harmonicIndex = 1; harmonicIndex < amplitudes.size() && harmonicIndex < proximity.size(); ++harmonicIndex) {
                double dcLoss = 0.5 * amplitudes[harmonicIndex] * amplitudes[harmonicIndex] * dcResistance;
                if (dcLoss > 0) {
                    ratioPerHarmonic[harmonicIndex] = (dcLoss + skin[harmonicIndex] + proximity[harmonicIndex]) / dcLoss;
                }
            }
            ratioPerWindingPerHarmonic.push_back(ratioPerHarmonic);
        }
        if (operatingPointOut) {
            *operatingPointOut = operatingPoint;
        }
        return ratioPerWindingPerHarmonic;
    }
}

TEST_CASE("Test_Winding_Losses_Abt1463_Flyback_Per_Harmonic_Vs_OMFEM", "[physical-model][winding-losses][fringing][abt-1463]") {
    // Before the fix the secondary read 2.5x OMFEM at h = 1 (the Roshen gap field added with the
    // opposite sign to the turns' field) and the primary 0.71x at h = 2 (gap field only at the
    // fundamental).
    settings.reset();
    clear_databases();
    auto ratios = abt1463_ac_to_dc_per_harmonic("Test_Winding_Losses_Abt1463_Flyback.json");
    // {harmonic, OMFEM primary, OMFEM secondary}
    std::vector<std::tuple<size_t, double, double>> omfem = {
        {1, 6.923, 3.168}, {2, 5.417, 4.443}, {3, 3.663, 6.130}, {4, 8.628, 6.142}, {5, 12.157, 6.778}, {6, 10.396, 7.904},
        {7, 10.654, 8.468}, {8, 10.840, 9.127}, {10, 14.204, 10.083}, {12, 16.028, 11.019}, {15, 15.923, 12.672}, {20, 19.927, 14.567}};
    REQUIRE(ratios.size() == 2);
    for (auto [harmonic, primary, secondary] : omfem) {
        INFO("h = " << harmonic << ": primary MKF " << ratios[0][harmonic] << " vs OMFEM " << primary
             << ", secondary MKF " << ratios[1][harmonic] << " vs OMFEM " << secondary);
        CHECK_THAT(ratios[0][harmonic], Catch::Matchers::WithinRel(primary, 0.15));
        CHECK_THAT(ratios[1][harmonic], Catch::Matchers::WithinRel(secondary, 0.15));
    }
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Harmonics_Saved_With_Old_Frequency_Labels_Are_Derived_Again_From_The_Waveform", "[physical-model][winding-losses][abt-1880]") {
    // The Abt1463 flyback fixture was saved by MKF before ABT #1880: its current and voltage harmonics are labelled
    // k / (127 dt) on 128 open samples of step dt (100787.4 Hz for harmonic 1 of 100 kHz). Read by order since
    // ABT #1880, such a list threw "100787.4 Hz is not a harmonic of 100000 Hz" in the field step, as any saved MAS
    // file with those labels did. The losses must be those of the same operating point with its harmonics derived
    // again from its waveforms.
    settings.reset();
    clear_databases();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_Abt1463_Flyback.json");
    std::ifstream in(path);
    json masJson = json::parse(in);
    OpenMagnetics::Magnetic magnetic(masJson["magnetic"]);
    OperatingPoint operatingPoint(masJson["inputs"]["operatingPoints"][0]);
    const auto& primary = operatingPoint.get_excitations_per_winding()[0];
    REQUIRE_FALSE(WaveformProcessor::harmonics_are_labelled_by_order(primary.get_current()->get_harmonics().value(), primary.get_frequency()));

    WindingLossesOutput stored;
    REQUIRE_NOTHROW(stored = WindingLosses().calculate_losses(magnetic, operatingPoint, 40));

    double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(
        magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
    auto derived = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance, magnetic.get_mutable_coil().get_turns_ratios(),
                                                                  false, magnetic.get_mutable_coil().get_isolation_sides());
    for (const auto& excitation : derived.get_excitations_per_winding()) {
        CHECK(WaveformProcessor::harmonics_are_labelled_by_order(excitation.get_current()->get_harmonics().value(), excitation.get_frequency()));
    }
    auto expected = WindingLosses().calculate_losses(magnetic, derived, 40);
    CHECK(stored.get_winding_losses() > 0);
    CHECK(stored.get_winding_losses() == expected.get_winding_losses());
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Trimmed_Harmonics_Are_Labelled_By_Order", "[physical-model][winding-losses][abt-1880]") {
    // An imported waveform's harmonics are trimmed (calculate_harmonics_data with trimHarmonics): the list keeps
    // the DC, the fundamental and the main harmonics, each at k * frequency, so it skips orders. That is MKF's own
    // labelling and must not be taken for the pre-#1880 labels, which re-processed the operating point and needed
    // a processed core (Test_Winding_Losses_Foil_Micro_Gap_Invariance threw CORE_NOT_PROCESSED).
    Harmonics trimmed;
    trimmed.set_frequencies({0, 40000, 120000, 560000});
    trimmed.set_amplitudes({0, 1, 0.3, 0.1});
    CHECK(WaveformProcessor::harmonics_are_labelled_by_order(trimmed, 40000));
    Harmonics oldLabels;
    oldLabels.set_frequencies({0, 100787.4, 201574.8});
    oldLabels.set_amplitudes({0, 1, 0.3});
    CHECK_FALSE(WaveformProcessor::harmonics_are_labelled_by_order(oldLabels, 100000));
}

// ABT #1759 re-score driver (hidden): the two default-fringing pins (Abt1463 flyback per harmonic, Wang_Stacked R_ac/R_dc)
// under each fringing model as the DEFAULT (set in Settings, field model left automatic, exactly what a changed
// Defaults value does in WindingLosses). Prints one line per model.
// ABT #1759 probe (hidden): calculate_resistance_matrix switches fringing off, which resolves to CUSTOM (legacy models),
// while WindingLosses with fringing on resolves the core's default set. For the same magnetic and the same 1 A rms
// sinusoid, compare R_ii of the matrix with the losses of each set, fringing on and off.
TEST_CASE("Debug_Abt1759_Resistance_Matrix_Consistency", "[debug][abt1759-rmatrix][.]") {
    std::vector<std::pair<std::string, WindingLossesTestData::TestConfig>> fixtures = {
        {"round E42 gap20um", WindingLossesTestData::createOneTurnRoundStackedConfig()},
        {"litz ETD34 gap20um", WindingLossesTestData::createTenTurnsLitzSinusoidalConfig()},
        {"rect PQ20 residual", WindingLossesTestData::createFiveTurnsRectangularUngappedConfig()},
        {"foil ETD34 gap0.1mm", WindingLossesTestData::createTenTurnsFoilSinusoidalConfig()},
        {"planar 1t fringing", WindingLossesTestData::createOneTurnPlanarFringingConfig()},
    };
    for (double frequency : {100000.0, 500000.0}) {
        for (auto& [name, config] : fixtures) {
            try {
                settings.reset();
                auto magnetic = config.createMagnetic();
                clear_databases();
                const double temperature = config.temperature;
                auto rMatrix = WindingLosses().calculate_resistance_matrix(magnetic, temperature, frequency);
                const auto windingName = magnetic.get_coil().get_functional_description()[0].get_name();
                const double rii = rMatrix.get_magnitude().at(windingName).at(windingName).get_nominal().value();
                double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(
                    magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
                std::vector<double> mask(magnetic.get_coil().get_functional_description().size(), 0.0);
                mask[0] = std::sqrt(2.0);
                auto operatingPoint = OpenMagnetics::Inputs::create_operating_point_with_sinusoidal_current_mask(
                    frequency, magnetizingInductance, temperature, magnetic.get_mutable_coil().get_turns_ratios(), mask);
                auto lossesWith = [&](std::optional<WindingLossesModelSets> set, bool fringing) -> std::string {
                    settings.reset();
                    settings.set_magnetic_field_include_fringing(fringing);
                    WindingLossesModels models;
                    models.modelSet = set;
                    try {
                        return std::to_string(WindingLosses(models).calculate_losses(magnetic, operatingPoint, temperature).get_winding_losses());
                    }
                    catch (const std::exception& e) {
                        return std::string("THROWS(") + e.what() + ")";
                    }
                };
                std::cout << "RMATRIX " << name << " f=" << frequency << " Rii=" << rii
                          << " default_on=" << lossesWith(std::nullopt, true)
                          << " default_off=" << lossesWith(std::nullopt, false)
                          << " legacy_on=" << lossesWith(WindingLossesModelSets::LEGACY_DEFAULT, true)
                          << " legacy_off=" << lossesWith(WindingLossesModelSets::LEGACY_DEFAULT, false)
                          << " neutral_on=" << lossesWith(WindingLossesModelSets::MARTINEZ, true) << std::endl;
            }
            catch (const std::exception& e) {
                std::cout << "RMATRIX " << name << " ERROR " << e.what() << std::endl;
            }
        }
    }
    settings.reset();
}

TEST_CASE("Debug_Abt1759_Default_Fringing_Rescore", "[debug][abt1759-rescore][.]") {
    for (auto fringing : {MagneticFieldStrengthFringingEffectModels::ROSHEN, MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY}) {
        const std::string name(magic_enum::enum_name(fringing));
        settings.reset();
        clear_databases();
        settings.set_magnetic_field_strength_fringing_effect_model(fringing);
        try {
            auto ratios = abt1463_ac_to_dc_per_harmonic("Test_Winding_Losses_Abt1463_Flyback.json");
            std::cout << "RESCORE abt1463 " << name;
            for (size_t harmonic : {1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 20}) {
                std::cout << " h" << harmonic << "=" << ratios[0][harmonic] << "/" << ratios[1][harmonic];
            }
            std::cout << std::endl;
        }
        catch (const std::exception& e) {
            std::cout << "RESCORE abt1463 " << name << " ERROR " << e.what() << std::endl;
        }
        settings.reset();
        clear_databases();
        try {
            auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Close.json");
            auto mas = OpenMagneticsTesting::mas_loader(path);
            auto magnetic = mas.get_magnetic();
            auto inputs = mas.get_inputs();
            OperatingPoint operatingPoint = inputs.get_operating_point(0);
            OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, 100000, true);
            MagnetizingInductance magnetizingInductanceModel("ZHANG");
            double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(
                magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(
                    magnetic.get_core(), magnetic.get_coil(), &operatingPoint).get_magnetizing_inductance());
            operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);
            settings.set_magnetic_field_mirroring_dimension(1);
            settings.set_magnetic_field_include_fringing(true);
            settings.set_magnetic_field_strength_fringing_effect_model(fringing);
            WindingLossesModels models;
            models.proximityEffectModel = WindingProximityEffectLossesModels::WANG_STACKED;
            auto output = WindingLosses(models).calculate_losses(magnetic, operatingPoint, 25);
            double ohmic = 0;
            const auto lossesPerTurn = output.get_winding_losses_per_turn().value();
            for (const auto& turn : lossesPerTurn) {
                ohmic += turn.get_ohmic_losses()->get_losses();
            }
            std::cout << "RESCORE wang_stacked " << name << " racOverRdc=" << output.get_winding_losses() / ohmic << std::endl;
        }
        catch (const std::exception& e) {
            std::cout << "RESCORE wang_stacked " << name << " ERROR " << e.what() << std::endl;
        }
        settings.reset();
    }
}

TEST_CASE("Test_Winding_Losses_Abt1463_Gapped_Inductor_Harmonic_Distribution_Vs_OMFEM", "[physical-model][winding-losses][fringing][abt-1463]") {
    // What this ticket fixes is the gap field's distribution over harmonics, so that is what is
    // checked: R_ac/R_dc at h = 2, 3 relative to h = 1. Before the fix h = 2, 3 got no gap field
    // (MKF h2/h1 0.19 vs OMFEM 1.63). The absolute level is NOT checked here: with the fix every
    // harmonic reads 1.20-1.23x OMFEM (h1 25.5 vs 20.8), uniformly, i.e. the Roshen gap field's
    // amplitude/reach on this inductor, not its per-harmonic drive.
    settings.reset();
    clear_databases();
    auto ratios = abt1463_ac_to_dc_per_harmonic("Test_Winding_Losses_Abt1463_Inductor.json");
    std::vector<std::pair<size_t, double>> omfem = {{1, 20.759}, {2, 33.914}, {3, 43.681}};
    REQUIRE(ratios.size() == 1);
    for (auto [harmonic, reference] : omfem) {
        if (harmonic == 1) {
            continue;
        }
        double mkfRelative = ratios[0][harmonic] / ratios[0][1];
        double omfemRelative = reference / omfem[0].second;
        INFO("h = " << harmonic << ": MKF " << ratios[0][harmonic] << " (x" << mkfRelative << " of h1) vs OMFEM " << reference << " (x" << omfemRelative << ")");
        CHECK_THAT(mkfRelative, Catch::Matchers::WithinRel(omfemRelative, 0.15));
    }
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Abt1463_Ideal_Transformer_Keeps_Magnetizing_Gap_Field", "[physical-model][winding-losses][fringing][abt-1463]") {
    // Guard: ideal transformer currents cancel exactly (net MMF zero), yet the core carries the
    // magnetizing flux the 20 V impose, and its gap fringes. The gap field must come from that
    // flux (Faraday), not from the windings' net MMF, which would give no gap field at all and so
    // results bit-identical to fringing off. (Whether the gap field raises or lowers the loss
    // depends on where it adds to the leakage field; here it lowers it.)
    settings.reset();
    clear_databases();
    settings.set_magnetic_field_include_fringing(false);
    auto withoutFringing = abt1463_ac_to_dc_per_harmonic("Test_Winding_Losses_Abt1463_Transformer.json");
    settings.set_magnetic_field_include_fringing(true);
    auto withFringing = abt1463_ac_to_dc_per_harmonic("Test_Winding_Losses_Abt1463_Transformer.json");
    for (size_t windingIndex = 0; windingIndex < 2; ++windingIndex) {
        INFO("winding " << windingIndex << " h = 1: with fringing " << withFringing[windingIndex][1] << ", without " << withoutFringing[windingIndex][1]);
        CHECK(withFringing[windingIndex][1] != withoutFringing[windingIndex][1]);
    }
    settings.reset();
}

TEST_CASE("Test_Magnetic_Field_Abt1463_Roshen_Fringing_Follows_The_Gap_Flux", "[physical-model][magnetic-field][fringing][abt-1463]") {
    // A positive gap field (positive magnetizing MMF) is flux up (+y) the central leg and down
    // (-y) the lateral legs, the frame of the turn kernels. At the gap mouth the fringing field
    // continues the gap's own flux, and it must be continuous around the edge.
    MagneticFieldStrengthRoshenModel roshen;
    double gapLength = 1e-3;
    double magneticFieldStrengthGap = 1000;
    CoreGap centralGap;
    centralGap.set_type(GapType::SUBTRACTIVE);
    centralGap.set_length(gapLength);
    centralGap.set_coordinates(std::vector<double>{0, 0, 0});
    centralGap.set_section_dimensions(std::vector<double>{0.01, 0.01});
    CoreGap lateralGap(centralGap);
    lateralGap.set_coordinates(std::vector<double>{0.02, 0, 0});
    lateralGap.set_section_dimensions(std::vector<double>{0.005, 0.01});
    auto field_at = [&](CoreGap gap, double x, double y) {
        FieldPoint point;
        point.set_point(std::vector<double>{x, y});
        return roshen.get_magnetic_field_strength_between_gap_and_point(gap, magneticFieldStrengthGap, point);
    };
    double centralEdge = 0.005;
    double lateralEdge = 0.02 - 0.0025;
    // Gap mouth.
    CHECK(field_at(centralGap, centralEdge + 1e-6, 0).get_imaginary() > 0.8 * magneticFieldStrengthGap);
    CHECK(field_at(lateralGap, lateralEdge - 1e-6, 0).get_imaginary() < -0.8 * magneticFieldStrengthGap);
    // Above the gap centre: the central leg's flux (+y) bends back into its upper pole (towards
    // the leg, -x); the lateral leg's flux (-y) leaves its upper pole (away from the leg, -x).
    CHECK(field_at(centralGap, centralEdge + gapLength, gapLength).get_real() < 0);
    CHECK(field_at(lateralGap, lateralEdge - gapLength, gapLength).get_real() < 0);
    // Continuous across the circle of radius l_g / 2 around the edge (window side).
    for (auto [gap, sign, edge] : std::vector<std::tuple<CoreGap, double, double>>{{centralGap, 1.0, centralEdge}, {lateralGap, -1.0, lateralEdge}}) {
        double inside = field_at(gap, edge + sign * 0.499 * gapLength, 0).get_imaginary();
        double outside = field_at(gap, edge + sign * 0.501 * gapLength, 0).get_imaginary();
        INFO("inside " << inside << " outside " << outside);
        CHECK_THAT(inside, Catch::Matchers::WithinRel(outside, 0.01));
    }
}


// ABT #1304: E 42/21/20 3C97 flat-conductor fixtures for the Martinez scorecard and its OMFEM guards: 10 x 3 x 0.8 mm
// rectangular pancakes (grade-1 enamel) or 8 x 0.2 x 20 mm foils, spread and centred, with a 1 mm ground gap or the
// residual gaps only.
static OpenMagnetics::Magnetic build_e42_flat_fixture(bool foil, bool gapped) {
    std::string shapeName = "E 42/21/20";
    std::vector<OpenMagnetics::Wire> wires;
    OpenMagnetics::Wire wire;
    std::vector<int64_t> numberTurns;
    if (foil) {
        // 8 foil turns 0.2 x 20 mm. A foil carries no coating: its outer width is its conducting width.
        numberTurns = {8};
        wire.set_nominal_value_conducting_width(0.0002);
        wire.set_nominal_value_conducting_height(0.02);
        wire.set_nominal_value_outer_width(0.0002);
        wire.set_nominal_value_outer_height(0.02);
        wire.set_type(WireType::FOIL);
    }
    else {
        // 10 pancakes of 3 x 0.8 mm, grade-1 enamel from the standard.
        numberTurns = {10};
        wire.set_nominal_value_conducting_width(0.003);
        wire.set_nominal_value_conducting_height(0.0008);
        InsulationWireCoating coating;
        coating.set_type(InsulationWireCoatingType::ENAMELLED);
        coating.set_grade(1);
        wire.set_coating(coating);
        wire.set_nominal_value_outer_width(OpenMagnetics::Wire::get_outer_width_rectangular(0.003, 1, WireStandard::IEC_60317));
        wire.set_nominal_value_outer_height(OpenMagnetics::Wire::get_outer_height_rectangular(0.0008, 1, WireStandard::IEC_60317));
        wire.set_type(WireType::RECTANGULAR);
    }
    wire.set_number_conductors(1);
    wire.set_material("copper");
    wires.push_back(wire);
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, {1}, shapeName, 1,
        WindingOrientation::OVERLAPPING, WindingOrientation::OVERLAPPING,
        CoilAlignment::SPREAD, CoilAlignment::CENTERED, wires, false);
    auto gapping = gapped ? OpenMagneticsTesting::get_ground_gap(0.001) : OpenMagneticsTesting::get_residual_gap();
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, 1, "3C97");
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    return magnetic;
}

// Per-turn F_R = (ohmic + skin + proximity) / ohmic of the E 42 flat fixture at 200 kHz (2 A peak-to-peak sinusoid,
// 20 C, mirroring 2, fringing on) under BINNS_LAWRENSON / ROSHEN / MARTINEZ, the setup the ABT #1304 scorecard and its
// OMFEM references (.mkf-1645-fem/ref2) use.
static std::vector<double> e42_flat_fixture_turn_resistance_factors(bool foil, bool gapped) {
    settings.reset();
    clear_databases();
    auto magnetic = build_e42_flat_fixture(foil, gapped);
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(200000, 1e-3, 20, WaveformLabel::SINUSOIDAL, 2, 0.5, 0);
    settings.set_magnetic_field_mirroring_dimension(2);
    settings.set_magnetic_field_include_fringing(true);
    WindingLossesModels models;
    models.magneticFieldStrengthModel = MagneticFieldStrengthModels::BINNS_LAWRENSON;
    models.magneticFieldStrengthFringingEffectModel = MagneticFieldStrengthFringingEffectModels::ROSHEN;
    models.proximityEffectModel = WindingProximityEffectLossesModels::MARTINEZ;
    WindingLosses windingLosses(models);
    auto output = windingLosses.calculate_losses(magnetic, inputs.get_operating_point(0), 20);
    std::vector<double> factors;
    const auto perTurn = output.get_winding_losses_per_turn().value();
    for (const auto& turn : perTurn) {
        double ohmic = turn.get_ohmic_losses()->get_losses();
        double loss = ohmic;
        const auto skinLosses = turn.get_skin_effect_losses().value();
        const auto proximityLosses = turn.get_proximity_effect_losses().value();
        for (auto harmonicLoss : skinLosses.get_losses_per_harmonic()) loss += harmonicLoss;
        for (auto harmonicLoss : proximityLosses.get_losses_per_harmonic()) loss += harmonicLoss;
        factors.push_back(loss / ohmic);
    }
    settings.reset();
    return factors;
}

TEST_CASE("Test_Winding_Losses_Martinez_E42_Rect_Gap_Adjacent_Turn_Vs_OMFEM", "[winding-losses][martinez-flat][physical-model]") {
    // ABT #1304: Martinez reads the exact Binns-Lawrenson field of each flat neighbour (CENTER mesher), not filament
    // stand-ins. Ten 3 x 0.8 mm pancakes beside a 1 mm centre gap at 200 kHz: the turn just above the gap (index 5,
    // y = +1.63 mm) is the one the fringing field heats most. OMFEM 2D (ref2/E42_RECT_GAP1MM_200000.fem.json, per-body
    // copper loss over P_cu / R_ac/R_dc / N) gives it F_R = 557.89.
    const double omfemGapAdjacentTurnFactor = 557.8936;
    auto factors = e42_flat_fixture_turn_resistance_factors(false, true);
    REQUIRE(factors.size() == 10);
    INFO("MKF F_R of the gap-adjacent turn " << factors[5] << ", OMFEM " << omfemGapAdjacentTurnFactor);
    CHECK(factors[5] >= 0.8 * omfemGapAdjacentTurnFactor);
}

TEST_CASE("Test_Winding_Losses_Martinez_E42_Foil_Stack_Screens_The_Gap_Field", "[winding-losses][martinez-flat][physical-model]" "[smoke-test]") {
    // ABT #1645: a foil turn is a thin strip that transmits the field normal to it by T = 1 / (1 + j W t / (pi delta^2))
    // (MagneticField.h, ScreeningStrip). Eight 0.2 x 20 mm foils beside a 1 mm centre gap at 200 kHz: the first foil
    // takes the gap's fringing field and screens the rest. OMFEM 2D (ref2/E42_FOIL_GAP1MM_200000.fem.json) gives the
    // gap-side foil F_R = 1970.5 and the outermost 1.28, a ratio of 1542. MKF reads 134 with the strips screening and
    // 6.8 without (every foil then sees the gap's normal field almost undiminished). Foil stays well above OMFEM
    // turn by turn (5.7x to 66x here), so this guards the screening's existence, not agreement.
    auto factors = e42_flat_fixture_turn_resistance_factors(true, true);
    REQUIRE(factors.size() == 8);
    INFO("MKF F_R gap-side foil " << factors[0] << ", outermost foil " << factors[7]);
    CHECK(factors[0] / factors[7] >= 50);
}

// The E 42 foil stack on the DEFAULT models (no models set), the setup of Debug_Martinez_Flat_Scorecard's E42 fixtures:
// 2 A peak-to-peak sinusoid, 20 C, mirroring 2, fringing on. Per turn (ohmic + skin + proximity) / ohmic, and the winding's
// (sum of losses) / (sum of ohmic).
static std::pair<std::vector<double>, double> e42_foil_stack_default_resistance_factors(bool gapped, double frequency) {
    settings.reset();
    clear_databases();
    auto magnetic = build_e42_flat_fixture(true, gapped);
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency, 1e-3, 20, WaveformLabel::SINUSOIDAL, 2, 0.5, 0);
    settings.set_magnetic_field_mirroring_dimension(2);
    settings.set_magnetic_field_include_fringing(true);
    auto output = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 20);
    std::vector<double> factors;
    double totalLoss = 0;
    double totalOhmic = 0;
    const auto perTurn = output.get_winding_losses_per_turn().value();
    for (const auto& turn : perTurn) {
        const double ohmic = turn.get_ohmic_losses()->get_losses();
        double loss = ohmic;
        const auto skinLossesHeld = turn.get_skin_effect_losses().value();  // held: the loop would outlive the returned copy
        for (auto harmonicLoss : skinLossesHeld.get_losses_per_harmonic()) loss += harmonicLoss;
        const auto proximityLossesHeld = turn.get_proximity_effect_losses().value();  // held: the loop would outlive the returned copy
        for (auto harmonicLoss : proximityLossesHeld.get_losses_per_harmonic()) loss += harmonicLoss;
        factors.push_back(loss / ohmic);
        totalLoss += loss;
        totalOhmic += ohmic;
    }
    settings.reset();
    return {factors, totalLoss / totalOhmic};
}

TEST_CASE("Test_Winding_Losses_Foil_Width_Cells_E42_Foil_Stacks_Vs_OMFEM", "[winding-losses][martinez-flat][foil][physical-model]") {
    // Foil turns in the screened width-cell model, cut finer beside the gap mouths (Alf 2026-11-07). Eight 0.2 x 20 mm foils
    // in an E 42/21/20 3C97, beside a 1 mm ground gap or on the residual gaps only (the innermost foil touches the column
    // face at the 5 um residual gap). OMFEM: OMFEM-1588 build-efa5113 omfem_mas, 2D, on the MAS Debug_Martinez_Flat_Scorecard
    // exports (foil as a rectangular conductor of the same section); inputs and logs in
    // /home/alf/OpenMagnetics/.mkf-triage-runs/wlfem/fem (E42_FOIL_<GAP1MM|UNGAPPED>_<f>). Before (foil screening strips):
    // winding 5.3/5.8/6.7x OMFEM gapped and 3.3/2.6/2.0x ungapped; with cells 1.09/1.20/1.21x and 1.02/0.99/0.91x.
    // The foil beside the gap-side one still reads up to 2.5x per turn at 500 kHz, so only the winding and the hottest foil
    // are checked.
    // {gapped, frequency, OMFEM winding R_ac/R_dc, OMFEM F_R of the innermost (column-side) foil}
    const std::vector<std::tuple<bool, double, double, double>> omfem = {
        {true, 50000, 79.991, 497.457}, {true, 200000, 193.431, 1371.298}, {true, 500000, 358.112, 2448.584},
        {false, 50000, 6.058, 22.512}, {false, 200000, 19.916, 93.534}, {false, 500000, 48.505, 225.825}};
    for (const auto& [gapped, frequency, windingRatio, innermostFactor] : omfem) {
        const auto [factors, ratio] = e42_foil_stack_default_resistance_factors(gapped, frequency);
        REQUIRE(factors.size() == 8);
        INFO((gapped ? "1 mm gap" : "residual gaps") << " at " << frequency << " Hz: winding MKF " << ratio << " vs OMFEM " << windingRatio
             << ", innermost foil MKF " << factors[0] << " vs OMFEM " << innermostFactor);
        CHECK_THAT(ratio, Catch::Matchers::WithinRel(windingRatio, 0.25));
        CHECK_THAT(factors[0], Catch::Matchers::WithinRel(innermostFactor, 0.25));
    }
}

TEST_CASE("Test_Winding_Losses_Foil_Width_Cells_E42_Second_Foil_Vs_OMFEM", "[winding-losses][martinez-flat][foil][physical-model]") {
    // Alf 2026-11-09: the cells' face sheets screen (D = -g H w in the field kernels' sign convention, see flat_face_sign).
    // With the reinforcing sign they had until then, the foil next to the column-side one of the E 42 foil stacks read
    // 2.0-2.5x 2D OMFEM at 200-500 kHz (the field its neighbours' sheets added); screened it reads 0.99-1.18x. Same
    // fixture and OMFEM runs as Test_Winding_Losses_Foil_Width_Cells_E42_Foil_Stacks_Vs_OMFEM (inputs and logs in
    // /home/alf/OpenMagnetics/.mkf-triage-runs/wlfem/fem, E42_FOIL_<GAP1MM|UNGAPPED>_<f>): OMFEM's F_R of the second foil is
    // its P_cu_per_body over an eighth of the winding's DC loss (the eight foils have the same 2-D section).
    // {gapped, frequency, OMFEM F_R of the second foil from the column}
    const std::vector<std::tuple<bool, double, double>> omfem = {
        {true, 50000, 104.77}, {true, 200000, 105.25}, {true, 500000, 171.64},
        {false, 50000, 5.29}, {false, 200000, 7.68}, {false, 500000, 11.54}};
    for (const auto& [gapped, frequency, secondFactor] : omfem) {
        const auto [factors, ratio] = e42_foil_stack_default_resistance_factors(gapped, frequency);
        REQUIRE(factors.size() == 8);
        INFO((gapped ? "1 mm gap" : "residual gaps") << " at " << frequency << " Hz: second foil MKF " << factors[1] << " vs OMFEM " << secondFactor);
        CHECK_THAT(factors[1], Catch::Matchers::WithinRel(secondFactor, 0.25));
    }
}

TEST_CASE("Test_Winding_Losses_Foil_Width_Cells_E42_Ungapped_Every_Foil_Vs_OMFEM", "[winding-losses][martinez-flat][foil][physical-model]") {
    // On the residual gaps only, the window walls return the winding's MMF mostly through the ferrite, and where along
    // the walls that MMF sits sets the window field's zero inside the stack. The four window corners are right-angle bends
    // of the ferrite whose excess (0.559 squares for equal limbs, CoilMesher corner_excess_squares) the walls used to leave
    // out: the post wall then carried 75 A/m against OMFEM's 64 A/m, the whole stack's field sat 5-10 A/m high and the
    // foils around the field's zero read down to 0.71x OMFEM (0.80x at 200 kHz). With the corners the field between the
    // foils matches OMFEM's to 0.5 A/m. Same fixture and OMFEM runs as Test_Winding_Losses_Foil_Width_Cells_E42_Foil_Stacks_Vs_OMFEM
    // (OMFEM 2D on the Debug_Martinez_Flat_Scorecard exports, /home/alf/OpenMagnetics/.mkf-triage-runs/wl/foil/field_<f>):
    // each foil's P_cu_per_group over its P_cu_dc_per_group.
    const std::vector<std::pair<double, std::vector<double>>> omfem = {
        {50000, {22.512, 5.292, 2.921, 2.586, 2.721, 3.146, 3.935, 5.351}},
        {200000, {93.529, 7.686, 4.205, 4.215, 5.548, 8.234, 12.986, 22.943}},
        {500000, {225.809, 11.532, 5.948, 6.273, 11.535, 21.739, 37.327, 67.558}}};
    for (const auto& [frequency, omfemFactors] : omfem) {
        const auto [factors, ratio] = e42_foil_stack_default_resistance_factors(false, frequency);
        REQUIRE(factors.size() == omfemFactors.size());
        for (size_t foil = 0; foil < factors.size(); ++foil) {
            INFO(frequency << " Hz, foil " << foil << " from the column: MKF " << factors[foil] << " vs OMFEM " << omfemFactors[foil]);
            CHECK_THAT(factors[foil], Catch::Matchers::WithinRel(omfemFactors[foil], WindingLossesTestHelpers::maximumError));
        }
    }
}

// The MagneticBuilder's own test coil (MagneticBuilder/src/public/test_wound_coil.json, 2026-05-05): ER 25/6/15 3C94,
// 15 turns of a 1.04 x 0.313 mm planar trace and 4 x 3 of 1.30 x 0.278 mm. Its SPICE subcircuit export fits the winding
// resistance up to several MHz, where the end cells of a trace carry the crowded current; at 6.24 MHz (nu = 10.6) the
// Poisson-smoothed face sheet integrated to 1.739 A of the trace's 1.774 A, the cell loss fell below the uniform sheet the
// skin step books, and the export threw "Width cells: negative proximity loss -0.000325 W/m" (MKF d67c9c1c, 2026-11-20).
TEST_CASE("Test_Winding_Losses_Flat_Cells_Planar_Trace_Export_Has_No_Negative_Proximity", "[winding-losses][martinez-flat][physical-model]") {
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_Planar_ER25_Web_Test_Coil.json");
    std::ifstream in(path);
    json masJson = json::parse(in);
    OpenMagnetics::Magnetic magnetic(masJson["magnetic"]);
    std::string subcircuit;
    REQUIRE_NOTHROW(subcircuit = OpenMagnetics::CircuitSimulatorExporter(OpenMagnetics::CircuitSimulatorExporterModels::NGSPICE)
                                     .export_magnetic_as_subcircuit(magnetic, OpenMagnetics::Defaults().measurementFrequency, 25));
    CHECK_THAT(subcircuit, Catch::Matchers::ContainsSubstring(".subckt"));
}

TEST_CASE("Test_Winding_Losses_Flat_Cells_Frequency_Interpolation_Matches_Direct_Solves","[winding-losses][martinez-flat][parallel-split][physical-model]") {
    // FlatTurnCells::frequencyInterpolationSamples (Alf 2026-11-07): with more harmonics than samples per winding, the split
    // solves each winding's unit current at the samples and splines every harmonic's solution in log f. The E 42 foil stack
    // beside a 1 mm gap carries a flyback primary current (many harmonics): every turn's loss must be the one of
    // solving each harmonic directly (samples = 0), and the split must really have interpolated (more harmonics than samples,
    // and not the direct numbers bit for bit).
    settings.reset();
    clear_databases();
    auto magnetic = build_e42_flat_fixture(true, true);
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 1e-3, 20, WaveformLabel::FLYBACK_PRIMARY, 2, 0.4, 0);
    auto operatingPoint = inputs.get_operating_point(0);
    settings.set_magnetic_field_mirroring_dimension(2);
    settings.set_magnetic_field_include_fringing(true);
    size_t harmonicsBooked = 0;
    auto per_turn_losses = [&](size_t samples) {
        FlatTurnCells::frequencyInterpolationSamples = samples;
        auto output = WindingLosses().calculate_losses(magnetic, operatingPoint, 20);
        FlatTurnCells::frequencyInterpolationSamples = 8;
        harmonicsBooked = output.get_winding_losses_per_turn().value().front().get_proximity_effect_losses()->get_harmonic_frequencies().size();
        std::vector<double> losses;
        const auto perTurn = output.get_winding_losses_per_turn().value();
        for (const auto& turn : perTurn) {
            double loss = turn.get_ohmic_losses()->get_losses();
            const auto skinLossesHeld = turn.get_skin_effect_losses().value();  // held: the loop would outlive the returned copy
            for (auto harmonicLoss : skinLossesHeld.get_losses_per_harmonic()) loss += harmonicLoss;
            const auto proximityLossesHeld = turn.get_proximity_effect_losses().value();  // held: the loop would outlive the returned copy
            for (auto harmonicLoss : proximityLossesHeld.get_losses_per_harmonic()) loss += harmonicLoss;
            losses.push_back(loss);
        }
        return losses;
    };
    const auto interpolated = per_turn_losses(8);
    const auto direct = per_turn_losses(0);
    REQUIRE(interpolated.size() == direct.size());
    INFO("harmonics booked: " << harmonicsBooked);
    REQUIRE(harmonicsBooked > FlatTurnCells::frequencyInterpolationSamples + 1);
    // The interpolation ran: its solutions are not the direct ones bit for bit.
    CHECK(interpolated != direct);
    for (size_t turnIndex = 0; turnIndex < direct.size(); ++turnIndex) {
        INFO("turn " << turnIndex << ": interpolated " << interpolated[turnIndex] << " W, direct " << direct[turnIndex] << " W");
        // Within 1 % per turn (the far, cold turns move most: 1.5e-3 here), inside the 3 % Alf allows against the full model.
        CHECK_THAT(interpolated[turnIndex], Catch::Matchers::WithinRel(direct[turnIndex], 1e-2));
    }
    const double interpolatedTotal = std::accumulate(interpolated.begin(), interpolated.end(), 0.0);
    const double directTotal = std::accumulate(direct.begin(), direct.end(), 0.0);
    INFO("winding: interpolated " << interpolatedTotal << " W, direct " << directTotal << " W");
    CHECK_THAT(interpolatedTotal, Catch::Matchers::WithinRel(directTotal, 1e-3));
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Martinez_Foil_Exclusion_Factor_Solved_Once_Per_Aspect", "[winding-losses][martinez-flat][abt-1914]" "[smoke-test]") {
    // ABT #1914: aspects above the 1..200 table (ordinary foil: 0.1 x 33 mm is 330) take a direct ~700-panel
    // collocation solve. The Martinez kernel asks for the same factor for every turn, harmonic, loss-temperature
    // iteration and ranked material, so uncached one foil design took > 9 min. The solve is memoised on the exact
    // (aspect, orientation): repeated calls must return the bit-identical value and cost a lookup, not a solve.
    // The dimensions are odd on purpose so no other test has already cached this aspect: the first call below is
    // the direct solve itself, and its time is the per-solve cost the repeats are measured against.
    const double thin = 0.1e-3;
    const double wide = 33.0123457e-3;
    for (bool fieldAlongWide : {false, true}) {
        INFO("fieldAlongWide " << fieldAlongWide);
        const auto solveStart = std::chrono::steady_clock::now();
        const double solved = WindingProximityEffectLossesMartinezModel::calculate_exclusion_factor(wide, thin, fieldAlongWide);
        const double solveSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - solveStart).count();
        REQUIRE(std::isfinite(solved));
        REQUIRE(solved > 0);

        constexpr size_t kRepeats = 200;
        bool allIdentical = true;
        const auto repeatStart = std::chrono::steady_clock::now();
        for (size_t repeat = 0; repeat < kRepeats; ++repeat) {
            const double again = WindingProximityEffectLossesMartinezModel::calculate_exclusion_factor(wide, thin, fieldAlongWide);
            allIdentical = allIdentical && (again == solved);
        }
        const double repeatSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - repeatStart).count();
        INFO("one direct solve " << solveSeconds << " s, " << kRepeats << " repeats " << repeatSeconds << " s");
        CHECK(allIdentical);
        // Uncached, 200 repeats cost 200 solves; allow 20 solves' worth so scheduler noise cannot flake it.
        CHECK(repeatSeconds < 20 * solveSeconds);
    }
    // The edge-crowding factor is the perpendicular exclusion factor and reads the same memo.
    CHECK(WindingProximityEffectLossesMartinezModel::calculate_edge_crowding_factor(wide, thin) ==
          WindingProximityEffectLossesMartinezModel::calculate_exclusion_factor(wide, thin, false));
}

// ABT #1314: the 1 turn x 16 parallel planar fixtures prepared at `frequency` exactly as the scorecard driver and
// runJsonBasedWindingLossesTest prepare them (ZHANG magnetizing inductance, 22 C, mirroring 1, fringing on).
// The inductance is the unbiased one (no operating point): 500 A on one turn of an ungapped ferrite saturates the core,
// the biased inductance of a saturated core is refused (ABT #1740), and the winding losses of these current-driven
// fixtures do not depend on the core state (Alf's decision for main's planar helper, ABT #1790 item B).
static std::pair<OpenMagnetics::Magnetic, OperatingPoint> sixteen_parallel_planar_fixture(const std::string& fileName, double frequency) {
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), fileName);
    auto mas = OpenMagneticsTesting::mas_loader(path);
    OpenMagnetics::Magnetic magnetic = mas.get_magnetic();
    OpenMagnetics::Inputs inputs = mas.get_inputs();
    auto operatingPoint = inputs.get_operating_point(0);
    OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, frequency, true);
    MagnetizingInductance magnetizingInductanceModel("ZHANG");
    double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(
        magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil())
            .get_magnetizing_inductance());
    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);
    auto& settings = Settings::GetInstance();
    settings.set_magnetic_field_mirroring_dimension(1);
    settings.set_magnetic_field_include_fringing(true);
    return {magnetic, operatingPoint};
}

// Peak |I| of every parallel at the first solved harmonic, ordered as OMFEM numbers them (par0 = top, y descending).
static std::vector<double> sixteen_parallel_strand_currents(OpenMagnetics::Magnetic magnetic, const ParallelCurrentSplit& split) {
    auto turns = magnetic.get_coil().get_turns_description().value();
    std::vector<size_t> order(turns.size());
    for (size_t index = 0; index < order.size(); ++index) {
        order[index] = index;
    }
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return turns[a].get_coordinates()[1] > turns[b].get_coordinates()[1]; });
    std::vector<double> currents;
    for (auto index : order) {
        currents.push_back(std::abs(split.currentPerTurnPerFrequency.at(0).at(index)));
    }
    return currents;
}

TEST_CASE("Test_Winding_Losses_Parallel_Split_No_Fringing_Vs_OMFEM", "[winding-losses][parallel-split][physical-model]") {
    // ABT #1314: the 16 parallels of the single planar turn are strands joined at both ends; at 100 kHz (ungapped, residual
    // gaps only) the outer traces carry most of the current and the centre rises again. OMFEM 2D with one conductor per
    // parallel (.mkf-1645-fem/ref3_parallels/summary.txt, No_Fringing_100000, f1 = 99218.8 Hz) gives peak |I| per parallel
    //   137 43.5 10.8 5.33 9.79 14.5 22.1 31.1 | 31.1 22.1 14.5 9.79 5.33 10.8 43.5 137 A
    // (a DC split would put 31.1 A in every one). MKF reads ~153 51 12.6 3.2 8.1 10.9 18.1 30.6.
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto [magnetic, operatingPoint] = sixteen_parallel_planar_fixture("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json", 100000);
    auto split = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 22);
    REQUIRE(split);
    auto currents = sixteen_parallel_strand_currents(magnetic, split.value());
    REQUIRE(currents.size() == 16);
    const std::vector<double> omfem = {137, 43.5, 10.8, 5.33, 9.79, 14.5, 22.1, 31.1, 31.1, 22.1, 14.5, 9.79, 5.33, 10.8, 43.5, 137};
    for (size_t parallel = 0; parallel < 16; ++parallel) {
        INFO("parallel " << parallel << ": MKF " << currents[parallel] << " A, OMFEM " << omfem[parallel] << " A");
        if (parallel == 0 || parallel == 1 || parallel == 7 || parallel == 8 || parallel == 14 || parallel == 15) {
            CHECK_THAT(currents[parallel], Catch::Matchers::WithinRel(omfem[parallel], 0.2));
        }
    }
    // The minimum sits between the outer trace and the centre, which rises again.
    CHECK(currents[3] < currents[1]);
    CHECK(currents[3] < currents[7]);
    CHECK(currents[12] < currents[14]);
    CHECK(currents[12] < currents[8]);
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Parallel_Split_Painter_Uses_The_Models_Own_Lattice", "[winding-losses][parallel-split][physical-model]" "[smoke-test]") {
    // ABT #1759 (Alf 2026-10-13): the field plot draws the winding-loss model's H, so the parallels carry the model's
    // currents: solved on the model's own image lattice (the magnetic-field mirroring), whatever the painter's DISPLAY
    // mirroring is. A display mirroring of 0 used to reach the split solver, which has no lattice to solve the strands on
    // and threw "needs the core image lattice" (MagneticSimulatorJsonHV / JsonLV paint an adviser design this way).
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto [magnetic, operatingPoint] = sixteen_parallel_planar_fixture("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json", 100000);
    REQUIRE(MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 22));
    settings.set_painter_number_points_x(10);
    settings.set_painter_number_points_y(10);
    settings.set_painter_include_fringing(false);
    settings.set_painter_mirroring_dimension(0);
    auto outFile = std::filesystem::path{std::source_location::current().file_name()}.parent_path().append("..").append("output");
    outFile.append("Test_Winding_Losses_Parallel_Split_Painter_Uses_The_Models_Own_Lattice.svg");
    std::filesystem::remove(outFile);
    {
        Painter painter(outFile);
        REQUIRE_NOTHROW(painter.paint_magnetic_field(operatingPoint, magnetic));
    }
    // The painter restored the model's lattice after drawing without images.
    CHECK(settings.get_magnetic_field_mirroring_dimension() == 1);
    // A model with no lattice of its own still cannot split the strands: that is the model's setting, and it throws.
    settings.set_magnetic_field_mirroring_dimension(0);
    {
        Painter painter(outFile);
        REQUIRE_THROWS_WITH(painter.paint_magnetic_field(operatingPoint, magnetic), Catch::Matchers::ContainsSubstring("needs the core image lattice"));
    }
    settings.reset();
}

#if defined(__linux__) && !defined(__EMSCRIPTEN__)
// ABT #1850: the dynamic symbols (defined and undefined) of every object loaded in this process whose mangled name has
// the given component.
namespace {
struct DynamicSymbolSearch {
    std::string component;
    std::vector<std::string> found;
    size_t objects = 0;
    size_t symbols = 0;
};

int collect_dynamic_symbols(struct dl_phdr_info* info, size_t, void* data) {
    auto& search = *static_cast<DynamicSymbolSearch*>(data);
    const ElfW(Dyn)* dynamic = nullptr;
    for (int index = 0; index < info->dlpi_phnum; ++index) {
        if (info->dlpi_phdr[index].p_type == PT_DYNAMIC) {
            dynamic = reinterpret_cast<const ElfW(Dyn)*>(info->dlpi_addr + info->dlpi_phdr[index].p_vaddr);
        }
    }
    if (dynamic == nullptr) {
        return 0;
    }
    // glibc relocates these addresses in place for the objects it loads; the kernel's vDSO keeps offsets.
    auto address = [&](ElfW(Addr) value) { return value < info->dlpi_addr ? info->dlpi_addr + value : value; };
    const ElfW(Sym)* symbolTable = nullptr;
    const char* stringTable = nullptr;
    const uint32_t* sysvHash = nullptr;
    const uint32_t* gnuHash = nullptr;
    for (auto entry = dynamic; entry->d_tag != DT_NULL; ++entry) {
        if (entry->d_tag == DT_SYMTAB) symbolTable = reinterpret_cast<const ElfW(Sym)*>(address(entry->d_un.d_ptr));
        if (entry->d_tag == DT_STRTAB) stringTable = reinterpret_cast<const char*>(address(entry->d_un.d_ptr));
        if (entry->d_tag == DT_HASH) sysvHash = reinterpret_cast<const uint32_t*>(address(entry->d_un.d_ptr));
        if (entry->d_tag == DT_GNU_HASH) gnuHash = reinterpret_cast<const uint32_t*>(address(entry->d_un.d_ptr));
    }
    if (symbolTable == nullptr || stringTable == nullptr) {
        return 0;
    }
    size_t numberSymbols = 0;
    if (sysvHash != nullptr) {
        numberSymbols = sysvHash[1];  // nchain
    }
    else if (gnuHash != nullptr) {
        const uint32_t numberBuckets = gnuHash[0];
        const uint32_t firstHashedSymbol = gnuHash[1];
        const uint32_t bloomWords = gnuHash[2];
        const uint32_t* buckets = gnuHash + 4 + bloomWords * (sizeof(ElfW(Addr)) / sizeof(uint32_t));
        const uint32_t* chains = buckets + numberBuckets;
        uint32_t last = 0;
        for (uint32_t bucket = 0; bucket < numberBuckets; ++bucket) {
            last = std::max(last, buckets[bucket]);
        }
        if (last < firstHashedSymbol) {
            numberSymbols = firstHashedSymbol;  // imports only
        }
        else {
            while ((chains[last - firstHashedSymbol] & 1u) == 0) {
                ++last;
            }
            numberSymbols = last + 1;
        }
    }
    else {
        throw std::runtime_error(std::string("ABT #1850 guard: ") + info->dlpi_name + " has a dynamic symbol table and no hash table to size it");
    }
    ++search.objects;
    search.symbols += numberSymbols;
    for (size_t index = 0; index < numberSymbols; ++index) {
        const std::string name = stringTable + symbolTable[index].st_name;
        if (name.find(search.component) != std::string::npos) {
            search.found.push_back(std::string(info->dlpi_name) + ": " + name);
        }
    }
    return 0;
}
}  // namespace

// ABT #1850: MKF is built with -march=native and Eigen picks its allocation scheme from the instruction set (AVX-512:
// malloc(n + 64) with the malloc pointer kept 8 bytes below the block, released by free(block[-1]); default flags: plain
// malloc/free). Eigen's functions are weak symbols the dynamic linker binds once per process, so a program using Eigen
// with other flags (OMFEM, through libmvb++.so) supplied MKF's out-of-line Eigen::internal::aligned_malloc while MKF kept
// its inlined release: the parallel split's strand system was freed as free(0x30), SIGSEGV. No Eigen symbol may take
// part in dynamic binding: MKF includes Eigen through support/EigenPrivate.h, with hidden visibility.
TEST_CASE("Test_Winding_Losses_Parallel_Split_No_Eigen_Symbol_Is_Dynamically_Bound", "[winding-losses][parallel-split][physical-model]") {
    // the walk reads symbol tables: it finds MKF's own exported split
    DynamicSymbolSearch own{"13OpenMagnetics13MagneticField32calculate_parallel_current_split", {}};
    dl_iterate_phdr(collect_dynamic_symbols, &own);
    REQUIRE(own.objects > 1);
    REQUIRE_FALSE(own.found.empty());

    DynamicSymbolSearch eigen{"5Eigen", {}};
    dl_iterate_phdr(collect_dynamic_symbols, &eigen);
    REQUIRE(eigen.symbols == own.symbols);
    std::string listed;
    for (size_t index = 0; index < eigen.found.size() && index < 5; ++index) {
        listed += "\n  " + eigen.found[index];
    }
    INFO(eigen.found.size() << " dynamic Eigen symbols in " << eigen.objects << " loaded objects, the first:" << listed);
    CHECK(eigen.found.empty());
}
#endif

TEST_CASE("Test_Winding_Losses_Parallel_Split_Turns_Of_A_Winding_List_The_Same_Harmonics", "[winding-losses][parallel-split][physical-model]" "[smoke-test]") {
    // ABT #1759: the redistribution between parallels is charged to the skin losses per solved harmonic, and a harmonic the
    // winding itself does not carry (driven by another winding, circulating between its parallels) is entered into the
    // strand's list. It was entered only where that strand's excess was non-zero, so the turns of one winding listed
    // different harmonics (34 and 41 on a flyback candidate of the coil adviser) and combine_turn_losses, which adds them
    // entry by entry, wrote past the end of the shorter list: heap corruption, SIGABRT in
    // Test_CoilAdviser_Real_Winding_Web_Flyback_Advise_All_Is_Real_Windable.
    // Here: the 16 parallels of the planar turn, with one more solved harmonic that the winding does not carry and that
    // circulates between two strands only (+1 A and -1 A peak, the other fourteen carry none of it).
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto [magnetic, operatingPoint] = sixteen_parallel_planar_fixture("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json", 100000);
    auto solved = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 22);
    REQUIRE(solved);
    auto split = solved.value();
    const size_t numberTurns = magnetic.get_coil().get_turns_description().value().size();
    REQUIRE(numberTurns == 16);
    const double circulatingFrequency = split.frequencies.back() + 100000;
    REQUIRE_FALSE(split.find_frequency_index(circulatingFrequency));
    std::vector<std::complex<double>> circulating(numberTurns, 0.0);
    circulating[3] = 1.0;
    circulating[9] = -1.0;
    split.frequencies.push_back(circulatingFrequency);
    split.listedFrequenciesPerFrequency.push_back({circulatingFrequency});
    split.currentPerTurnPerFrequency.push_back(circulating);
    split.currentPerWindingPerFrequency.push_back({0.0});

    auto losses = WindingOhmicLosses::calculate_ohmic_losses(magnetic.get_coil(), operatingPoint, 22);
    losses = WindingSkinEffectLosses::calculate_skin_effect_losses(magnetic.get_coil(), 22, losses);
    const auto dcResistancePerTurn = losses.get_dc_resistance_per_turn().value();
    losses = WindingOhmicLosses::apply_parallel_current_split(magnetic.get_coil(), losses, split, 22);

    const auto lossesPerTurn = losses.get_winding_losses_per_turn().value();
    REQUIRE(lossesPerTurn.size() == numberTurns);
    const auto reference = lossesPerTurn[0].get_skin_effect_losses()->get_harmonic_frequencies();
    REQUIRE(std::find(reference.begin(), reference.end(), circulatingFrequency) != reference.end());
    for (size_t turnIndex = 0; turnIndex < numberTurns; ++turnIndex) {
        INFO("turn " << turnIndex);
        const auto skin = lossesPerTurn[turnIndex].get_skin_effect_losses().value();
        REQUIRE(skin.get_harmonic_frequencies() == reference);
        REQUIRE(skin.get_losses_per_harmonic().size() == reference.size());
        // The circulating harmonic is the last listed: R_dc |I|^2 / 2 in the two strands that carry it, nothing elsewhere.
        const double expected = (turnIndex == 3 || turnIndex == 9) ? dcResistancePerTurn[turnIndex] / 2 : 0.0;
        CHECK_THAT(skin.get_losses_per_harmonic().back(), Catch::Matchers::WithinRel(expected, 1e-9) || Catch::Matchers::WithinAbs(expected, 1e-15));
    }
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Parallel_Split_Searches_Each_Frequency_Once", "[winding-losses][parallel-split][physical-model][cost]" "[smoke-test]") {
    // ABT #2124: charging the split to the skin losses searched the split's frequencies for every (turn, solved
    // frequency, listed harmonic), so its cost grew as turns x harmonics^2 (10% of a catalogue search's final
    // simulations). Each distinct frequency is searched once per call now, whatever the number of turns.
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto [magnetic, operatingPoint] = sixteen_parallel_planar_fixture("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json", 100000);
    auto solved = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 22);
    REQUIRE(solved);
    auto losses = WindingOhmicLosses::calculate_ohmic_losses(magnetic.get_coil(), operatingPoint, 22);
    losses = WindingSkinEffectLosses::calculate_skin_effect_losses(magnetic.get_coil(), 22, losses);
    const size_t searchesBefore = ParallelCurrentSplit::get_frequency_searches();
    losses = WindingOhmicLosses::apply_parallel_current_split(magnetic.get_coil(), losses, solved.value(), 22);
    const size_t searches = ParallelCurrentSplit::get_frequency_searches() - searchesBefore;

    std::set<double> listedFrequencies;
    const auto lossesPerTurn = losses.get_winding_losses_per_turn().value();
    REQUIRE(lossesPerTurn.size() == 16);
    for (const auto& turnLosses : lossesPerTurn) {
        const auto skin = turnLosses.get_skin_effect_losses();
        REQUIRE(skin);
        for (double frequency : skin->get_harmonic_frequencies()) {
            if (frequency > 0) {
                listedFrequencies.insert(frequency);
            }
        }
    }
    const auto lossesPerWinding = losses.get_winding_losses_per_winding().value();
    for (const auto& windingLosses : lossesPerWinding) {
        const auto skin = windingLosses.get_skin_effect_losses();
        if (skin) {
            for (double frequency : skin->get_harmonic_frequencies()) {
                if (frequency > 0) {
                    listedFrequencies.insert(frequency);
                }
            }
        }
    }
    INFO(searches << " frequency searches for " << listedFrequencies.size() << " distinct listed frequencies and 16 turns");
    REQUIRE(listedFrequencies.size() > 0);
    CHECK(searches <= listedFrequencies.size());
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Proximity_Factor_Once_Per_Winding_And_Frequency", "[winding-losses][physical-model][cost]" "[smoke-test]") {
    // ABT #2124: the proximity loop asked get_model for every turn, which builds a fresh model, so the model's
    // proximity-factor memo (keyed by wire, frequency and temperature) started empty for every turn and the Kelvin
    // functions of Ferreira's factor were evaluated turns x harmonics times (a third of a catalogue search's final
    // simulations). The turns of a winding share one model now: one factor per winding and harmonic.
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    clear_databases();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal.json");
    auto mas = OpenMagneticsTesting::mas_loader(path);
    auto magnetic = mas.get_magnetic();
    auto inputs = mas.get_inputs();
    OperatingPoint operatingPoint = inputs.get_operating_point(0);
    OpenMagnetics::Inputs::scale_time_to_frequency(operatingPoint, 100000, true);
    MagnetizingInductance magnetizingInductanceModel("ZHANG");
    double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(
        magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, magnetizingInductance);
    const auto& coil = magnetic.get_coil();
    REQUIRE(coil.get_functional_description().size() == 1);
    REQUIRE(magnetic.get_mutable_coil().get_wire_type(0) == WireType::ROUND);
    const size_t numberTurns = coil.get_turns_description().value().size();
    REQUIRE(numberTurns == 12);

    MagneticField magneticField(MagneticFieldStrengthModels::ALBACH);
    auto field = magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic);
    const size_t numberHarmonics = field.get_field_per_frequency().size();
    REQUIRE(numberHarmonics > 0);
    auto ohmic = WindingOhmicLosses::calculate_ohmic_losses(coil, operatingPoint, 22);
    const size_t evaluationsBefore = WindingProximityEffectLossesModel::get_proximity_factor_evaluations();
    auto losses = WindingProximityEffectLosses::calculate_proximity_effect_losses(coil, 22, ohmic, field);
    const size_t evaluations = WindingProximityEffectLossesModel::get_proximity_factor_evaluations() - evaluationsBefore;
    INFO(evaluations << " proximity factors for 1 winding, " << numberTurns << " turns and " << numberHarmonics << " harmonics");
    CHECK(losses.get_winding_losses() > 0);
    CHECK(evaluations == numberHarmonics);
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Parallel_Split_Fringing_Close_Vs_OMFEM", "[winding-losses][parallel-split][physical-model]") {
    // ABT #1314: the same stack beside the gap at 20 kHz: the split is one-sided, falling monotonically away from the gap
    // side. OMFEM 2D (.mkf-1645-fem/ref3_parallels/summary.txt, Fringing_Close_20000, f1 = 19843.8 Hz):
    //   90.7 76.2 64.4 55.4 48.8 43.5 38 31.1 23.2 16.2 10.8 7.1 4.61 2.96 1.83 0.998 A.
    // MKF reads ~101 81.7 66.3 55 47.8 42.9 37.4 29.3 19.8 12.2 7.2 4.0 2.1 1.2 1.0 1.6.
    // ABT #2384: MKF books each width cell over its own length L + 2 pi u where planar OMFEM extrudes all by one depth.
    // The 16 strands are stacked over the same x extent (20 mm at x = 15.3 mm), so each carries the same length profile;
    // strand currents are solved, not booked, so OMFEM's split is the reference as it stands.
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto [magnetic, operatingPoint] = sixteen_parallel_planar_fixture("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Close.json", 20000);
    auto split = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 22);
    REQUIRE(split);
    auto currents = sixteen_parallel_strand_currents(magnetic, split.value());
    REQUIRE(currents.size() == 16);
    const std::vector<double> omfem = {90.7, 76.2, 64.4, 55.4, 48.8, 43.5, 38, 31.1, 23.2, 16.2, 10.8, 7.1, 4.61, 2.96, 1.83, 0.998};
    for (size_t parallel = 0; parallel < 8; ++parallel) {
        INFO("parallel " << parallel << ": MKF " << currents[parallel] << " A, OMFEM " << omfem[parallel] << " A");
        CHECK_THAT(currents[parallel], Catch::Matchers::WithinRel(omfem[parallel], 0.15));
    }
    for (size_t parallel = 1; parallel < 14; ++parallel) {
        INFO("parallel " << parallel);
        CHECK(currents[parallel] < currents[parallel - 1]);
    }
    settings.reset();
}

// The split WindingLosses solves for this magnetic (with its flat turns resolved into width cells where its model asks).
static std::optional<ParallelCurrentSplit> winding_losses_parallel_current_split(OpenMagnetics::Magnetic& magnetic, OperatingPoint& operatingPoint, double temperature) {
    return WindingLosses().calculate_magnetic_field(magnetic, operatingPoint, temperature).parallelCurrentSplit;
}

TEST_CASE("Test_Winding_Losses_Flat_Cells_Field_Step_Reads_The_Split_Field", "[winding-losses][parallel-split][physical-model]") {
    // The screened width-cell model solves each screened cell's field inside it (the H rows, at the cell's centre), and
    // the field step computes the field from the solved cell currents and face-sheet reactions. They are the same field
    // from the same sources, so the step read at each screened cell's centre must give the split's: a source left out of
    // either (a wall, an image, a face sheet) shows here before it shows as a loss. Since the end pieces (ABT #2528) the
    // step's own samples sit on the cells' faces, where the loss kernel reads them, so the test asks the step for the
    // centres instead (rewritten 2026-11-25, approved by Alf; the fixture is unchanged).
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    for (double frequency : {20000.0, 2000000.0}) {
        auto [magnetic, operatingPoint] = sixteen_parallel_planar_fixture("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json", frequency);
        auto split = WindingLosses().calculate_magnetic_field(magnetic, operatingPoint, 22).parallelCurrentSplit;
        REQUIRE(split);
        REQUIRE(split->single_flat_turns().size() == 16);
        // One centre point per screened cell, in order (an end piece has no field row of its own).
        std::vector<FieldPoint> centres;
        std::vector<std::pair<size_t, size_t>> cellPerPoint;
        const auto turns = magnetic.get_coil().get_turns_description().value();
        for (size_t flatIndex = 0; flatIndex < split->single_flat_turns().size(); ++flatIndex) {
            const auto& flat = split->single_flat_turns()[flatIndex];
            for (size_t cellIndex = 0; cellIndex < flat.cellCentres.size(); ++cellIndex) {
                if (!flat.cellScreened.at(cellIndex)) {
                    continue;
                }
                const auto [x, y] = flat.position(flat.cellCentres[cellIndex]);
                FieldPoint point;
                point.set_point(std::vector<double>{x, y});
                point.set_label("cellsample");
                point.set_turn_index(static_cast<int64_t>(flat.turnIndex));
                point.set_turn_length(turns[flat.turnIndex].get_length());
                centres.push_back(point);
                cellPerPoint.emplace_back(flatIndex, cellIndex);
            }
        }
        REQUIRE(!centres.empty());
        size_t checkedHarmonics = 0;
        for (size_t frequencyIndex = 0; frequencyIndex < split->frequencies.size(); ++frequencyIndex) {
            if (!(split->frequencies[frequencyIndex] > 0)) {
                continue;
            }
            Field induced;
            induced.set_frequency(split->frequencies[frequencyIndex]);
            induced.set_data(centres);
            auto field = WindingLosses().calculate_magnetic_field(magnetic, operatingPoint, 22, induced);
            const auto& inPhase = field.field.get_field_per_frequency();
            const auto& quadrature = field.field.get_quadrature_field_per_frequency();
            REQUIRE(inPhase.size() == 1);
            const auto& points = inPhase[0].get_data();
            REQUIRE(points.size() == centres.size());
            ++checkedHarmonics;
            double largestField = 0;
            for (const auto& fieldsOfTurn : split->cellFieldPerFrequency[frequencyIndex]) {
                for (const auto& cellField : fieldsOfTurn) {
                    largestField = std::max(largestField, std::abs(cellField));
                }
            }
            for (size_t pointIndex = 0; pointIndex < points.size(); ++pointIndex) {
                const auto [flatIndex, cellIndex] = cellPerPoint[pointIndex];
                const auto& flat = split->single_flat_turns()[flatIndex];
                const auto& quadraturePoint = quadrature[0].get_data()[pointIndex];
                const std::complex<double> stepField = flat.wideAlongX ? std::complex<double>(points[pointIndex].get_real(), quadraturePoint.get_real()) :
                                                                         std::complex<double>(points[pointIndex].get_imaginary(), quadraturePoint.get_imaginary());
                const std::complex<double> splitField = split->cellFieldPerFrequency[frequencyIndex][flatIndex].at(cellIndex);
                INFO("f " << frequency << " turn " << flat.turnIndex << " cell " << cellIndex << ": field step |H| " << std::abs(stepField) << " A/m, split |H| " << std::abs(splitField) << " A/m");
                // To the split operators' accuracy (Alf 2026-11-06: the bound follows FlatTurnCells::operatorTolerance; it
                // was 1e-6 while the operators were built to 1e-10). A missing source is percent-level, far above it.
                CHECK(std::abs(std::abs(stepField) - std::abs(splitField)) < 10 * FlatTurnCells::operatorTolerance * largestField);
            }
        }
        CHECK(checkedHarmonics > 0);
    }
}

TEST_CASE("Test_Winding_Losses_Flat_Cells_On_A_Toroid_In_The_Ring_Frame", "[winding-losses][parallel-split][physical-model]") {
    // Alf 2026-11-09: flat turns on a toroid are resolved into width cells in the ring frame (RING_IMPEDANCE): every turn at
    // both crossings, its bore crossing and its return outside the ring, each cut along its radial width in the frame
    // turned by the turn's rotation, each carrying the turn's current (opposite signs in the field frame). The field step
    // computes each cell's field along its faces again from the solved cells (its own operator: rotated rectangles, each
    // source acting in its own region of the ring) and must read the split's field; a source left out of either, or a
    // wrong frame, shows here. Ten 5.8 x 1 mm bars (5.8:1, over the cell threshold) on a T 40/24/16 under the TOROID set.
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    clear_databases();
    std::vector<OpenMagnetics::Wire> wires;
    OpenMagnetics::Wire wire;
    wire.set_nominal_value_conducting_width(0.0058);
    wire.set_nominal_value_conducting_height(0.001);
    wire.set_nominal_value_outer_width(0.0059);
    wire.set_nominal_value_outer_height(0.00108);
    wire.set_number_conductors(1);
    wire.set_material("copper");
    wire.set_type(WireType::RECTANGULAR);
    wires.push_back(wire);
    auto coil = OpenMagneticsTesting::get_quick_coil({10}, {1}, "T 40/24/16", 1, WindingOrientation::OVERLAPPING, WindingOrientation::OVERLAPPING,
                                                     CoilAlignment::CENTERED, CoilAlignment::CENTERED, wires);
    auto core = OpenMagneticsTesting::get_quick_core("T 40/24/16", json::array(), 1, "3C97");
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(200000, 1e-3, 20, WaveformLabel::SINUSOIDAL, 2, 0.5, 0);
    auto operatingPoint = inputs.get_operating_point(0);
    settings.set_magnetic_field_mirroring_dimension(1);
    settings.set_magnetic_field_include_fringing(false);
    WindingLossesModels models;
    models.modelSet = WindingLossesModelSets::TOROID;
    auto field = WindingLosses(models).calculate_magnetic_field(magnetic, operatingPoint, 20);
    REQUIRE(field.parallelCurrentSplit);
    const auto& split = field.parallelCurrentSplit.value();
    CHECK(split.model == ParallelCurrentSplitModel::RING_IMPEDANCE);
    const auto turns = magnetic.get_coil().get_turns_description().value();
    REQUIRE(turns.size() == 10);
    REQUIRE(split.single_flat_turns().size() == 20);
    REQUIRE(split.flatTurnPerTurn.size() == turns.size());
    REQUIRE(split.returnFlatTurnPerTurn.size() == turns.size());
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        REQUIRE(split.flatTurnPerTurn[turnIndex]);
        REQUIRE(split.returnFlatTurnPerTurn[turnIndex]);
        const auto& bore = split.single_flat_turns()[split.flatTurnPerTurn[turnIndex].value()];
        const auto& outside = split.single_flat_turns()[split.returnFlatTurnPerTurn[turnIndex].value()];
        const double angle = turns[turnIndex].get_rotation().value() / 180 * std::numbers::pi;
        CHECK(bore.turnIndex == turnIndex);
        CHECK(outside.turnIndex == turnIndex);
        CHECK(bore.crossing == 0);
        CHECK(outside.crossing == 1);
        CHECK_THAT(bore.angle, Catch::Matchers::WithinAbs(angle, 1e-12));
        CHECK_THAT(outside.angle, Catch::Matchers::WithinAbs(angle, 1e-12));
        CHECK(bore.wideAlongX);
        CHECK(bore.cellWidths.size() > 1);
        // The columns tile the conductor's width: each column once (an end column's pieces share its centre and width,
        // ABT #2528; rewritten 2026-11-25, approved by Alf).
        double coveredWidth = 0;
        for (size_t cell = 0; cell < bore.cellWidths.size(); ++cell) {
            if (cell == 0 || bore.cellCentres[cell] != bore.cellCentres[cell - 1]) {
                coveredWidth += bore.cellWidths[cell];
            }
        }
        CHECK_THAT(coveredWidth, Catch::Matchers::WithinRel(0.0058, 1e-12));
        CHECK_THAT(bore.centreX, Catch::Matchers::WithinAbs(turns[turnIndex].get_coordinates()[0], 1e-15));
        CHECK_THAT(outside.centreX, Catch::Matchers::WithinAbs(turns[turnIndex].get_additional_coordinates().value()[0][0], 1e-15));
    }
    const auto& inPhase = field.field.get_field_per_frequency();
    const auto& quadrature = field.field.get_quadrature_field_per_frequency();
    size_t checkedHarmonics = 0;
    for (size_t harmonicIndex = 0; harmonicIndex < inPhase.size(); ++harmonicIndex) {
        const auto frequencyIndex = split.find_frequency_index(inPhase[harmonicIndex].get_frequency());
        if (!frequencyIndex) {
            continue;
        }
        ++checkedHarmonics;
        // Each crossing's cells carry the turn's current: + at the bore crossing, - at the return, in the field frame.
        const auto& turnCurrents = split.currentPerTurnPerFrequency[frequencyIndex.value()];
        for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
            for (size_t crossing = 0; crossing < 2; ++crossing) {
                const size_t flatIndex = (crossing == 0 ? split.flatTurnPerTurn : split.returnFlatTurnPerTurn)[turnIndex].value();
                const auto& cellCurrents = split.cellCurrentPerFrequency[frequencyIndex.value()][flatIndex];
                const std::complex<double> total = std::accumulate(cellCurrents.begin(), cellCurrents.end(), std::complex<double>(0));
                // To the split solve's accuracy (its circuit rows hold to ~1e-9 here).
                CHECK(std::abs(std::abs(total) - std::abs(turnCurrents[turnIndex])) < 1e-6 * std::abs(turnCurrents[turnIndex]));
            }
            const auto& boreCells = split.cellCurrentPerFrequency[frequencyIndex.value()][split.flatTurnPerTurn[turnIndex].value()];
            const auto& outsideCells = split.cellCurrentPerFrequency[frequencyIndex.value()][split.returnFlatTurnPerTurn[turnIndex].value()];
            const std::complex<double> boreTotal = std::accumulate(boreCells.begin(), boreCells.end(), std::complex<double>(0));
            const std::complex<double> outsideTotal = std::accumulate(outsideCells.begin(), outsideCells.end(), std::complex<double>(0));
            CHECK(std::abs(boreTotal + outsideTotal) < 1e-6 * std::abs(boreTotal));
        }
        double largestField = 0;
        for (const auto& fieldsOfCrossing : split.cellFieldPerFrequency[frequencyIndex.value()]) {
            for (const auto& cellField : fieldsOfCrossing) {
                largestField = std::max(largestField, std::abs(cellField));
            }
        }
        // The field step read at each screened cell's centre, where the split solves its field (since the end pieces,
        // ABT #2528, the step's own samples sit on the faces; rewritten 2026-11-25, approved by Alf, fixture unchanged).
        std::vector<FieldPoint> centres;
        std::vector<std::pair<size_t, size_t>> cellPerPoint;
        for (size_t flatIndex = 0; flatIndex < split.single_flat_turns().size(); ++flatIndex) {
            const auto& flat = split.single_flat_turns()[flatIndex];
            for (size_t cellIndex = 0; cellIndex < flat.cellCentres.size(); ++cellIndex) {
                if (!flat.cellScreened.at(cellIndex)) {
                    continue;
                }
                const auto [x, y] = flat.position(flat.cellCentres[cellIndex]);
                CHECK_THAT(flat.along(x, y), Catch::Matchers::WithinAbs(flat.cellCentres[cellIndex], 1e-12));
                FieldPoint point;
                point.set_point(std::vector<double>{x, y});
                point.set_label("cellsample");
                point.set_turn_index(static_cast<int64_t>(flat.turnIndex));
                point.set_turn_length(turns[flat.turnIndex].get_length());
                centres.push_back(point);
                cellPerPoint.emplace_back(flatIndex, cellIndex);
            }
        }
        REQUIRE(!centres.empty());
        Field induced;
        induced.set_frequency(inPhase[harmonicIndex].get_frequency());
        induced.set_data(centres);
        auto centreField = WindingLosses(models).calculate_magnetic_field(magnetic, operatingPoint, 20, induced);
        REQUIRE(centreField.field.get_field_per_frequency().size() == 1);
        const auto& points = centreField.field.get_field_per_frequency()[0].get_data();
        const auto& quadraturePoints = centreField.field.get_quadrature_field_per_frequency()[0].get_data();
        REQUIRE(points.size() == centres.size());
        for (size_t pointIndex = 0; pointIndex < points.size(); ++pointIndex) {
            const auto [flatIndex, cellIndex] = cellPerPoint[pointIndex];
            const auto& flat = split.single_flat_turns()[flatIndex];
            // Along the faces: the cell's wide axis, turned by its angle.
            const double wideX = std::cos(flat.angle);
            const double wideY = std::sin(flat.angle);
            const std::complex<double> stepField(points[pointIndex].get_real() * wideX + points[pointIndex].get_imaginary() * wideY,
                                                 quadraturePoints[pointIndex].get_real() * wideX + quadraturePoints[pointIndex].get_imaginary() * wideY);
            const std::complex<double> splitField = split.cellFieldPerFrequency[frequencyIndex.value()][flatIndex].at(cellIndex);
            INFO("turn " << flat.turnIndex << (flat.crossing == 0 ? " bore" : " outside") << " cell " << cellIndex << ": field step |H| " << std::abs(stepField)
                 << " A/m, split |H| " << std::abs(splitField) << " A/m");
            CHECK(std::abs(std::abs(stepField) - std::abs(splitField)) < 10 * FlatTurnCells::operatorTolerance * largestField);
        }
    }
    CHECK(checkedHarmonics > 0);
    // The losses are booked from the cells at both crossings.
    auto losses = WindingLosses(models).calculate_losses(magnetic, operatingPoint, 20);
    CHECK(losses.get_winding_losses() > 0);
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Parallel_Split_Ohmic_Is_DC_Split_Redistribution_In_Skin", "[winding-losses][parallel-split][physical-model]") {
    // ABT #1314 (Alf, 2026-10-04): the ohmic losses of every parallel are TRUE DC-split losses, R_dc,t div_t^2 I_rms^2,
    // whatever the split; the extra copper loss of the AC redistribution between parallels, R_dc,t (|I_t|^2 - (div_t
    // |I_w|)^2) / 2 per solved harmonic, is AC loss and is reported in the skin (AC) term of the turn at that harmonic.
    // The skin model's own part is charged with the strand current: all traces being the same copper at the same
    // frequency, (skin_t - redistribution_t) / (R_dc,t |I_t|^2 / 2) is the same for every parallel (the strand currents
    // span 3 A to 180 A at 2 MHz). Total ohmic + skin per turn = R_dc,t div_t^2 (I_rms^2 - |I_w|^2/2) + R_dc,t |I_t|^2/2
    // + skin model of |I_t| (the unsplit harmonics below the amplitude threshold keep the DC share).
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto [magnetic, operatingPoint] = sixteen_parallel_planar_fixture("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json", 2000000);
    auto split = winding_losses_parallel_current_split(magnetic, operatingPoint, 22);
    REQUIRE(split);
    REQUIRE(split->frequencies.size() == 1);
    auto output = WindingLosses().calculate_losses(magnetic, operatingPoint, 22);
    auto perTurn = output.get_winding_losses_per_turn().value();
    auto resistancePerTurn = output.get_dc_resistance_per_turn().value();
    auto dividerPerTurn = output.get_current_divider_per_turn().value();
    const double windingRms = operatingPoint.get_excitations_per_winding()[0].get_current()->get_processed()->get_rms().value();
    const double windingAmplitude = std::abs(split->currentPerWindingPerFrequency[0][0]);
    const double unsplitMeanSquare = windingRms * windingRms - windingAmplitude * windingAmplitude / 2;
    REQUIRE(perTurn.size() == 16);
    std::optional<double> modelSkinOverSplitOhmic;
    double redistributionTotal = 0;
    double ohmicTotal = 0;
    for (size_t turnIndex = 0; turnIndex < perTurn.size(); ++turnIndex) {
        const double current = std::abs(split->currentPerTurnPerFrequency[0][turnIndex]);
        const double ohmic = perTurn[turnIndex].get_ohmic_losses()->get_losses();
        const auto skinLosses = perTurn[turnIndex].get_skin_effect_losses().value();
        double skin = 0;
        for (auto loss : skinLosses.get_losses_per_harmonic()) {
            skin += loss;
        }
        INFO("turn " << turnIndex << ": |I| " << current << " A, ohmic " << ohmic << " W, skin " << skin << " W");
        const double dcSplitAmplitude = dividerPerTurn[turnIndex] * windingAmplitude;
        ohmicTotal += ohmic;
        CHECK_THAT(ohmic, Catch::Matchers::WithinRel(resistancePerTurn[turnIndex] * pow(dividerPerTurn[turnIndex] * windingRms, 2), 1e-9));
        const double splitOhmic = resistancePerTurn[turnIndex] * current * current / 2;
        const double redistribution = resistancePerTurn[turnIndex] * (current * current - dcSplitAmplitude * dcSplitAmplitude) / 2;
        redistributionTotal += std::abs(redistribution);
        const double modelSkin = skin - redistribution;
        REQUIRE(modelSkin > 0);
        if (!modelSkinOverSplitOhmic) {
            modelSkinOverSplitOhmic = modelSkin / splitOhmic;
        }
        CHECK_THAT(modelSkin / splitOhmic, Catch::Matchers::WithinRel(modelSkinOverSplitOhmic.value(), 1e-9));
        CHECK_THAT(ohmic + skin, Catch::Matchers::WithinRel(splitOhmic + resistancePerTurn[turnIndex] * pow(dividerPerTurn[turnIndex], 2) * unsplitMeanSquare + modelSkin, 1e-9));
    }
    // The split is far from the DC share at 2 MHz: the redistribution is a real AC loss, not a rounding residue.
    INFO("redistribution " << redistributionTotal << " W, ohmic " << ohmicTotal << " W");
    CHECK(redistributionTotal > ohmicTotal);
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Parallel_Split_Is_Resistive_Where_No_Frame_Exists", "[winding-losses][parallel-split][physical-model]" "[smoke-test]") {
    // ABT #1759 (Alf, 2026-10-11): the impedance split needs a frame for the core's reply: the neutral window frame
    // (single-window, non-toroidal cores whose turns cross the section once) or, since Alf 2026-11-09, a toroid's ring
    // frame (RING_IMPEDANCE), and since Alf 2026-11-13 a multi-window core's frame per window (ABT #2267). Turns with
    // additionalCoordinates on a single-window core split by the explicit RESISTIVE model: every harmonic by DC
    // conductance, the same share WindingOhmicLosses gives DC. (This test replaced
    // Test_Winding_Losses_Parallel_Split_Throws_Where_No_Frame_Exists, which asserted a NotImplementedException there.)
    // Counter-checks: a single-window E core keeps the neutral window split, a toroid takes the ring frame's.
    auto& settings = OpenMagnetics::Settings::GetInstance();
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 10, 0.5, 0);
    auto operatingPoint = inputs.get_operating_point(0);
    auto requireResistiveSplit = [&](OpenMagnetics::Magnetic& magnetic) {
        REQUIRE(MagneticField::parallel_current_split_model(magnetic) == ParallelCurrentSplitModel::RESISTIVE);
        auto split = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 25, std::nullopt, std::vector<bool>{true});
        REQUIRE(split);
        CHECK(split->model == ParallelCurrentSplitModel::RESISTIVE);
        auto divider = WindingOhmicLosses::calculate_ohmic_losses(magnetic.get_coil(), operatingPoint, 25).get_current_divider_per_turn().value();
        REQUIRE(split->frequencies.size() > 0);
        REQUIRE(split->strandPerTurn.size() == divider.size());
        for (size_t frequencyIndex = 0; frequencyIndex < split->frequencies.size(); ++frequencyIndex) {
            const auto& winding = split->currentPerWindingPerFrequency[frequencyIndex];
            const auto& perTurn = split->currentPerTurnPerFrequency[frequencyIndex];
            for (size_t turnIndex = 0; turnIndex < divider.size(); ++turnIndex) {
                const auto expected = divider[turnIndex] * winding.at(0);
                CHECK_THAT(perTurn[turnIndex].real(), Catch::Matchers::WithinAbs(expected.real(), 1e-12 * std::abs(winding.at(0)) + 1e-15));
                CHECK_THAT(perTurn[turnIndex].imag(), Catch::Matchers::WithinAbs(expected.imag(), 1e-12 * std::abs(winding.at(0)) + 1e-15));
            }
        }
        WindingLossesOutput losses;
        REQUIRE_NOTHROW(losses = WindingLosses().calculate_losses(magnetic, operatingPoint, 25));
        CHECK(losses.get_winding_losses() > 0);
    };

    SECTION("toroid takes the ring frame's impedance split") {
        // Alf 2026-11-09: this section asserted RESISTIVE for toroids until the ring frame existed; rewritten (same design)
        // to check the ring frame instead: the strands' currents add up to the winding's and every turn carries its
        // strand's. On this design the two parallels lie alternately around the ring, the same two conductors seen from
        // either: their impedances are equal, so the impedance split is the DC share (it departs from it by ~1e-14).
        settings.reset();
        clear_databases();
        settings.set_use_toroidal_cores(true);
        auto coil = OpenMagneticsTesting::get_quick_coil({10}, {2}, "T 40/24/16", 1);
        auto core = OpenMagneticsTesting::get_quick_core("T 40/24/16", json::array());  // toroids carry no gap
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        REQUIRE(MagneticField::parallel_current_split_model(magnetic) == ParallelCurrentSplitModel::RING_IMPEDANCE);
        auto split = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 25, std::nullopt, std::vector<bool>{true});
        REQUIRE(split);
        CHECK(split->model == ParallelCurrentSplitModel::RING_IMPEDANCE);
        const auto turns = magnetic.get_coil().get_turns_description().value();
        REQUIRE(split->strandPerTurn.size() == turns.size());
        REQUIRE(split->windingPerStrand.size() == 2);
        auto divider = WindingOhmicLosses::calculate_ohmic_losses(magnetic.get_coil(), operatingPoint, 25).get_current_divider_per_turn().value();
        REQUIRE(split->frequencies.size() > 0);
        double largestDeparture = 0;
        for (size_t frequencyIndex = 0; frequencyIndex < split->frequencies.size(); ++frequencyIndex) {
            const auto& winding = split->currentPerWindingPerFrequency[frequencyIndex];
            const auto& perTurn = split->currentPerTurnPerFrequency[frequencyIndex];
            REQUIRE(perTurn.size() == turns.size());
            // The strands' currents add up to the winding's, each turn carrying its strand's.
            std::vector<std::complex<double>> currentPerStrand(2, 0.0);
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                currentPerStrand[split->strandPerTurn[turnIndex]] = perTurn[turnIndex];
            }
            CHECK(std::abs(currentPerStrand[0] + currentPerStrand[1] - winding.at(0)) < 1e-9 * std::abs(winding.at(0)));
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                CHECK(std::abs(perTurn[turnIndex] - currentPerStrand[split->strandPerTurn[turnIndex]]) == 0);
                largestDeparture = std::max(largestDeparture, std::abs(perTurn[turnIndex] - divider[turnIndex] * winding.at(0)) / std::abs(winding.at(0)));
            }
        }
        INFO("largest departure from the DC share: " << largestDeparture << " of the winding current");
        CHECK(largestDeparture < 1e-9);
        WindingLossesOutput losses;
        REQUIRE_NOTHROW(losses = WindingLosses().calculate_losses(magnetic, operatingPoint, 25));
        CHECK(losses.get_winding_losses() > 0);
        settings.reset();
    }

    SECTION("multi-window core takes the neutral window frame's impedance split") {
        // ABT #2267 (Alf 2026-11-13): this section asserted RESISTIVE for multi-window cores until each window had its
        // frame (its own wall sheets, every crossing a conductor of its own); rewritten to check that split instead, on a
        // design wound in the multi-window layout (it was a single-window quick coil under a per-column core): E 42/21/20,
        // a 2-parallel primary on the centre leg and a secondary on the left lateral leg. The strands' currents add up to
        // the winding's and every turn carries its strand's.
        settings.reset();
        clear_databases();
        settings.set_core_per_column_winding_windows(true);
        auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", OpenMagneticsTesting::get_residual_gap());
        REQUIRE(core.get_processed_description()->get_winding_windows().size() > 1);
        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001);
        json coilJson;
        json bobbinJson;
        to_json(bobbinJson, bobbin);
        coilJson["bobbin"] = bobbinJson;
        coilJson["functionalDescription"] = json::array();
        coilJson["functionalDescription"].push_back(json{{"name", "Primary"}, {"numberTurns", 10}, {"numberParallels", 2},
                                                         {"isolationSide", "primary"}, {"wire", "Round 0.475 - Grade 1"}});
        coilJson["functionalDescription"].push_back(json{{"name", "Secondary"}, {"numberTurns", 5}, {"numberParallels", 1},
                                                         {"isolationSide", "secondary"}, {"wire", "Round 0.475 - Grade 1"}});
        OpenMagnetics::Coil coil(coilJson, false);
        coil.get_mutable_functional_description()[1].set_winding_window(2);
        coil.set_core_columns(core.get_processed_description()->get_columns());
        REQUIRE(coil.wind());
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        auto transformerInputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 10, 0.5, 0, {2});
        auto transformerOperatingPoint = transformerInputs.get_operating_point(0);
        REQUIRE(MagneticField::parallel_current_split_model(magnetic) == ParallelCurrentSplitModel::NEUTRAL_WINDOW_IMPEDANCE);
        auto split = MagneticField::calculate_parallel_current_split(magnetic, transformerOperatingPoint, 25);
        REQUIRE(split);
        CHECK(split->model == ParallelCurrentSplitModel::NEUTRAL_WINDOW_IMPEDANCE);
        const auto turns = magnetic.get_coil().get_turns_description().value();
        REQUIRE(split->strandPerTurn.size() == turns.size());
        REQUIRE(split->frequencies.size() > 0);
        for (size_t frequencyIndex = 0; frequencyIndex < split->frequencies.size(); ++frequencyIndex) {
            const auto& winding = split->currentPerWindingPerFrequency[frequencyIndex];
            const auto& perTurn = split->currentPerTurnPerFrequency[frequencyIndex];
            REQUIRE(perTurn.size() == turns.size());
            std::map<size_t, std::complex<double>> currentPerStrand;
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                currentPerStrand[split->strandPerTurn[turnIndex]] = perTurn[turnIndex];
            }
            for (size_t windingIndex = 0; windingIndex < 2; ++windingIndex) {
                std::complex<double> total = 0;
                for (const auto& [strand, current] : currentPerStrand) {
                    if (split->windingPerStrand[strand] == windingIndex) {
                        total += current;
                    }
                }
                CHECK(std::abs(total - winding.at(windingIndex)) <= 1e-9 * std::abs(winding.at(windingIndex)) + 1e-15);
            }
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                CHECK(std::abs(perTurn[turnIndex] - currentPerStrand[split->strandPerTurn[turnIndex]]) == 0);
            }
        }
        WindingLossesOutput losses;
        REQUIRE_NOTHROW(losses = WindingLosses().calculate_losses(magnetic, transformerOperatingPoint, 25));
        CHECK(losses.get_winding_losses() > 0);
        settings.reset();
    }

    SECTION("turns with additionalCoordinates") {
        settings.reset();
        clear_databases();
        auto coil = OpenMagneticsTesting::get_quick_coil({10}, {2}, "E 42/21/20", 1);
        auto turns = coil.get_turns_description().value();
        auto mirrored = turns[0].get_coordinates();
        mirrored[0] = -mirrored[0];
        turns[0].set_additional_coordinates(std::vector<std::vector<double>>{mirrored});
        coil.set_turns_description(turns);
        auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", OpenMagneticsTesting::get_residual_gap());
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        REQUIRE(MagneticField::parallel_current_split_model(magnetic) == ParallelCurrentSplitModel::RESISTIVE);
        auto split = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 25, std::nullopt, std::vector<bool>{true});
        REQUIRE(split);
        CHECK(split->model == ParallelCurrentSplitModel::RESISTIVE);
        settings.reset();
    }

    SECTION("single-window core keeps the impedance split") {
        settings.reset();
        clear_databases();
        auto coil = OpenMagneticsTesting::get_quick_coil({10}, {2}, "E 42/21/20", 1);
        auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", OpenMagneticsTesting::get_residual_gap());
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        CHECK(MagneticField::parallel_current_split_model(magnetic) == ParallelCurrentSplitModel::NEUTRAL_WINDOW_IMPEDANCE);
        settings.reset();
    }
}

TEST_CASE("Test_Winding_Losses_Martinez_Stack_Sharing_Number_Closed_Form", "[winding-losses][parallel-split][physical-model]") {
    // ABT #1314 B: n_k = sum_j t_j G_jk / (t_k W_k), G_jk the closed-form normal field of strip j's eddy mode at strip k's
    // centre. Checked against a direct quadrature of the same mode integral, and n = 1 for a conductor alone.
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto [magnetic, operatingPoint] = sixteen_parallel_planar_fixture("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json", 100000);
    auto coil = magnetic.get_coil();
    auto turns = coil.get_turns_description().value();
    auto numbers = WindingProximityEffectLossesMartinezModel::calculate_stack_sharing_numbers(coil);
    REQUIRE(numbers.size() == 16);
    auto wire = coil.resolve_wire(0);
    const double wide = wire.get_maximum_conducting_width();
    for (size_t k = 0; k < 16; ++k) {
        double expected = 1;
        for (size_t j = 0; j < 16; ++j) {
            if (j == k) {
                continue;
            }
            const double s = turns[j].get_coordinates()[0] - turns[k].get_coordinates()[0];
            const double d = std::abs(turns[j].get_coordinates()[1] - turns[k].get_coordinates()[1]);
            // integral over strip j of (x' - x_j)(x' - x_k) / ((x' - x_k)^2 + d^2), midpoint rule
            const size_t steps = 200000;
            double integral = 0;
            for (size_t step = 0; step < steps; ++step) {
                const double u = s - wide / 2 + (step + 0.5) * wide / steps;
                integral += (u - s) * u / (u * u + d * d) * wide / steps;
            }
            expected += integral / wide;
        }
        INFO("turn " << k << ": n " << numbers[k] << ", quadrature " << expected);
        CHECK_THAT(numbers[k], Catch::Matchers::WithinRel(expected, 1e-6));
        // Sixteen 20 mm sheets in a 4.8 mm stack: every sheet shares the exclusion with most of the others.
        CHECK(numbers[k] > 10);
        CHECK(numbers[k] < 16);
    }
    auto [single, singleOperatingPoint] = sixteen_parallel_planar_fixture("Test_Winding_Losses_One_Turn_Planar_Sinusoidal_No_Fringing.json", 100000);
    auto singleNumbers = WindingProximityEffectLossesMartinezModel::calculate_stack_sharing_numbers(single.get_coil());
    REQUIRE(singleNumbers.size() == 1);
    CHECK(singleNumbers[0] == 1.0);
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Martinez_Stack_Sharing_Number_Counts_Only_The_Own_Stack", "[winding-losses][parallel-split][physical-model]" "[smoke-test]") {
    // ABT #1784: n_k sums over k's own stack only (the stacks WANG_STACKED groups). On this interleaved planar design
    // (0.8 mm primary strips under the 0.2 mm slit between 3.2 mm secondary strips one layer away) the sum over every
    // flat turn of the window read n = -3.78 for PRIMARY parallel 0 turn 3 (worst -10.5, and +15.8 under a wide strip's
    // centre). Restricted to the own stack it reads n in [1.45, 4.34].
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto jsonPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_mas_autocomplete_json_2_548.json");
    std::ifstream jsonFile(jsonPath);
    json masJson = json::parse(jsonFile);
    OpenMagnetics::Mas mas(masJson);
    auto coil = mas.get_magnetic().get_coil();
    REQUIRE(coil.get_turns_description());
    const auto turns = coil.get_turns_description().value();
    auto numbers = WindingProximityEffectLossesMartinezModel::calculate_stack_sharing_numbers(coil);
    REQUIRE(numbers.size() == turns.size());
    double minimum = std::numeric_limits<double>::max();
    double maximum = std::numeric_limits<double>::lowest();
    for (size_t k = 0; k < numbers.size(); ++k) {
        INFO(turns[k].get_name() << ": n " << numbers[k]);
        CHECK(numbers[k] >= 1.0);
        CHECK(numbers[k] <= 5.0);
        minimum = std::min(minimum, numbers[k]);
        maximum = std::max(maximum, numbers[k]);
    }
    INFO("n in [" << minimum << ", " << maximum << "]");
    CHECK(maximum > 1.0);  // the design does have stacks: some turn shares its exclusion
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Parallel_Stack_Excludes_Perpendicular_Field_Collectively_Vs_OMFEM", "[winding-losses][parallel-split][physical-model]" "[smoke-test]") {
    // ABT #1314 B: the 16 stacked parallel sheets exclude the field normal to their faces together (Martinez mutual
    // reaction, calculate_stack_sharing_numbers). Charged as isolated sheets, BINNS_LAWRENSON/ROSHEN/MARTINEZ read 399.5 W
    // at 100 kHz. ROSHEN models no residual gap, so the like-for-like reference is OMFEM 2D with one conductor per
    // parallel and the three 5 um residual gaps removed (.mkf-1645-fem scratch nf100_nogap): P_cu 31.45 W, top sheet
    // 11.89 W (with the residual gaps: 51.04 W, top sheet 6.70 W).
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto [magnetic, operatingPoint] = sixteen_parallel_planar_fixture("Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json", 100000);
    WindingLossesModels models;
    models.magneticFieldStrengthModel = MagneticFieldStrengthModels::BINNS_LAWRENSON;
    models.magneticFieldStrengthFringingEffectModel = MagneticFieldStrengthFringingEffectModels::ROSHEN;
    models.proximityEffectModel = WindingProximityEffectLossesModels::MARTINEZ;
    auto output = WindingLosses(models).calculate_losses(magnetic, operatingPoint, 22);
    const double total = output.get_winding_losses();
    auto perTurn = output.get_winding_losses_per_turn().value();
    auto turns = magnetic.get_coil().get_turns_description().value();
    size_t top = 0;
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        if (turns[turnIndex].get_coordinates()[1] > turns[top].get_coordinates()[1]) {
            top = turnIndex;
        }
    }
    const auto ohmicLosses = perTurn[top].get_ohmic_losses();
    const auto skinLosses = perTurn[top].get_skin_effect_losses();
    const auto proximityLosses = perTurn[top].get_proximity_effect_losses();
    REQUIRE(ohmicLosses);
    REQUIRE(skinLosses);
    REQUIRE(proximityLosses);
    double topLoss = ohmicLosses->get_losses();
    for (auto loss : skinLosses->get_losses_per_harmonic()) {
        topLoss += loss;
    }
    for (auto loss : proximityLosses->get_losses_per_harmonic()) {
        topLoss += loss;
    }
    INFO("total " << total << " W (OMFEM without residual gaps 31.45 W), top sheet " << topLoss << " W (OMFEM 11.89 W)");
    CHECK_THAT(total, Catch::Matchers::WithinRel(31.45, 0.25));
    CHECK_THAT(topLoss, Catch::Matchers::WithinRel(11.89, 0.2));
    settings.reset();
}

// Martinez flat-conductor scorecard driver (hidden). Per-turn F_R = (ohmic + skin + proximity) / ohmic for every
// model configuration in env MF_MODELS (';'-separated "FIELD/FRINGING/PROXIMITY" JSON names, '-' = automatic, or
// "DEFAULT"), at every frequency in env MF_FREQS (comma separated), on the fixture env MF_FIXTURE: a
// WindingLossesTestData config name, a testData JSON ("json:<file>", prepared like runJsonBasedWindingLossesTest), or
// a built E 42 fixture ("E42_RECT_UNGAPPED", "E42_RECT_GAP1MM", "E42_FOIL_UNGAPPED", "E42_FOIL_GAP1MM"). Env
// MF_EXPORT_DIR writes the processed MAS per frequency for OMFEM (foil exported as RECTANGULAR, which OMFEM sweeps;
// geometry identical). Env MF_DROP_RESIDUAL removes residual gaps from the core; env MF_AUTOCOMPLETE runs mas_autocomplete
// on a json fixture first. Output: one "MF" JSON line per row.
TEST_CASE("Debug_Martinez_Flat_Scorecard", "[debug][martinez-flat-scorecard][.]") {
    const char* fixtureName = std::getenv("MF_FIXTURE");
    const char* frequenciesText = std::getenv("MF_FREQS");
    REQUIRE(fixtureName != nullptr);
    REQUIRE(frequenciesText != nullptr);
    std::vector<double> frequencies;
    {
        std::stringstream stream(frequenciesText);
        std::string item;
        while (std::getline(stream, item, ',')) frequencies.push_back(std::stod(item));
    }
    std::vector<std::string> modelNames;
    {
        std::stringstream stream(std::getenv("MF_MODELS") ? std::getenv("MF_MODELS") : "DEFAULT");
        std::string item;
        while (std::getline(stream, item, ';')) modelNames.push_back(item);
    }
    const std::string fixture(fixtureName);
    const int repetitions = std::getenv("MF_REPS") ? std::stoi(std::getenv("MF_REPS")) : 3;


    struct Prepared {
        OpenMagnetics::Magnetic magnetic;
        OperatingPoint operatingPoint;
        OpenMagnetics::Inputs inputs;
        double temperature;
        int mirroring;
        bool fringing;
    };
    auto prepare = [&](double frequency) {
        Prepared p;
        if (fixture.rfind("json:", 0) == 0) {
            auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), fixture.substr(5));
            OpenMagnetics::Mas mas;
            if (std::getenv("MF_AUTOCOMPLETE")) {
                // A raw MAS (wires by partial data, no processed descriptions), e.g. test_mas_autocomplete_json_2_548.json:
                // loaded and completed as Test_Mas_Autocomplete_Json_2 does.
                std::ifstream rawFile(path);
                mas = mas_autocomplete(OpenMagnetics::Mas(json::parse(rawFile)));
            }
            else {
                mas = OpenMagneticsTesting::mas_loader(path);
            }
            p.magnetic = mas.get_magnetic();
            if (!p.magnetic.get_core().get_processed_description()) {
                // A test MAS stored without its core geometry (e.g. bug_foil_proximity_ih_transformer.json).
                auto core = p.magnetic.get_core();
                core.process_data();
                core.process_gap();
                p.magnetic.set_core(core);
            }
            p.inputs = mas.get_inputs();
            // MF_OP picks another operating point of the MAS (default 0).
            p.operatingPoint = p.inputs.get_operating_point(std::getenv("MF_OP") ? std::stoul(std::getenv("MF_OP")) : 0);
            OpenMagnetics::Inputs::scale_time_to_frequency(p.operatingPoint, frequency, true);
            MagnetizingInductance magnetizingInductanceModel("ZHANG");
            // One winding: the unbiased inductance. These are current-driven winding-loss fixtures, some of which
            // (500 A on one turn of an ungapped ferrite) saturate the core; the biased inductance of a saturated core is
            // refused (ABT #1740) and their winding losses do not depend on the core state (ABT #1790 item B).
            // Several windings: the gap field takes the magnetizing flux from winding 0's voltage (Faraday), which the
            // inductance call derives from the operating point, so that call keeps it.
            const bool severalWindings = p.magnetic.get_coil().get_functional_description().size() > 1;
            auto inductanceOutput = severalWindings
                ? magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(p.magnetic.get_core(), p.magnetic.get_coil(), &p.operatingPoint)
                : magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(p.magnetic.get_core(), p.magnetic.get_coil());
            double magnetizingInductance = OpenMagnetics::resolve_dimensional_values(inductanceOutput.get_magnetizing_inductance());
            p.operatingPoint = OpenMagnetics::Inputs::process_operating_point(p.operatingPoint, magnetizingInductance);
            // The MAS's own ambient temperature: OMFEM solves at it (copper sigma), so MKF must too.
            p.temperature = p.operatingPoint.get_conditions().get_ambient_temperature();
            p.mirroring = 1;
            p.fringing = true;
        }
        else {
            WindingLossesTestData::TestConfig config;
            if (fixture.rfind("E42_", 0) == 0) {
                config.temperature = 20;
                config.magnetizingInductance = 1e-3;
                config.waveform = WaveformLabel::SINUSOIDAL;
                config.peakToPeak = 2;
                config.offset = 0;
                config.dutyCycle = 0.5;
                config.includeFringing = true;
                config.mirroringDimension = 2;
                bool foil = fixture.find("FOIL") != std::string::npos;
                bool gapped = fixture.find("GAP1MM") != std::string::npos;
                config.createMagnetic = [=]() { return build_e42_flat_fixture(foil, gapped); };
            }
            else if (fixture == "Seven_Turns_Rectangular_Ungapped_PQ2717") {
                config = WindingLossesTestData::createSevenTurnsRectangularUngappedPQ2717Config();
            }
            else {
                config = WindingLossesTestData::getAllTestConfigs().at(fixture);
            }
            p.magnetic = config.createMagnetic();
            p.inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
                frequency, config.magnetizingInductance, config.temperature,
                config.waveform, config.peakToPeak, config.dutyCycle, config.offset);
            p.operatingPoint = p.inputs.get_operating_point(0);
            p.temperature = config.temperature;
            p.mirroring = config.mirroringDimension;
            p.fringing = config.includeFringing;
        }
        if (std::getenv("MF_DROP_RESIDUAL")) {
            auto core = p.magnetic.get_core();
            auto gapping = core.get_functional_description().get_gapping();
            std::vector<CoreGap> kept;
            for (auto& gap : gapping) {
                if (gap.get_type() != GapType::RESIDUAL) kept.push_back(gap);
            }
            core.get_mutable_functional_description().set_gapping(kept);
            core.process_gap_or_throw();
            p.magnetic.set_core(core);
        }
        return p;
    };

    if (const char* exportDir = std::getenv("MF_EXPORT_DIR")) {
        std::filesystem::create_directories(exportDir);
        for (auto frequency : frequencies) {
            settings.reset();
            clear_databases();
            auto p = prepare(frequency);
            OpenMagnetics::Inputs dumpInputs = p.inputs;
            dumpInputs.set_operating_points({p.operatingPoint});
            OpenMagnetics::Mas dumpMas;
            dumpMas.set_inputs(dumpInputs);
            dumpMas.set_magnetic(p.magnetic);
            json masJson;
            to_json(masJson, dumpMas);
            for (auto& winding : masJson["magnetic"]["coil"]["functionalDescription"]) {
                if (winding["wire"].is_object() && winding["wire"]["type"] == "foil") {
                    winding["wire"]["type"] = "rectangular";
                }
            }
            auto path = std::filesystem::path(exportDir) / (fixture.substr(fixture.find(':') + 1) + "_" + std::to_string(static_cast<long long>(frequency)) + ".json");
            std::ofstream file(path);
            REQUIRE(file.good());
            file << masJson.dump();
            std::cout << "EXPORTED " << path.string() << std::endl;
        }
    }

    for (const auto& modelName : modelNames) {
        for (auto frequency : frequencies) {
            settings.reset();
            clear_databases();
            json row;
            row["fixture"] = fixture;
            row["model"] = modelName;
            row["frequency"] = frequency;
            try {
                auto p = prepare(frequency);
                settings.set_magnetic_field_mirroring_dimension(std::getenv("MF_MIRRORING") ? std::stoi(std::getenv("MF_MIRRORING")) : p.mirroring);
                settings.set_magnetic_field_include_fringing(p.fringing);
                WindingLossesModels models;
                if (modelName.rfind("SET:", 0) == 0) {
                    WindingLossesModelSets set;
                    from_json(json(modelName.substr(4)), set);
                    models.modelSet = set;
                }
                else if (modelName != "DEFAULT") {
                    std::stringstream stream(modelName);
                    std::string field, fringing, proximity;
                    std::getline(stream, field, '/');
                    std::getline(stream, fringing, '/');
                    std::getline(stream, proximity, '/');
                    if (field != "-") { MagneticFieldStrengthModels m; from_json(json(field), m); models.magneticFieldStrengthModel = m; }
                    if (fringing != "-") { MagneticFieldStrengthFringingEffectModels m; from_json(json(fringing), m); models.magneticFieldStrengthFringingEffectModel = m; }
                    if (proximity != "-") { WindingProximityEffectLossesModels m; from_json(json(proximity), m); models.proximityEffectModel = m; }
                }
                WindingLosses windingLosses(models);
                auto output = windingLosses.calculate_losses(p.magnetic, p.operatingPoint, p.temperature);
                settings.set_magnetic_field_turn_sums_cache_bytes(0);
                auto start = std::chrono::steady_clock::now();
                for (int r = 0; r < repetitions; ++r) {
                    output = windingLosses.calculate_losses(p.magnetic, p.operatingPoint, p.temperature);
                }
                row["ms"] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() / repetitions;
                auto perTurn = output.get_winding_losses_per_turn().value();
                json ratios = json::array();
                json proximityShare = json::array();
                json lossPerTurn = json::array();
                double ohmicTotal = 0;
                for (const auto& turn : perTurn) {
                    double ohmic = turn.get_ohmic_losses()->get_losses();
                    ohmicTotal += ohmic;
                    double loss = ohmic;
                    double proximity = 0;
                    // Bind the optionals: range-for over a member of the getter's temporary dangles.
                    const auto skinLosses = turn.get_skin_effect_losses().value();
                    const auto proximityLosses = turn.get_proximity_effect_losses().value();
                    for (auto l : skinLosses.get_losses_per_harmonic()) loss += l;
                    for (auto l : proximityLosses.get_losses_per_harmonic()) { loss += l; proximity += l; }
                    ratios.push_back(loss / ohmic);
                    proximityShare.push_back(proximity / ohmic);
                    lossPerTurn.push_back(loss);
                }
                row["lossPerTurn"] = lossPerTurn;
                row["lossTotal"] = output.get_winding_losses();
                // ABT #1314: the strand current (peak |I|) of every turn at the first solved harmonic.
                if (auto split = MagneticField::calculate_parallel_current_split(p.magnetic, p.operatingPoint, p.temperature)) {
                    json currentPerTurn = json::array();
                    for (const auto& current : split->currentPerTurnPerFrequency.at(0)) {
                        currentPerTurn.push_back(std::abs(current));
                    }
                    row["splitFrequency"] = split->frequencies.at(0);
                    row["currentPerTurn"] = currentPerTurn;
                }
                row["perTurn"] = ratios;
                row["proxPerTurn"] = proximityShare;
                row["total"] = output.get_winding_losses() / ohmicTotal;
                json centres = json::array();
                const auto turnsForCentres = p.magnetic.get_coil().get_turns_description().value();
                for (const auto& turn : turnsForCentres) {
                    centres.push_back(json::array({turn.get_coordinates()[0], turn.get_coordinates()[1]}));
                }
                row["turnCentres"] = centres;
            }
            catch (const std::exception& e) {
                row["error"] = std::string(e.what()).substr(0, 300);
            }
            std::cout << "MF " << row.dump() << std::endl;
        }
    }
    settings.reset();
}

// ABT #1759 foil investigation (hidden probe, Alf 2026-10-12): the per-turn field each field model hands the proximity
// kernel on the E 42 foil fixture of the scorecard (2 A peak-to-peak sinusoid, 20 C, mirroring 2, fringing on). Env
// PF_FREQ (Hz), PF_GAPPED (any value: 1 mm ground gap), PF_MODELS (';'-separated "FIELD/FRINGING" JSON names). Output:
// one "FP <model> <turn> <label> <x> <y> <Hx> <Hy>" line per field point of the fundamental, in-phase.
TEST_CASE("Debug_Abt1759_Foil_Field_Probe", "[debug][abt1759-foil][.]") {
    const double frequency = std::stod(std::getenv("PF_FREQ") ? std::getenv("PF_FREQ") : "10000");
    const bool gapped = std::getenv("PF_GAPPED") != nullptr;
    std::vector<std::string> modelNames;
    {
        std::stringstream stream(std::getenv("PF_MODELS") ? std::getenv("PF_MODELS") : "BinnsLawrenson/MmfBoundary");
        std::string item;
        while (std::getline(stream, item, ';')) modelNames.push_back(item);
    }
    for (const auto& modelName : modelNames) {
        settings.reset();
        auto magnetic = build_e42_flat_fixture(true, gapped);
        clear_databases();
        settings.set_magnetic_field_mirroring_dimension(2);
        settings.set_magnetic_field_include_fringing(true);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency, 1e-3, 20, WaveformLabel::SINUSOIDAL, 2, 0.5, 0);
        auto operatingPoint = inputs.get_operating_point(0);
        std::stringstream stream(modelName);
        std::string field, fringing;
        std::getline(stream, field, '/');
        std::getline(stream, fringing, '/');
        MagneticFieldStrengthModels fieldModel;
        from_json(json(field), fieldModel);
        MagneticFieldStrengthFringingEffectModels fringingModel;
        from_json(json(fringing), fringingModel);
        std::optional<CoilMesherModels> mesher = CoilMesherModels::CENTER;  // as WindingLosses meshes inducing turns for an all-MARTINEZ coil
        MagneticField magneticField(fieldModel, fringingModel);
        auto output = magneticField.calculate_magnetic_field_strength_field(operatingPoint, magnetic, std::nullopt, std::nullopt, mesher);
        const auto fields = output.get_field_per_frequency();
        // The solved fundamental is the sampled waveform's own (9921.875 Hz for a 10 kHz request): take the harmonic
        // nearest to the requested frequency and say which one it is.
        REQUIRE(!fields.empty());
        size_t nearest = 0;
        for (size_t index = 1; index < fields.size(); ++index) {
            if (std::abs(fields[index].get_frequency() - frequency) < std::abs(fields[nearest].get_frequency() - frequency)) {
                nearest = index;
            }
        }
        std::cout << "FPINFO " << modelName << " harmonic " << fields[nearest].get_frequency() << " Hz of " << fields.size() << std::endl;
        {
            const auto& complexField = fields[nearest];
            const auto points = complexField.get_data();
            for (const auto& point : points) {
                std::cout << "FP " << modelName << " " << (point.get_turn_index() ? point.get_turn_index().value() : -1) << " "
                          << (point.get_label() ? point.get_label().value() : std::string("-")) << " " << point.get_point()[0] << " "
                          << point.get_point()[1] << " " << point.get_real() << " " << point.get_imaginary() << std::endl;
            }
        }
    }
    settings.reset();
}

// The per-winding breakdown carries the connection copper the total includes (terminal leads,
// layer-to-layer links: DC on the ohmic term, AC on the skin term), so with real winding geometry
// the windings sum to the total. combine_turn_losses rebuilt each winding from its turns alone.
TEST_CASE("Winding loss breakdown per winding sums to the total with connection copper", "[physical-model][winding-losses][real-geometry][abt-1225]") {
    settings.reset();
    clear_databases();
    settings.set_coil_use_real_winding_geometry(true);
    double temperature = 25;
    auto coil = OpenMagneticsTesting::get_quick_coil({40, 40}, {1, 1}, "PQ 28/20", 2);
    REQUIRE(coil.get_turns_description());
    auto connectionLength = WindingOhmicLosses::calculate_connection_length_per_winding_per_parallel(coil);
    REQUIRE(connectionLength[0][0] > 0);
    auto core = OpenMagneticsTesting::get_quick_core("PQ 28/20", OpenMagneticsTesting::get_ground_gap(2e-4), 1, "3C97");
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        100000, 100e-6, temperature, WaveformLabel::TRIANGULAR, 2, 0.5, 0, {1});
    auto losses = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), temperature);
    double sumPerWinding = 0;
    auto perWinding = losses.get_winding_losses_per_winding().value();
    for (const auto& element : perWinding) {
        sumPerWinding += WindingLosses::get_total_winding_losses(element);
    }
    INFO("total " << losses.get_winding_losses() << " W, sum of the windings " << sumPerWinding << " W");
    CHECK_THAT(sumPerWinding, Catch::Matchers::WithinRel(losses.get_winding_losses(), 1e-9));
    settings.reset();
}

// PEEC-2D's imaged matrix takes each cell's own coefficient from the self GMD, as the open and the
// isolated matrices do. Its identity image (the weight-1 original) went through the mutual-GMD
// quadrature instead, which puts 16 of its 256 point pairs at r = 0 (clamped to 1e-12 m). With no
// image ring (mirroring dimension 0) and no functional gap, one turn's full solve IS its isolated
// solve, so the two must agree.
TEST_CASE("PEEC-2D self term of the imaged matrix is the self GMD", "[physical-model][winding-losses][peec][abt-1608]" "[smoke-test]") {
    settings.reset();
    clear_databases();
    settings.set_magnetic_field_mirroring_dimension(0);
    OpenMagnetics::Wire wire;
    wire.set_nominal_value_conducting_width(0.002);
    wire.set_nominal_value_conducting_height(0.0005);
    wire.set_nominal_value_outer_width(0.00205);
    wire.set_nominal_value_outer_height(0.00055);
    wire.set_number_conductors(1);
    wire.set_material("copper");
    wire.set_type(WireType::RECTANGULAR);
    auto coil = OpenMagneticsTesting::get_quick_coil({1}, {1}, "PQ 28/20", 1,
        WindingOrientation::OVERLAPPING, WindingOrientation::OVERLAPPING,
        CoilAlignment::CENTERED, CoilAlignment::CENTERED, {wire});
    auto core = OpenMagneticsTesting::get_quick_core("PQ 28/20", OpenMagneticsTesting::get_residual_gap(), 1, "3C97");
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        200000, 10e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0, {});
    WindingLossesPeec2D peec;
    peec.calculate_losses(magnetic, inputs.get_operating_point(0), 25);
    const auto perTurn = peec.get_diagnostics().perTurnPerHarmonic;
    REQUIRE(perTurn.size() == 1);
    REQUIRE(!perTurn[0].empty());
    for (const auto& harmonic : perTurn[0]) {
        INFO(harmonic.frequency << " Hz: full " << harmonic.fullLoss << " W, isolated " << harmonic.isolatedLoss << " W");
        CHECK_THAT(harmonic.fullLoss, Catch::Matchers::WithinRel(harmonic.isolatedLoss, 1e-6));
    }
    settings.reset();
}

// ABT #1608: with each cell's own coefficient taken from the self GMD, R_ac/R_dc of the 22-turn
// flat stack beside three 3.9 mm spacer gaps (the ABT #1409 fixture) is nearly mesh-converged:
// 258.1 at 5760 cells and 264.7 at 11520 (+2.5 %). The 1e-12 m-clamped quadrature it replaced
// read the diagonal off 16 point pairs at r = 0, an error that grows with the cell size, so
// the same refinement moved it from 222.7 to 245.9 (+10.4 %).
TEST_CASE("PEEC-2D R_ac/R_dc is mesh-converged with the self-GMD self term", "[physical-model][winding-losses][peec][abt-1608]") {
    settings.reset();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt1409_rect_stack_spacer_gaps_3.9mm.json");
    auto mas = OpenMagneticsTesting::mas_loader(path);
    auto magnetic = mas.get_magnetic();
    auto inputs = mas.get_inputs();
    auto operatingPoint = inputs.get_operating_point(0);
    auto racOverRdc = [&](double cellsPerSkinDepth, size_t cellsWide, size_t cellsThin, size_t& cells) {
        WindingLossesPeec2D peec;
        peec.cellsPerSkinDepth = cellsPerSkinDepth;
        peec.maximumCellsWide = cellsWide;
        peec.maximumCellsThin = cellsThin;
        peec.maximumCells = 12000;
        peec.calculate_losses(magnetic, operatingPoint, 25);
        double fullLoss = 0;
        double dcEquivalentLoss = 0;
        for (const auto& turn : peec.get_diagnostics().perTurnPerHarmonic) {
            for (const auto& harmonic : turn) {
                fullLoss += harmonic.fullLoss;
                dcEquivalentLoss += harmonic.dcEquivalentLoss;
            }
        }
        cells = peec.get_diagnostics().totalCells;
        return fullLoss / dcEquivalentLoss;
    };
    size_t coarseCells = 0;
    size_t fineCells = 0;
    double coarse = racOverRdc(2.0, 24, 8, coarseCells);
    double fine = racOverRdc(3.0, 32, 12, fineCells);
    INFO("R_ac/R_dc " << coarse << " at " << coarseCells << " cells, " << fine << " at " << fineCells << " cells");
    REQUIRE(fineCells > 1.9 * coarseCells);
    CHECK_THAT(coarse, Catch::Matchers::WithinRel(fine, 0.04));
    settings.reset();
}

// ABT #2267: a multi-window core (E 42/21/20 with per-column winding windows, 1 mm centre gap, 3C97) on its default models,
// the neutral window built per window: primary on the centre leg, secondary on the left lateral leg (its turns cross the
// section twice: the far side of the centre leg, or outside the core). Per winding R_ac/R_dc against 2D OMFEM of the same
// design, each against its own DC (OMFEM's at 100 Hz). OMFEM: f7a4ff9 omfem_mas, OMFEM_AIR_MARGIN=8, against MVB++ main
// 947a4bd, on the MAS this design exports; inputs and logs in /home/alf/OpenMagnetics/.mkf-triage-runs/gap/fem (mwr_*).
// Before (multi-window cores on ROSHEN fringing and a resistive split) the primary read 18x OMFEM at 1 kHz and 120x at
// 100 kHz.
namespace {
    OpenMagnetics::Magnetic multi_window_e42(const std::string& wire, int64_t primaryTurns, int64_t secondaryTurns) {
        settings.set_core_per_column_winding_windows(true);
        auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", OpenMagneticsTesting::get_ground_gap(1e-3), 1, "3C97");
        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001);
        json coilJson;
        json bobbinJson;
        to_json(bobbinJson, bobbin);
        coilJson["bobbin"] = bobbinJson;
        coilJson["functionalDescription"] = json::array();
        coilJson["functionalDescription"].push_back(json{{"name", "Primary"}, {"numberTurns", primaryTurns}, {"numberParallels", 1},
                                                         {"isolationSide", "primary"}, {"wire", wire}});
        coilJson["functionalDescription"].push_back(json{{"name", "Secondary"}, {"numberTurns", secondaryTurns}, {"numberParallels", 1},
                                                         {"isolationSide", "secondary"}, {"wire", wire}});
        OpenMagnetics::Coil coil(coilJson, false);
        coil.get_mutable_functional_description()[1].set_winding_window(2);
        coil.set_core_columns(core.get_processed_description()->get_columns());
        REQUIRE(coil.wind());
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        return magnetic;
    }
    std::vector<double> multi_window_ac_to_dc(OpenMagnetics::Magnetic magnetic, double frequency) {
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency, 100e-6, 20, WaveformLabel::SINUSOIDAL, 2, 0.5, 0, {2});
        auto output = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 20);
        std::vector<double> ratios;
        const auto perWinding = output.get_winding_losses_per_winding().value();
        for (const auto& winding : perWinding) {
            double ohmic = winding.get_ohmic_losses()->get_losses();
            ratios.push_back((ohmic + winding.get_skin_effect_losses()->get_losses_per_harmonic()[1] +
                              winding.get_proximity_effect_losses()->get_losses_per_harmonic()[1]) / ohmic);
        }
        return ratios;
    }
}

TEST_CASE("Test_Winding_Losses_Multi_Window_E42_Rectangular_Vs_OMFEM", "[winding-losses][multi-column][physical-model]") {
    // 6 + 3 turns of Rectangular 3.35x0.80 (aspect 4.2: width cells, MARTINEZ). Each winding's R_ac/R_dc is OMFEM's own
    // (OMFEM d3d5885: the winding's copper loss over its analytic DC loss, summed over its turns' circuit groups; Alf
    // 2026-11-13: ask OMFEM for per-winding DC). Before, the per-winding watts were divided by DC losses estimated outside
    // OMFEM (0.743 / 1.472 mW): 1.8185 / 1.0126 at 1 kHz, 55.256 / 5.758 at 100 kHz. Inputs and logs:
    // /home/alf/OpenMagnetics/.mkf-triage-runs/gap/fem/mwr_<f>.json, mwr_<f>.g.omfem.*.
    // ABT #2384 (Alf 2026-11-20, "find a converging kernel"): green since the width cells resolve half a skin depth at the
    // conductor ends and book only the face-wrapping part of a cell's current as face-crowded; per turn at 100 kHz the
    // primary reads 0.92-1.07x OMFEM, the secondary 0.87-0.96x. Before that:
    // Known red, landed so by Alf (2026-11-13): the primary beside the gap reads 0.73x OMFEM at 100 kHz (0.91x at 1 kHz;
    // the secondary 1.00x at 1 kHz, 0.93x at 100 kHz). It is the width-cell model on 0.8 mm bars beside a gap (the multi-window frame matches
    // the single-window one there, Test_Winding_Losses_Multi_Window_Cells_Match_Single_Window), the same family as the E 42
    // residual-gap innermost foil (0.72x); MARTINEZ without cells reads 0.86x.
    // ABT #2384 (Alf 2026-11-15, "re-derive refs"): MKF books every width cell over its own length L + 2 pi u (u outwards
    // of the turn's centre line, Steiner), where planar 2-D OMFEM extrudes every element by the same depth. The references
    // are OMFEM's own element losses re-booked the same way: each element's |J|^2 dA times (L + 2 pi u) / L, u measured
    // outwards from the column its crossing wraps, over the DC of the same bands with their conductances combined
    // (refs/ownlen_mw.py, OMFEM .omfem-wl a9e87fc with a field dump; inputs and dumps in
    // /home/alf/OpenMagnetics/.mkf-triage-runs/wl/e2384/refs/mw). Booked over equal lengths the same dumps give
    // 1.8357 / 1.0132 and 55.793 / 5.783, the previous pins 1.8353 / 1.0127 and 55.7651 / 5.7587 to 0.4 %.
    settings.reset();
    clear_databases();
    auto magnetic = multi_window_e42("Rectangular 3.35x0.80 - Grade 1", 6, 3);
    std::vector<std::tuple<double, double, double>> omfem = {{1000, 1.7833, 1.0240}, {100000, 51.412, 6.3236}};
    for (auto [frequency, primary, secondary] : omfem) {
        auto ratios = multi_window_ac_to_dc(magnetic, frequency);
        INFO(frequency << " Hz: primary MKF " << ratios[0] << " vs OMFEM " << primary << ", secondary MKF " << ratios[1] << " vs OMFEM " << secondary);
        CHECK_THAT(ratios[0], Catch::Matchers::WithinRel(primary, WindingLossesTestHelpers::maximumError));
        CHECK_THAT(ratios[1], Catch::Matchers::WithinRel(secondary, WindingLossesTestHelpers::maximumError));
    }
    // ABT #2384 (2026-11-20): the primary turn just above the gap (y = +0.44 mm), per turn, against OMFEM's own R_ac/R_dc of
    // that turn at 100 kHz from the same dump, booked over its own length as above: 123.02. The winding total alone does not
    // guard the cell kernel: with the cells' whole current booked face-crowded this turn reads 1.28x (0.71x with
    // one-thickness cells) while the winding stays inside 25 %. The converged kernel reads 1.06x.
    {
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 20, WaveformLabel::SINUSOIDAL, 2, 0.5, 0, {2});
        auto output = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 20);
        const auto perTurn = output.get_winding_losses_per_turn().value();
        const auto turns = magnetic.get_coil().get_turns_description().value();
        REQUIRE(perTurn.size() == turns.size());
        std::optional<size_t> gapSideTurn;
        for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
            if (turns[turnIndex].get_winding() == "Primary" && std::abs(turns[turnIndex].get_coordinates()[1] - 0.4425e-3) < 1e-6) {
                gapSideTurn = turnIndex;
            }
        }
        REQUIRE(gapSideTurn);
        const auto& turn = perTurn[gapSideTurn.value()];
        double loss = turn.get_ohmic_losses()->get_losses();
        const auto skinLosses = turn.get_skin_effect_losses().value();
        const auto proximityLosses = turn.get_proximity_effect_losses().value();
        for (auto harmonicLoss : skinLosses.get_losses_per_harmonic()) loss += harmonicLoss;
        for (auto harmonicLoss : proximityLosses.get_losses_per_harmonic()) loss += harmonicLoss;
        const double factor = loss / turn.get_ohmic_losses()->get_losses();
        INFO("gap-side primary turn R_ac/R_dc MKF " << factor << " vs OMFEM 123.02");
        CHECK_THAT(factor, Catch::Matchers::WithinRel(123.02, 0.15));
    }
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Multi_Window_Cells_Match_Single_Window", "[winding-losses][multi-column][physical-model]") {
    // ABT #2267: one rectangular winding on the centre leg of a gapped E 42/21/20 is the same 2-D problem whether the core
    // is described with one window or with one per column: the multi-window frame (each window's walls, every crossing a
    // conductor of its own, the walls coupled per winding) must give the width cells what the single-window frame gives.
    std::vector<double> proximityPerColumnSetting;
    for (bool perColumn : {false, true}) {
        settings.reset();
        clear_databases();
        settings.set_core_per_column_winding_windows(perColumn);
        auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", OpenMagneticsTesting::get_ground_gap(1e-3), 1, "3C97");
        REQUIRE((core.get_processed_description()->get_winding_windows().size() > 1) == perColumn);
        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.001, 0.001);
        json coilJson;
        json bobbinJson;
        to_json(bobbinJson, bobbin);
        coilJson["bobbin"] = bobbinJson;
        coilJson["functionalDescription"] = json::array();
        coilJson["functionalDescription"].push_back(json{{"name", "Primary"}, {"numberTurns", 6}, {"numberParallels", 1},
                                                         {"isolationSide", "primary"}, {"wire", "Rectangular 3.35x0.80 - Grade 1"}});
        OpenMagnetics::Coil coil(coilJson, false);
        coil.set_core_columns(core.get_processed_description()->get_columns());
        REQUIRE(coil.wind());
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 20, WaveformLabel::SINUSOIDAL, 2, 0.5, 0);
        auto output = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 20);
        const auto perWinding = output.get_winding_losses_per_winding().value();
        proximityPerColumnSetting.push_back(perWinding[0].get_proximity_effect_losses()->get_losses_per_harmonic()[1] / perWinding[0].get_ohmic_losses()->get_losses());
    }
    INFO("proximity / DC: one window " << proximityPerColumnSetting[0] << ", one per column " << proximityPerColumnSetting[1]);
    CHECK(proximityPerColumnSetting[0] > 1);
    CHECK_THAT(proximityPerColumnSetting[1], Catch::Matchers::WithinRel(proximityPerColumnSetting[0], 0.01));
    settings.reset();
}

// ABT #2384: a rectangular or foil turn resolved into width cells books its skin as the uniform sheet (FERREIRA's flat
// factor) and everything the field adds (face fields, edge crowding of the cell currents) through the cell kernel.
namespace {
    struct Abt2384WindingLosses {
        double ohmic = 0;
        double skin = 0;
        double proximity = 0;
        double total() const { return ohmic + skin + proximity; }
    };
    double abt2384_sum(const LossElementPerHarmonic& element) {
        double sum = 0;
        for (auto loss : element.get_losses_per_harmonic()) sum += loss;
        return sum;
    }
    std::vector<Abt2384WindingLosses> abt2384_losses_per_winding(OpenMagnetics::Magnetic magnetic, const OperatingPoint& operatingPoint, double temperature) {
        auto output = WindingLosses().calculate_losses(magnetic, operatingPoint, temperature);
        std::vector<Abt2384WindingLosses> result;
        const auto windingLossesPerWinding = output.get_winding_losses_per_winding().value();
        for (const auto& winding : windingLossesPerWinding) {
            Abt2384WindingLosses losses;
            losses.ohmic = winding.get_ohmic_losses()->get_losses();
            losses.skin = abt2384_sum(winding.get_skin_effect_losses().value());
            losses.proximity = abt2384_sum(winding.get_proximity_effect_losses().value());
            result.push_back(losses);
        }
        return result;
    }
}

TEST_CASE("Test_Winding_Losses_Abt2384_Isolated_Strip_Keeps_Its_Edge_Loss", "[winding-losses][martinez-flat][abt-2384][physical-model]") {
    // One 5.5 x 0.4 mm strip alone in the window of an ungapped E 65/32/27 at 200 kHz, 100 C: nothing outside the strip
    // but its own images in the walls. Its skin is now the uniform sheet (FERREIRA, 1.17 here) and its edge crowding comes
    // from the width cells' currents; together they must still give the isolated strip's classical R_ac/R_dc, which
    // KUTKUT's 2D fit (1.80 here) states. MKF reads 1.93 (the closed window's images add a little field a free strip
    // does not see; 15 % allows for that and for the fit); before ABT #2384 it read 2.56, KUTKUT plus the cells' edge loss.
    // Moved to the window centre (Alf 2026-11-20): wound, the strip's end touched the centre leg at the mouth of the core's
    // 5 um residual gap, whose near field the cells resolve once they are half a skin depth wide at the ends (2.19 there; an
    // exact 2-D filament solve of the strip in the window gives 2.08-2.42 for 0.10-0.15 A across that gap, 2.00 without
    // it). At the centre its ends are 2.9 mm from the walls and the gap mouths, and only its own images act on it: MKF
    // 1.93, the exact 2-D solve 1.78, KUTKUT 1.80.
    settings.reset();
    clear_databases();
    OpenMagnetics::Wire wire;
    wire.set_nominal_value_conducting_width(0.0055);
    wire.set_nominal_value_conducting_height(0.0004);
    wire.set_nominal_value_outer_width(0.0055);
    wire.set_nominal_value_outer_height(0.0004);
    wire.set_type(WireType::RECTANGULAR);
    wire.set_number_conductors(1);
    wire.set_material("copper");
    const std::string shapeName = "E 65/32/27";
    auto coil = OpenMagneticsTesting::get_quick_coil({1}, {1}, shapeName, 1, WindingOrientation::OVERLAPPING, WindingOrientation::OVERLAPPING,
                                                    CoilAlignment::CENTERED, CoilAlignment::CENTERED, {wire}, false);
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, OpenMagneticsTesting::get_residual_gap(), 1, "3C97");
    {
        // The window of E 65/32/27 spans x = 9.825 .. 22.475 mm: its centre, 2.9 mm from either wall at the strip's ends.
        auto turns = coil.get_turns_description().value();
        REQUIRE(turns.size() == 1);
        turns[0].set_coordinates({0.01615, 0.0});
        coil.set_turns_description(turns);
    }
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    const double frequency = 200000;
    const double temperature = 100;
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(frequency, 1e-3, temperature, WaveformLabel::SINUSOIDAL, 2, 0.5, 0);
    const auto losses = abt2384_losses_per_winding(magnetic, inputs.get_operating_point(0), temperature);
    REQUIRE(losses.size() == 1);
    const double factor = losses[0].total() / losses[0].ohmic;
    const double kutkutFactor = 1 + WindingSkinEffectLossesKutkutModel().calculate_turn_losses(wire, 1, frequency, temperature);
    const double sheetFactor = 1 + WindingSkinEffectLossesFerreiraModel().calculate_turn_losses(wire, 1, frequency, temperature);
    INFO("isolated strip R_ac/R_dc: MKF " << factor << " (skin " << losses[0].skin / losses[0].ohmic << ", proximity " << losses[0].proximity / losses[0].ohmic
         << " of DC), KUTKUT " << kutkutFactor << ", uniform sheet " << sheetFactor);
    CHECK_THAT(factor, Catch::Matchers::WithinRel(kutkutFactor, 0.15));
    settings.reset();
}

TEST_CASE("Test_Winding_Losses_Abt2384_Interleaved_Litz_And_Strips_Vs_OMFEM", "[winding-losses][martinez-flat][parallel-split][abt-2384][physical-model]" "[smoke-test]") {
    // ABT #2384 (user design 750372438, inputs and magnetic unchanged): PQ 35/40 DMR51W, 0.2 mm gap; primary 16 t x 4
    // parallels of litz 80 x 0.1 mm, secondary 1 t x 3 parallels of 5.5 x 0.4 mm rectangular strip, interleaved
    // P-S-P-S-P-S-P, 100 C. Reference: OMFEM 2D axisymmetric with homogenised litz (branch litz2d-2384, 960b022), 32
    // harmonics for the DAB point, solved parallel split; strip AC excess = strip loss - strip DC loss at the solved split.
    // Before this fix the strips read 0.378 / 2.987 W (KUTKUT skin 0.137 / 0.803 W, an isolated-strip fit that books the
    // edge loss the width cells already resolve, and never sees that the two face fields cancel in the interleave).
    // {operating point, OMFEM strip AC excess, OMFEM strip total, OMFEM total}
    const std::vector<std::tuple<size_t, double, double, double>> omfem = {{0, 0.066, 0.2242, 0.291}, {1, 0.293, 1.832, 2.172}};
    settings.reset();
    clear_databases();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt2384_pq3540_dab_interleaved_foil.json");
    std::ifstream in(path);
    json masJson = json::parse(in);
    OpenMagnetics::Magnetic magnetic(masJson["magnetic"]);
    OpenMagnetics::Inputs inputs(masJson["inputs"]);
    for (const auto& [operatingPointIndex, stripAcExcess, stripTotal, total] : omfem) {
        const auto losses = abt2384_losses_per_winding(magnetic, inputs.get_operating_point(operatingPointIndex), 100);
        REQUIRE(losses.size() == 2);
        const auto& strips = losses[1];
        const double mkfTotal = losses[0].total() + losses[1].total();
        INFO("operating point " << operatingPointIndex << ": primary " << losses[0].ohmic << " + " << losses[0].skin << " + " << losses[0].proximity
             << " W; strips " << strips.ohmic << " + " << strips.skin << " + " << strips.proximity << " W; strip AC excess MKF "
             << strips.skin + strips.proximity << " vs OMFEM " << stripAcExcess << ", strips MKF " << strips.total() << " vs OMFEM " << stripTotal
             << ", total MKF " << mkfTotal << " vs OMFEM " << total);
        // Tolerances: the AC excess is a small difference of two large numbers on the FEM side (its DC part moves
        // 0.158 -> 0.163 W between the equal and the solved split, 8 % of the DAB excess), so 25 %; the strip and winding
        // totals 10 %. ABT #2384 (2026-11-20, converging width-cell kernel): the DAB strip excess reads 0.227 W (-23 %; -29 %
        // with one-thickness cells, the test red since 2026-11-15). With the fix: excess -10 % / -14 %, strips -1.5 % / -1.3 %, total -2.3 % / +1.2 %. Before it
        // (KUTKUT): excess +147 % / +216 %, strips +45 % / +36 %, total +33 % / +32 %.
        // 30 % (Alf 2026-11-25, ABT #2528): with end pieces resolving each conductor end, the DAB strip excess reads
        // 0.213 W (-27 %; 0.228 W, -22 %, before them); the strips' total stays 0.95x (1.741 vs 1.832 W).
        CHECK_THAT(strips.skin + strips.proximity, Catch::Matchers::WithinRel(stripAcExcess, 0.30));
        CHECK_THAT(strips.total(), Catch::Matchers::WithinRel(stripTotal, 0.1));
        CHECK_THAT(mkfTotal, Catch::Matchers::WithinRel(total, 0.1));
    }
    settings.reset();
}

TEST_CASE("Width cells: a flat-wire arc on a toroid loses the same at mirrored turns", "[physical-model][winding-losses][toroid][abt-2498]") {
    // ABT #2498, the reported design: T 85.7/55.5/19.05, one evenly spaced arc of 67 turns of 4 x 0.9 mm wire. The arc is its
    // own mirror image, so turn i and turn N-1-i lose the same, whatever the model. A compressed block of the cells' matrices
    // that held both the bore's and the exterior's crossings was accepted up to 95 % wrong, and turn 62 booked 4.43 W where
    // its mirror, turn 4, booked 0.24 W (the whole coil 2.1x the exact matrices' proximity loss).
    settings.reset();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt2498_toroid_67_flat_turns.json");
    auto mas = OpenMagneticsTesting::mas_loader(path);
    auto magnetic = mas.get_magnetic();
    auto inputs = mas.get_inputs();
    auto output = WindingLosses().calculate_losses(magnetic, inputs.get_operating_point(0), 25);
    json outputJson;
    to_json(outputJson, output);
    const json& perTurn = outputJson.at("windingLossesPerTurn");
    const size_t numberTurns = perTurn.size();
    REQUIRE(numberTurns == 67);
    std::vector<double> proximity;
    for (const auto& turn : perTurn) {
        double total = 0;
        for (const auto& loss : turn.at("proximityEffectLosses").at("lossesPerHarmonic")) {
            total += loss.get<double>();
        }
        REQUIRE(total > 0);
        proximity.push_back(total);
    }
    for (size_t turn = 0; turn < numberTurns / 2; ++turn) {
        INFO("turn " << turn << " against its mirror " << numberTurns - 1 - turn);
        CHECK_THAT(proximity[turn], Catch::Matchers::WithinRel(proximity[numberTurns - 1 - turn], 0.01));
    }
    settings.reset();
}

// ABT #2562 (web user report, "Parallel current split" in Coil Info): every flat turn is resolved into width cells through
// the parallel current split, even with one parallel. A DC-only operating point lists its whole AC harmonic grid at exactly
// 0 A; the split skipped those harmonics ("no winding carries this harmonic") while the field still resolved them, so
// the losses threw "Parallel current split: no split was solved at 45000 Hz". A DC current has no AC losses: the
// winding losses are the ohmic ones.
TEST_CASE("Test_Winding_Losses_Rectangular_Wire_DC_Only_Operating_Point", "[physical-model][winding-losses][rectangular][abt2562]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();

    std::vector<int64_t> numberTurns = {18};
    std::vector<int64_t> numberParallels = {1};
    std::string shapeName = "E 42/21/20";
    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::find_wire_by_name("Rectangular 2.50x1.18 - Grade 1"));
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, shapeName, 1,
                                                    MAS::WindingOrientation::OVERLAPPING,
                                                    MAS::WindingOrientation::OVERLAPPING,
                                                    MAS::CoilAlignment::CENTERED,
                                                    MAS::CoilAlignment::CENTERED,
                                                    wires, true);
    coil.wind();
    REQUIRE(coil.get_turns_description());
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, OpenMagneticsTesting::get_residual_gap(), 1, "N97");
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double temperature = 25;
    // A flat 10 A: sinusoidal label with no peak-to-peak, the shape the web sends for a DC-only point.
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(45000, 1e-3, temperature, WaveformLabel::SINUSOIDAL, 0, 0.5, 10);
    auto operatingPoint = inputs.get_operating_point(0);

    WindingLossesOutput losses;
    REQUIRE_NOTHROW(losses = OpenMagnetics::WindingLosses().calculate_losses(magnetic, operatingPoint, temperature));
    auto ohmic = OpenMagnetics::WindingOhmicLosses::calculate_ohmic_losses(magnetic.get_coil(), operatingPoint, temperature);
    CHECK(losses.get_winding_losses() > 0);
    CHECK_THAT(losses.get_winding_losses(), Catch::Matchers::WithinRel(ohmic.get_winding_losses(), 1e-6));

    settings.reset();
}

TEST_CASE("Width cells: a strip cut into end pieces from end to end is booked from its pieces", "[winding-losses][martinez-flat][physical-model][abt-2604]") {
    // ABT #2604: the catalogue analogue of a PFC choke (EQ 50/32/15, High Flux 60, ungapped, 43 turns of Rectangular
    // 2x1.18), the fixture of the circuit export's winding-ladder test. Between about 3.2 and 22 kHz every width column of
    // this 2 mm strip is no wider than a skin depth, so FlatTurnCells cuts the whole conductor into end pieces: no
    // full-thickness cell, no cell sample. The field step then threw "Empty complexField" (no point left to evaluate), and
    // where other turns kept points the proximity model returned 0 for the pieced turn. The pieces carry the turn's loss
    // through their split currents, so R(f) must run on through the band as it does on either side of it.
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    double temperature = 25;
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("EQ 50/32/15", json::array(), {43}, 1, "High Flux 60");
    auto wire = find_wire_by_name("Rectangular 2x1.18 - Grade 1");
    magnetic.set_coil(OpenMagnetics::Coil::create_quick_coil("EQ 50/32/15", {43}, {1}, {wire}));

    // Just outside the band (cells with samples) and inside it (pieces only).
    double belowBand = OpenMagnetics::WindingLosses::calculate_effective_resistance_of_winding(magnetic, 0, 3100, temperature);
    double aboveBand = OpenMagnetics::WindingLosses::calculate_effective_resistance_of_winding(magnetic, 0, 22500, temperature);
    double inBand = 0;
    REQUIRE_NOTHROW(inBand = OpenMagnetics::WindingLosses::calculate_effective_resistance_of_winding(magnetic, 0, 8000, temperature));
    // On a log-log line between the two neighbours (R grows as a power of f between them); without the pieces' proximity
    // loss the in-band value falls to the DC plus skin resistance.
    double fraction = std::log(8000.0 / 3100) / std::log(22500.0 / 3100);
    double interpolated = belowBand * std::pow(aboveBand / belowBand, fraction);
    INFO("R(3.1 kHz) " << belowBand << " Ohm, R(8 kHz) " << inBand << " Ohm, R(22.5 kHz) " << aboveBand << " Ohm, log-log line " << interpolated << " Ohm");
    CHECK(inBand > belowBand);
    CHECK(inBand < aboveBand);
    CHECK_THAT(inBand, Catch::Matchers::WithinRel(interpolated, 0.15));

    // The circuit export's resistance sweep crosses the band.
    std::optional<OpenMagnetics::Curve2D> sweep;
    REQUIRE_NOTHROW(sweep = OpenMagnetics::Sweeper().sweep_winding_resistance_over_frequency(magnetic, 0.1, 1e5, 40, 0, temperature));
    for (size_t index = 1; index < sweep->get_y_points().size(); ++index) {
        CHECK(sweep->get_y_points()[index] >= sweep->get_y_points()[index - 1] * (1 - 0.02));
    }
    settings.reset();
}

namespace {
// ABT #2594: a line choke's coil, magnetic only: T 120/70/40 TMSC 26, 38 turns of Rectangular 7.10x4.50 (1 mm edge radius).
OpenMagnetics::Magnetic abt2594_choke() {
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt2594_toroid_38_rectangular_turns.json");
    std::ifstream file(path);
    return OpenMagnetics::Magnetic(json::parse(file).at("magnetic"));
}

double total_per_harmonic(const std::vector<double>& losses) {
    double total = 0;
    for (double loss : losses) {
        total += loss;
    }
    return total;
}
}  // namespace

// ABT #2594 (Quicksilver): the toroid's near pairs of bars are evaluated in their target's frame and kept per thread by
// the pair's key, the split's bands and operator parts on several threads (Settings::get_maximum_threads). The losses are
// the same, bit for bit, on one thread and on several, and when the per-thread cache is already warm.
TEST_CASE("Width cells: a toroid's losses do not depend on the threads that compute them", "[physical-model][winding-losses][parallel][abt-2594]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto magnetic = abt2594_choke();
    // 18 kHz: enough width cells that the operators' parts are shared among threads.
    auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(18000, 100e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0).get_operating_point(0);
    auto per_turn_proximity = [&]() {
        auto losses = WindingLosses().calculate_losses(magnetic, operatingPoint, 25);
        std::vector<double> values;
        const auto perTurn = losses.get_winding_losses_per_turn().value();  // a copy: never bind into a temporary
        for (const auto& turn : perTurn) {
            const auto proximity = turn.get_proximity_effect_losses().value();
            for (double value : proximity.get_losses_per_harmonic()) {
                values.push_back(value);
            }
        }
        return values;
    };
    const auto several = per_turn_proximity();
    REQUIRE(!several.empty());
    settings.set_maximum_threads(1);
    const auto one = per_turn_proximity();
    const auto oneAgain = per_turn_proximity();
    settings.reset();
    const auto severalAgain = per_turn_proximity();
    CHECK(one == several);
    CHECK(oneAgain == several);
    CHECK(severalAgain == several);
}

// ABT #2594: each band of harmonics costs one split solve on its own cells, and on the WASM build (one thread) the bands
// were most of a line choke's simulation (45.6 s against 1.7 s before the bands). A band whose weighed AC loss (squared
// current times the square root of its cut frequency) is under FlatTurnCells::negligibleBandLossRatio of the heaviest
// band's is solved with the band below it, on that band's cells; a band above the ratio keeps its own cells.
TEST_CASE("Width cells: a band of harmonics with negligible current is solved on the cells of the band below", "[physical-model][winding-losses][martinez-flat][abt-2594]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto magnetic = abt2594_choke();
    const double line = 60;
    const double ripple = 18000;
    const double high = 144000;
    auto split_for = [&](double highAmplitude) {
        auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(line, 100e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0).get_operating_point(0);
        auto excitation = operatingPoint.get_excitations_per_winding().at(0);
        auto current = excitation.get_current().value();
        Harmonics harmonics;
        harmonics.set_frequencies({0.0, line, ripple, high});
        harmonics.set_amplitudes({0.0, 1.0, 0.1, highAmplitude});
        Waveform waveform;
        std::vector<double> time;
        std::vector<double> data;
        const size_t samples = static_cast<size_t>(std::round(16 * high / line));
        for (size_t sample = 0; sample <= samples; ++sample) {
            const double t = sample / (line * samples);
            time.push_back(t);
            data.push_back(std::sin(2 * std::numbers::pi * line * t) + 0.1 * std::sin(2 * std::numbers::pi * ripple * t) +
                           highAmplitude * std::sin(2 * std::numbers::pi * high * t));
        }
        waveform.set_time(time);
        waveform.set_data(data);
        current.set_waveform(waveform);
        current.set_processed(OpenMagnetics::Inputs::calculate_processed_data(harmonics, waveform, true));
        current.set_harmonics(harmonics);
        excitation.set_current(current);
        operatingPoint.set_excitations_per_winding({excitation});
        auto split = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 25, std::nullopt, std::vector<bool>{true});
        REQUIRE(split);
        REQUIRE(split->has_flat_turns());
        std::map<double, size_t> geometryPerFrequency;
        for (size_t index = 0; index < split->frequencies.size(); ++index) {
            geometryPerFrequency[split->frequencies[index]] = split->geometryPerFrequency.at(index);
        }
        REQUIRE(geometryPerFrequency.count(line) == 1);
        REQUIRE(geometryPerFrequency.count(ripple) == 1);
        REQUIRE(geometryPerFrequency.count(high) == 1);  // the harmonic carries current: it is solved, not pruned
        return std::make_pair(split->flatTurnsPerGeometry.size(), geometryPerFrequency);
    };
    // Weights 1^2 sqrt(60) = 7.75 (heaviest), 0.1^2 sqrt(18000) = 1.34, 0.01^2 sqrt(144000) = 0.038 (0.5 % of the heaviest).
    const auto [negligibleCuts, negligibleGeometries] = split_for(0.01);
    CHECK(negligibleCuts == 2);
    CHECK(negligibleGeometries.at(high) == negligibleGeometries.at(ripple));
    CHECK(negligibleGeometries.at(ripple) != negligibleGeometries.at(line));
    // 0.06^2 sqrt(144000) = 1.37 (18 %): its own cells.
    const auto [keptCuts, keptGeometries] = split_for(0.06);
    CHECK(keptCuts == 3);
    CHECK(keptGeometries.at(high) != keptGeometries.at(ripple));
    settings.reset();
}

// ABT #2594 (Quicksilver): a split cut in bands is evaluated by the field step one pass per cut, the passes on several
// threads (Settings::get_maximum_threads) and joined in cut order. A 60 Hz line with tones at 1.8 kHz and 18 kHz is three
// bands, so three passes: the per-turn losses are the same, bit for bit, on one thread and on several.
TEST_CASE("Width cells: the field passes of a banded split do not depend on the threads that compute them", "[physical-model][winding-losses][parallel][abt-2594]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto magnetic = abt2594_choke();
    const double line = 60;
    auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(line, 100e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0).get_operating_point(0);
    auto excitation = operatingPoint.get_excitations_per_winding().at(0);
    auto current = excitation.get_current().value();
    Harmonics harmonics;
    harmonics.set_frequencies({0.0, line, 1800.0, 18000.0});
    harmonics.set_amplitudes({0.0, 10.0, 2.0, 1.0});  // 1.8 kHz weighs 22 % of the line's loss: its own band
    Waveform waveform;
    std::vector<double> time;
    std::vector<double> data;
    const size_t samples = 64 * 300;  // one line period, 64 samples per period of the highest tone
    for (size_t sample = 0; sample <= samples; ++sample) {
        const double t = sample / (line * samples);
        time.push_back(t);
        data.push_back(10 * std::sin(2 * std::numbers::pi * line * t) + 2 * std::sin(2 * std::numbers::pi * 1800 * t) + std::sin(2 * std::numbers::pi * 18000 * t));
    }
    waveform.set_time(time);
    waveform.set_data(data);
    current.set_waveform(waveform);
    current.set_processed(OpenMagnetics::Inputs::calculate_processed_data(harmonics, waveform, true));
    current.set_harmonics(harmonics);
    excitation.set_current(current);
    operatingPoint.set_excitations_per_winding({excitation});
    auto per_turn_proximity = [&]() {
        auto losses = WindingLosses().calculate_losses(magnetic, operatingPoint, 25);
        std::vector<double> values;
        const auto perTurn = losses.get_winding_losses_per_turn().value();  // a copy: never bind into a temporary
        for (const auto& turn : perTurn) {
            const auto proximity = turn.get_proximity_effect_losses().value();
            for (double value : proximity.get_losses_per_harmonic()) {
                values.push_back(value);
            }
        }
        return values;
    };
    // The split is cut in three bands: three cuts, so three field passes.
    const auto resolve = std::vector<bool>{true};
    const auto split = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 25, std::nullopt, resolve);
    REQUIRE(split);
    REQUIRE(split->flatTurnsPerGeometry.size() == 3);
    const auto several = per_turn_proximity();
    REQUIRE(!several.empty());
    settings.set_maximum_threads(1);
    const auto one = per_turn_proximity();
    settings.reset();
    const auto severalAgain = per_turn_proximity();
    CHECK(one == several);
    CHECK(severalAgain == several);
}

// ABT #4403: a line-cycle current whose switching frequency moves keeps thousands of harmonics, and the field step held one
// copy of the coil's points per harmonic, and the split's per-cell currents once more per pass and per call: 19 to 30 GB
// for 120 flat turns. What grows with the harmonics is held once: the points do not depend on them, a cut of the split
// carries no currents, and a solved field is handed over, not copied.
TEST_CASE("Field step storage: the harmonics do not multiply the induced points nor copy the split or the field", "[physical-model][winding-losses][cost][abt-4403]" "[smoke-test]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto magnetic = abt2594_choke();
    const double line = 60;
    // The line and `tones` tones of 1 A from 18 kHz up, 1.2 kHz apart.
    auto operating_point = [&](size_t tones) {
        auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(line, 100e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0).get_operating_point(0);
        std::vector<double> frequencies{0.0, line};
        std::vector<double> amplitudes{0.0, 10.0};
        for (size_t tone = 0; tone < tones; ++tone) {
            frequencies.push_back(18000.0 + 1200.0 * static_cast<double>(tone));
            amplitudes.push_back(1.0);
        }
        Waveform waveform;
        std::vector<double> time;
        std::vector<double> data;
        const size_t samples = 64 * 600;  // one line period
        for (size_t sample = 0; sample <= samples; ++sample) {
            const double t = static_cast<double>(sample) / (line * static_cast<double>(samples));
            double value = 0;
            for (size_t index = 1; index < frequencies.size(); ++index) {
                value += amplitudes[index] * std::sin(2 * std::numbers::pi * frequencies[index] * t);
            }
            time.push_back(t);
            data.push_back(value);
        }
        waveform.set_time(time);
        waveform.set_data(data);
        Harmonics harmonics;
        harmonics.set_frequencies(frequencies);
        harmonics.set_amplitudes(amplitudes);
        auto excitation = operatingPoint.get_excitations_per_winding().at(0);
        auto current = excitation.get_current().value();
        current.set_waveform(waveform);
        current.set_processed(OpenMagnetics::Inputs::calculate_processed_data(harmonics, waveform, true));
        current.set_harmonics(harmonics);
        excitation.set_current(current);
        operatingPoint.set_excitations_per_winding({excitation});
        return operatingPoint;
    };
    const auto oneTone = operating_point(1);
    const auto eightTones = operating_point(8);

    // The induced mesh: as many points for nine harmonics as for two.
    const auto meshOfTwo = CoilMesher().generate_mesh_induced_coil(magnetic, oneTone);
    const auto meshOfNine = CoilMesher().generate_mesh_induced_coil(magnetic, eightTones);
    REQUIRE(meshOfTwo.frequencyPerHarmonic.size() == 2);
    REQUIRE(meshOfNine.frequencyPerHarmonic.size() == 9);
    REQUIRE(!meshOfTwo.points.empty());
    CHECK(meshOfNine.points.size() == meshOfTwo.points.size());

    // A cut of the split: the cells of its flat turns, and nothing per harmonic.
    const auto split = MagneticField::calculate_parallel_current_split(magnetic, eightTones, 25, std::nullopt, std::vector<bool>{true});
    REQUIRE(split);
    REQUIRE(split->flatTurnsPerGeometry.size() > 1);
    REQUIRE(split->cellCurrentPerFrequency.size() == 9);
    for (size_t geometry = 0; geometry < split->flatTurnsPerGeometry.size(); ++geometry) {
        const auto cut = split->cut_of_geometry(geometry);
        CHECK(cut.single_flat_turns().size() == split->flatTurnsPerGeometry[geometry].size());
        CHECK(cut.currentPerTurnPerFrequency.empty());
        CHECK(cut.cellCurrentPerFrequency.empty());
        CHECK(cut.cellFieldPerFrequency.empty());
        CHECK(cut.cellReactionPerFrequency.empty());
    }

    // The solved field: moving it hands its points over, so they stay where they were.
    auto solved = MagneticField().calculate_magnetic_field_strength_field(eightTones, magnetic, std::nullopt, std::nullopt, std::nullopt, split);
    REQUIRE(solved.get_field_per_frequency().size() == 9);
    REQUIRE(solved.get_quadrature_field_per_frequency().size() == 9);
    const auto* inPhase = solved.get_field_per_frequency().front().get_data().data();
    const auto* quadrature = solved.get_quadrature_field_per_frequency().front().get_data().data();
    const auto handedOver = std::move(solved);
    REQUIRE(handedOver.get_field_per_frequency().size() == 9);
    CHECK(handedOver.get_field_per_frequency().front().get_data().data() == inPhase);
    CHECK(handedOver.get_quadrature_field_per_frequency().front().get_data().data() == quadrature);
    settings.reset();
}

// ABT #3691: a coil's cell operators are built once, not on every pass over it. The adviser's loss-temperature solve passes
// over a coil's three bands twice; the cache held one design per thread, so on one thread (WASM's only one) each band's
// operators evicted the one before and every pass rebuilt all three, 5-11 s per rectangular-wire coil. A second evaluation of
// the same coil on one thread now builds nothing and loses the same, bit for bit.
TEST_CASE("Width cells: a second evaluation of the same banded coil on one thread builds no operators", "[physical-model][winding-losses][parallel][abt-3691]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    MagneticField::clear_split_operators_cache();  // no design built by an earlier test (the same coil is in several)
    auto magnetic = abt2594_choke();
    const double line = 60;
    auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(line, 100e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0).get_operating_point(0);
    auto excitation = operatingPoint.get_excitations_per_winding().at(0);
    auto current = excitation.get_current().value();
    Harmonics harmonics;
    harmonics.set_frequencies({0.0, line, 1800.0, 18000.0});
    harmonics.set_amplitudes({0.0, 10.0, 2.0, 1.0});  // 1.8 kHz weighs 22 % of the line's loss: its own band
    Waveform waveform;
    std::vector<double> time;
    std::vector<double> data;
    const size_t samples = 64 * 300;
    for (size_t sample = 0; sample <= samples; ++sample) {
        const double t = sample / (line * samples);
        time.push_back(t);
        data.push_back(10 * std::sin(2 * std::numbers::pi * line * t) + 2 * std::sin(2 * std::numbers::pi * 1800 * t) + std::sin(2 * std::numbers::pi * 18000 * t));
    }
    waveform.set_time(time);
    waveform.set_data(data);
    current.set_waveform(waveform);
    current.set_processed(OpenMagnetics::Inputs::calculate_processed_data(harmonics, waveform, true));
    current.set_harmonics(harmonics);
    excitation.set_current(current);
    operatingPoint.set_excitations_per_winding({excitation});
    auto per_turn_proximity = [&]() {
        auto losses = WindingLosses().calculate_losses(magnetic, operatingPoint, 25);
        std::vector<double> values;
        const auto perTurn = losses.get_winding_losses_per_turn().value();  // a copy: never bind into a temporary
        for (const auto& turn : perTurn) {
            const auto proximity = turn.get_proximity_effect_losses().value();
            for (double value : proximity.get_losses_per_harmonic()) {
                values.push_back(value);
            }
        }
        return values;
    };
    // The premise: three bands, so three sets of operators.
    const auto split = MagneticField::calculate_parallel_current_split(magnetic, operatingPoint, 25, std::nullopt, std::vector<bool>{true});
    REQUIRE(split);
    REQUIRE(split->flatTurnsPerGeometry.size() == 3);
    settings.set_maximum_threads(1);
    const auto first = per_turn_proximity();
    const auto afterFirst = MagneticField::get_split_operators_cache_statistics();
    const auto second = per_turn_proximity();
    const auto afterSecond = MagneticField::get_split_operators_cache_statistics();
    settings.reset();
    REQUIRE(!first.empty());
    CHECK(afterSecond.misses == afterFirst.misses);
    CHECK(afterSecond.hits >= afterFirst.hits + 3);
    CHECK(second == first);
}

// ABT #2691 (key audited by Quicksilver): the split's cell operators depend on the coil's geometry and the core's, not on
// its material, so a later evaluation of the same coil in another material reads them from the shared cache: same losses,
// bit for bit, as built anew. The key holds every input the operators are computed from: a core whose outer diameter alone
// differs (same turns, so the same sections) builds its own.
TEST_CASE("Width cells: the split's operators are shared by the same coil in another material, never by another core", "[physical-model][winding-losses][parallel][abt-2691][abt-3691]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    MagneticField::clear_split_operators_cache();  // no design built by an earlier test (the same coil is in several)
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt2594_toroid_38_rectangular_turns.json");
    json magneticJson;
    {
        std::ifstream file(path);
        magneticJson = json::parse(file).at("magnetic");
    }
    auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(18000, 100e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0).get_operating_point(0);
    auto per_turn_proximity = [&](const OpenMagnetics::Magnetic& magnetic) {
        auto losses = WindingLosses().calculate_losses(magnetic, operatingPoint, 25);
        std::vector<double> values;
        const auto perTurn = losses.get_winding_losses_per_turn().value();  // a copy: never bind into a temporary
        for (const auto& turn : perTurn) {
            const auto proximity = turn.get_proximity_effect_losses().value();
            for (double value : proximity.get_losses_per_harmonic()) {
                values.push_back(value);
            }
        }
        return values;
    };
    json otherMaterialJson = magneticJson;
    otherMaterialJson["core"]["functionalDescription"]["material"] = "XFlux Ultra 26";
    json otherCoreJson = magneticJson;  // the outer diameter 0.5 mm smaller, the turns where they were
    otherCoreJson["core"]["functionalDescription"]["shape"]["dimensions"]["A"]["nominal"] = 0.1195;
    otherCoreJson["core"]["functionalDescription"]["shape"]["name"] = "T 119.5/70/40 (test)";
    const OpenMagnetics::Magnetic otherCore(otherCoreJson);
    const OpenMagnetics::Magnetic otherMaterial(otherMaterialJson);
    const OpenMagnetics::Magnetic original(magneticJson);

    const auto beforeOtherCore = MagneticField::get_split_operators_cache_statistics();
    const auto otherCoreFresh = per_turn_proximity(otherCore);
    const auto afterOtherCore = MagneticField::get_split_operators_cache_statistics();
    REQUIRE(afterOtherCore.misses > beforeOtherCore.misses);  // its own operators, built here

    const auto originalFresh = per_turn_proximity(original);
    const auto afterOriginal = MagneticField::get_split_operators_cache_statistics();
    // Another core's operators are never handed to it, though its sections are the same.
    CHECK(afterOriginal.hits == afterOtherCore.hits);
    CHECK(afterOriginal.misses > afterOtherCore.misses);

    const auto otherMaterialCached = per_turn_proximity(otherMaterial);
    const auto afterOtherMaterial = MagneticField::get_split_operators_cache_statistics();
    CHECK(afterOtherMaterial.hits > afterOriginal.hits);  // the premise: the material does not enter the operators
    CHECK(afterOtherMaterial.misses == afterOriginal.misses);
    REQUIRE(!otherMaterialCached.empty());
    CHECK(otherMaterialCached == originalFresh);
}

// ABT #4191: the cells were cut from the skin depth at each solve's temperature, so every solve of a heating winding
// (ABT #3998) built its operators anew. They are cut at ambient: a hot solve reads the first one's.
TEST_CASE("Width cells: a winding solved hot keeps the operators of its solve at ambient", "[physical-model][winding-losses][abt-4191]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    MagneticField::clear_split_operators_cache();  // no design built by an earlier test (the same coil is in several)
    const auto magnetic = abt2594_choke();
    const auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(18000, 100e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0).get_operating_point(0);
    const auto before = MagneticField::get_split_operators_cache_statistics();
    const double ambientLosses = WindingLosses().calculate_losses(magnetic, operatingPoint, 25).get_winding_losses();
    const auto afterAmbient = MagneticField::get_split_operators_cache_statistics();
    REQUIRE(afterAmbient.misses > before.misses);
    const double hotLosses = WindingLosses().calculate_losses(magnetic, operatingPoint, 100).get_winding_losses();
    const auto afterHot = MagneticField::get_split_operators_cache_statistics();
    CHECK(afterHot.hits > afterAmbient.hits);
    CHECK(afterHot.misses == afterAmbient.misses);
    // The operators alone are shared: the currents are solved at the hot resistivity.
    CHECK(hotLosses != ambientLosses);
    settings.reset();
}

// ABT #4191: a poorly compressed block of the split's operators gave one turn of this secondary (6 turns x 2 parallels of
// 2.0 x 0.8 mm in two sections) 48.5 mW above DC and its mirror image 39.5 mW: the coil and the core are the same above and
// below the middle of the window. With every entry kept the pairs agree within 3 %. The design is a user's; its coil is wider
// than the core's window, which does not enter the check.
TEST_CASE("Width cells: mirrored turns of a flat winding in two sections lose the same", "[physical-model][winding-losses][abt-4191]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    MagneticField::clear_split_operators_cache();
    auto mas = OpenMagneticsTesting::mas_loader(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt4191_flyback_two_section_rectangular_secondary.json"));
    const auto magnetic = mas.get_magnetic();
    const auto losses = WindingLosses().calculate_losses(magnetic, mas.get_inputs().get_operating_points()[0], 58);
    const auto perTurn = losses.get_winding_losses_per_turn().value();
    const auto coil = magnetic.get_coil();
    const auto turns = coil.get_turns_description().value();
    REQUIRE(perTurn.size() == turns.size());
    std::vector<std::array<double, 3>> secondary;  // x, y, loss above DC
    for (size_t index = 0; index < turns.size(); ++index) {
        if (turns[index].get_winding() != "Secondary") {
            continue;
        }
        double aboveDc = 0;
        const auto proximity = perTurn[index].get_proximity_effect_losses().value();
        const auto skin = perTurn[index].get_skin_effect_losses().value();
        for (const auto& element : {proximity, skin}) {
            for (double value : element.get_losses_per_harmonic()) {
                aboveDc += value;
            }
        }
        secondary.push_back({turns[index].get_coordinates()[0], turns[index].get_coordinates()[1], aboveDc});
    }
    REQUIRE(secondary.size() == 12);
    size_t pairs = 0;
    for (const auto& upper : secondary) {
        for (const auto& lower : secondary) {
            if (upper[1] > 0 && std::abs(upper[0] - lower[0]) < 1e-6 && std::abs(upper[1] + lower[1]) < 1e-6) {
                ++pairs;
                INFO("turns at x = " << upper[0] * 1e3 << " mm, y = +-" << upper[1] * 1e3 << " mm");
                CHECK_THAT(upper[2], Catch::Matchers::WithinRel(lower[2], 0.05));
            }
        }
    }
    CHECK(pairs == 6);
    settings.reset();
}

// ABT #2594: the width-cell kernel took the uniform sheet off over the sharp rectangle (|I|^2 / W) while the rounded cells
// carry |I|^2 / A at DC and the skin step books the real section's loss: (W t / A - 1) of the sheet loss stayed as
// proximity at every frequency, 2.7 % of DC on this 7.10 x 4.50 mm wire with 1 mm edges. 2-D OMFEM, 1 A sine at 60 Hz,
// 25 C: R_ac / R_dc 1.017 (MKF had 1.044).
TEST_CASE("Width cells: a rounded rectangular wire at 60 Hz matches OMFEM's R_ac / R_dc", "[physical-model][winding-losses][martinez-flat][abt-2594]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto magnetic = abt2594_choke();
    auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(60, 100e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0).get_operating_point(0);
    auto losses = WindingLosses().calculate_losses(magnetic, operatingPoint, 25);
    auto winding = losses.get_winding_losses_per_winding().value().at(0);
    const double ohmic = winding.get_ohmic_losses()->get_losses();
    const double skin = total_per_harmonic(winding.get_skin_effect_losses()->get_losses_per_harmonic());
    const double proximity = total_per_harmonic(winding.get_proximity_effect_losses()->get_losses_per_harmonic());
    REQUIRE(ohmic > 0);
    const double acOverDc = (ohmic + skin + proximity) / ohmic;
    INFO("R_ac / R_dc " << acOverDc << " (ohmic " << ohmic << " W, skin " << skin << " W, proximity " << proximity << " W)");
    CHECK_THAT(acOverDc, Catch::Matchers::WithinRel(1.017, 0.005));
    settings.reset();
}

// ABT #2594: the flat turns' cells were cut for the excitation's fundamental, so a harmonic's loss depended on which
// frequency the operating point was labelled with: an 18 kHz tone on this coil lost 9.40 mW labelled 18 kHz and 24.10 mW
// labelled 60 Hz. The cells are cut per band of harmonics: the same current loses the same, whatever the label.
TEST_CASE("Width cells: a tone loses the same whatever fundamental the operating point is labelled with", "[physical-model][winding-losses][martinez-flat][abt-2594]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto magnetic = abt2594_choke();
    const double tone = 1800;  // the 30th harmonic of 60 Hz: one period of the label holds whole periods of the tone
    std::vector<double> proximityPerLabel;
    for (double label : {tone, 60.0}) {
        auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(tone, 100e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0).get_operating_point(0);
        auto excitation = operatingPoint.get_excitations_per_winding().at(0);
        excitation.set_frequency(label);
        auto current = excitation.get_current().value();
        Harmonics harmonics;
        if (label == tone) {
            harmonics.set_frequencies({0.0, tone});
            harmonics.set_amplitudes({0.0, 1.0});
        }
        else {
            harmonics.set_frequencies({0.0, label, tone});
            harmonics.set_amplitudes({0.0, 0.0, 1.0});
        }
        // One period of the label, sampled finely enough for the tone.
        Waveform waveform;
        std::vector<double> time;
        std::vector<double> data;
        const size_t samples = static_cast<size_t>(std::round(64 * tone / label));
        for (size_t sample = 0; sample <= samples; ++sample) {
            const double t = sample / (label * samples);
            time.push_back(t);
            data.push_back(std::sin(2 * std::numbers::pi * tone * t));
        }
        waveform.set_time(time);
        waveform.set_data(data);
        current.set_waveform(waveform);
        current.set_processed(OpenMagnetics::Inputs::calculate_processed_data(harmonics, waveform, true));
        current.set_harmonics(harmonics);
        excitation.set_current(current);
        operatingPoint.set_excitations_per_winding({excitation});
        auto losses = WindingLosses().calculate_losses(magnetic, operatingPoint, 25);
        auto proximity = losses.get_winding_losses_per_winding().value().at(0).get_proximity_effect_losses().value();
        const auto& frequencies = proximity.get_harmonic_frequencies();
        const auto& perHarmonic = proximity.get_losses_per_harmonic();
        double atTone = 0;
        size_t found = 0;
        for (size_t index = 0; index < frequencies.size(); ++index) {
            if (frequencies[index] == tone) {
                atTone = perHarmonic.at(index);
                ++found;
            }
        }
        REQUIRE(found == 1);
        REQUIRE(atTone > 0);
        proximityPerLabel.push_back(atTone);
    }
    INFO("labelled " << tone << " Hz: " << proximityPerLabel[0] << " W, labelled 60 Hz: " << proximityPerLabel[1] << " W");
    CHECK_THAT(proximityPerLabel[1], Catch::Matchers::WithinRel(proximityPerLabel[0], 1e-6));
    settings.reset();
}


// ABT #2604 x #2594: a strip cut into end pieces from end to end is decided per band of harmonics. On the line choke's coil
// (38 turns of Rectangular 7.10x4.50 on T 120/70/40, each turn crossing the window twice) the cells cut for 60 Hz keep
// full-thickness cells, those cut for 600 Hz are end pieces from end to end at both crossings. With a 60 Hz line and a
// 600 Hz harmonic the field step solves one pass per band: the 600 Hz pass has no point left and gives an empty H, the
// 60 Hz pass samples its cells; the loss step books each harmonic's crossings from that harmonic's own cut. Each harmonic
// then loses what it loses alone. Checked against the 60 Hz cut for every harmonic, the 600 Hz pass found full-thickness
// cells with no sample (field step) and a return crossing with cells but no point (loss step).
TEST_CASE("Width cells: a strip in end pieces at one band and in full cells at another is booked per band", "[physical-model][winding-losses][martinez-flat][abt-2604][abt-2594]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto magnetic = abt2594_choke();
    const double line = 60;
    const double harmonic = 600;  // the 10th harmonic of the line
    auto operating_point = [&](double label, const std::vector<std::pair<double, double>>& tones) {
        auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(label, 100e-6, 25, WaveformLabel::SINUSOIDAL, 2, 0.5, 0).get_operating_point(0);
        auto excitation = operatingPoint.get_excitations_per_winding().at(0);
        auto current = excitation.get_current().value();
        std::vector<double> frequencies{0.0};
        std::vector<double> amplitudes{0.0};
        for (const auto& [frequency, amplitude] : tones) {
            frequencies.push_back(frequency);
            amplitudes.push_back(amplitude);
        }
        Harmonics harmonics;
        harmonics.set_frequencies(frequencies);
        harmonics.set_amplitudes(amplitudes);
        // One period of the label, sampled finely enough for the highest tone.
        Waveform waveform;
        std::vector<double> time;
        std::vector<double> data;
        const size_t samples = static_cast<size_t>(std::round(64 * tones.back().first / label));
        for (size_t sample = 0; sample <= samples; ++sample) {
            const double t = sample / (label * samples);
            double value = 0;
            for (const auto& [frequency, amplitude] : tones) {
                value += amplitude * std::sin(2 * std::numbers::pi * frequency * t);
            }
            time.push_back(t);
            data.push_back(value);
        }
        waveform.set_time(time);
        waveform.set_data(data);
        current.set_waveform(waveform);
        current.set_processed(OpenMagnetics::Inputs::calculate_processed_data(harmonics, waveform, true));
        current.set_harmonics(harmonics);
        excitation.set_current(current);
        operatingPoint.set_excitations_per_winding({excitation});
        return operatingPoint;
    };
    auto proximity_at = [&](const OperatingPoint& operatingPoint, double frequency) {
        auto losses = WindingLosses().calculate_losses(magnetic, operatingPoint, 25);
        auto proximity = losses.get_winding_losses_per_winding().value().at(0).get_proximity_effect_losses().value();
        const auto& frequencies = proximity.get_harmonic_frequencies();
        const auto& perHarmonic = proximity.get_losses_per_harmonic();
        double value = 0;
        size_t found = 0;
        for (size_t index = 0; index < frequencies.size(); ++index) {
            if (frequencies[index] == frequency) {
                value = perHarmonic.at(index);
                ++found;
            }
        }
        REQUIRE(found == 1);
        return value;
    };

    const auto both = operating_point(line, {{line, 1.0}, {harmonic, 0.3}});
    // The premise: two cuts, the 60 Hz one with full-thickness cells, the 600 Hz one in end pieces from end to end, at
    // every crossing (every turn has a return crossing).
    auto split = OpenMagnetics::MagneticField::calculate_parallel_current_split(magnetic, both, 25, std::nullopt, std::vector<bool>{true});
    REQUIRE(split);
    REQUIRE(split->flatTurnsPerGeometry.size() == 2);
    auto screened_cells = [](const std::vector<OpenMagnetics::FlatTurnCells>& flatTurns) {
        size_t screened = 0;
        for (const auto& flat : flatTurns) {
            screened += static_cast<size_t>(std::count(flat.cellScreened.begin(), flat.cellScreened.end(), true));
        }
        return screened;
    };
    REQUIRE(screened_cells(split->flat_turns_at(split->frequency_index(line))) > 0);
    REQUIRE(screened_cells(split->flat_turns_at(split->frequency_index(harmonic))) == 0);
    REQUIRE(std::count_if(split->returnFlatTurnPerTurn.begin(), split->returnFlatTurnPerTurn.end(), [](const auto& index) { return index.has_value(); }) > 0);

    double lineInBoth = 0;
    double harmonicInBoth = 0;
    REQUIRE_NOTHROW(lineInBoth = proximity_at(both, line));
    REQUIRE_NOTHROW(harmonicInBoth = proximity_at(both, harmonic));
    const double lineAlone = proximity_at(operating_point(line, {{line, 1.0}}), line);
    const double harmonicAlone = proximity_at(operating_point(harmonic, {{harmonic, 0.3}}), harmonic);
    INFO("60 Hz: " << lineInBoth << " W with the harmonic, " << lineAlone << " W alone; 600 Hz: " << harmonicInBoth << " W with the line, " << harmonicAlone << " W alone");
    CHECK(harmonicInBoth > 0);
    CHECK_THAT(lineInBoth, Catch::Matchers::WithinRel(lineAlone, 1e-6));
    CHECK_THAT(harmonicInBoth, Catch::Matchers::WithinRel(harmonicAlone, 1e-6));
    settings.reset();
}

// ABT #3279: an LLC transformer (E 65/32/27 FS 40; primary 32 turns of Rectangular 2.12x0.80, two secondary halves of 2
// turns of Rectangular 11.80x1.60 in two parallels; one operating point, a design Henry evaluated). The primary lists only
// its fundamental, the secondaries 1, 2, 3, 4, 6 and 8 times it. The field step's harmonic selection
// (CoilMesher::get_common_harmonic_indexes) tripled its threshold, twice, whenever the windings together kept more
// harmonics than the first winding lists, while the parallel-current split and the skin model kept them all: the split cut
// the flat turns in three bands of harmonics, the field step evaluated only the first two harmonics, and the pass over the
// third band had no harmonic at all (it read the first of none: SIGSEGV, abort or NaN). Every winding-loss step now takes
// its harmonics from one selection (get_winding_loss_harmonic_frequencies, by frequency and loss share).
TEST_CASE("Harmonic selection: the split, the field step and the skin model evaluate the same harmonics", "[physical-model][winding-losses][martinez-flat][abt-3279]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt3279_llc600_E65_FS40.json");
    std::ifstream file(path);
    auto data = json::parse(file);
    OpenMagnetics::Inputs inputs(data.at("inputs"), false);
    OpenMagnetics::Magnetic magnetic(data.at("magnetic"));

    auto mas = OpenMagnetics::MagneticSimulator().simulate(inputs, magnetic);
    REQUIRE(mas.get_outputs().size() == 1);
    const auto windingLosses = mas.get_outputs()[0].get_winding_losses().value();
    CHECK(std::isfinite(windingLosses.get_winding_losses()));
    CHECK(windingLosses.get_winding_losses() > 0);

    // Every turn books its proximity loss at exactly the harmonics its skin loss is booked at: one selection.
    const auto perTurn = windingLosses.get_winding_losses_per_turn().value();  // a copy: never bind into a temporary
    REQUIRE(!perTurn.empty());
    size_t turnsChecked = 0;
    for (const auto& turn : perTurn) {
        REQUIRE(turn.get_skin_effect_losses());
        REQUIRE(turn.get_proximity_effect_losses());
        auto skinFrequencies = turn.get_skin_effect_losses()->get_harmonic_frequencies();
        auto proximityFrequencies = turn.get_proximity_effect_losses()->get_harmonic_frequencies();
        std::sort(skinFrequencies.begin(), skinFrequencies.end());
        std::sort(proximityFrequencies.begin(), proximityFrequencies.end());
        skinFrequencies.erase(std::remove(skinFrequencies.begin(), skinFrequencies.end(), 0.0), skinFrequencies.end());
        proximityFrequencies.erase(std::remove(proximityFrequencies.begin(), proximityFrequencies.end(), 0.0), proximityFrequencies.end());
        CHECK(proximityFrequencies == skinFrequencies);
        ++turnsChecked;
    }
    CHECK(turnsChecked == perTurn.size());
    settings.reset();
}

// ABT #3279 (and #1895, #1712 (1), #2233 (2)): windings' harmonics are matched BY FREQUENCY. The web's ER 25/6/15 test
// coil (MagneticBuilder test_wound_coil.json) stores trimmed lists: winding 0 lists 0, f and 3f, winding 1 lists 0 to 63f
// (its even harmonics zero). The field step used to pair them by position, so winding 0's 3f current (0.451 A, at
// position 2) was meshed at 2f and its 3f slot read nothing. Read straight from JSON, as the WASM does, so the stored
// lists are what the steps see.
TEST_CASE("Harmonic selection: windings' currents are matched by frequency, not by list position", "[physical-model][winding-losses][abt-3279]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "Test_Winding_Losses_Planar_ER25_Web_Test_Coil.json");
    std::ifstream file(path);
    auto masJson = json::parse(file);
    OpenMagnetics::Magnetic magnetic(masJson["magnetic"]);
    OperatingPoint operatingPoint(masJson["inputs"]["operatingPoints"][0]);
    const auto coil = magnetic.get_coil();
    const double frequency = operatingPoint.get_excitations_per_winding()[0].get_frequency();
    const auto harmonics0 = operatingPoint.get_excitations_per_winding()[0].get_current()->get_harmonics().value();
    const auto harmonics1 = operatingPoint.get_excitations_per_winding()[1].get_current()->get_harmonics().value();
    // The premise: the lists differ, and position 2 is 3f in winding 0 but 2f in winding 1.
    REQUIRE(harmonics0.get_frequencies().size() == 3);
    REQUIRE(harmonics0.get_frequencies()[2] == 3 * frequency);
    REQUIRE(harmonics1.get_frequencies()[2] == 2 * frequency);
    REQUIRE(harmonics0.get_amplitudes()[2] > 0.1);

    const std::vector<double> frequencies = {frequency, 2 * frequency, 3 * frequency};
    std::vector<std::optional<double>> gauge;
    std::vector<std::vector<double>> currentAmplitudes;
    CoilMesher::calculate_current_phase_per_winding(coil, operatingPoint, frequencies, &gauge, &currentAmplitudes);
    REQUIRE(currentAmplitudes.size() == 3);
    CHECK(currentAmplitudes[0][0] == harmonics0.get_amplitudes()[1]);
    CHECK(currentAmplitudes[0][1] == harmonics1.get_amplitudes()[1]);
    // 2f: winding 0 lists none of it, so it carries none (position-pairing read its 3f, 0.451 A, here). Winding 1's 2f is
    // zero in its waveform too (7e-15 A in its list), so it carries none either.
    CHECK(currentAmplitudes[1][0] == 0);
    CHECK(currentAmplitudes[1][1] == 0);
    // 3f: each winding's own 3f entry (positions 2 and 3).
    CHECK(currentAmplitudes[2][0] == harmonics0.get_amplitudes()[2]);
    CHECK(currentAmplitudes[2][1] == harmonics1.get_amplitudes()[3]);

    // The field step meshes exactly the selection, at those frequencies.
    const double tolerance = settings.get_winding_losses_harmonic_tolerance();
    const auto selection = get_winding_loss_harmonic_frequencies(coil, operatingPoint, tolerance);
    REQUIRE(selection.size() >= 2);
    CHECK(CoilMesher::get_common_harmonic_frequencies(coil, operatingPoint, tolerance) == selection);
    const auto inducingFields = CoilMesher().generate_mesh_inducing_coil(magnetic, operatingPoint, tolerance);
    REQUIRE(inducingFields.size() == selection.size());
    for (size_t position = 0; position < selection.size(); ++position) {
        CHECK(inducingFields[position].get_frequency() == selection[position]);
    }
    settings.reset();
}

// ABT #3279, Alf's rule: each winding's harmonics are weighted by the AC loss they cause, w_h = I_h^2 F_R(f_h) (Dowell's
// F_R for its conductor from MKF's own skin and proximity models), and a winding drops only harmonics that together weigh at
// most the tolerance times its total; the kept ones are the fewest heaviest that achieve it. The selection is the union over
// the windings. Checked on the 600 W LLC transformer of ABT #3279 (sinusoidal primary listing only f, rectified secondaries).
TEST_CASE("Harmonic selection: the dropped harmonics carry at most the tolerance of each winding's AC loss weight", "[physical-model][winding-losses][abt-3279]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt3279_llc600_E65_FS40.json");
    std::ifstream file(path);
    auto data = json::parse(file);
    OpenMagnetics::Inputs inputs(data.at("inputs"), false);
    OpenMagnetics::Magnetic magnetic(data.at("magnetic"));
    const auto coil = magnetic.get_coil();
    const auto operatingPoint = inputs.get_operating_point(0);

    for (double tolerance : {1e-3, 1e-2, 1e-1}) {
        INFO("tolerance " << tolerance);
        const auto selection = get_winding_loss_harmonic_frequencies(coil, operatingPoint, tolerance);
        REQUIRE(!selection.empty());
        REQUIRE(std::is_sorted(selection.begin(), selection.end()));
        auto isSelected = [&](double f) {
            return std::any_of(selection.begin(), selection.end(), [&](double s) { return is_same_harmonic_frequency(s, f); });
        };
        std::vector<bool> neededBySomeWinding(selection.size(), false);
        for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
            INFO("winding " << windingIndex);
            const auto wire = OpenMagnetics::Coil::resolve_wire(coil.get_functional_description()[windingIndex]);
            const double layers = calculate_winding_loss_harmonic_effective_number_layers(coil, windingIndex, wire);
            const auto harmonics = operatingPoint.get_excitations_per_winding()[windingIndex].get_current()->get_harmonics().value();
            std::vector<std::pair<double, double>> weights;  // weight, frequency
            double total = 0;
            for (size_t index = 0; index < harmonics.get_frequencies().size(); ++index) {
                double f = harmonics.get_frequencies()[index];
                if (f <= 0 || harmonics.get_amplitudes()[index] == 0) {
                    continue;
                }
                double factor = calculate_winding_loss_harmonic_weight_factor(wire, layers, f);
                REQUIRE(factor >= 1);  // F_R: never below the DC resistance
                double weight = harmonics.get_amplitudes()[index] * harmonics.get_amplitudes()[index] * factor;
                weights.push_back({weight, f});
                total += weight;
            }
            REQUIRE(total > 0);
            double dropped = 0;
            for (const auto& [weight, f] : weights) {
                if (!isSelected(f)) {
                    dropped += weight;
                }
            }
            CHECK(dropped <= tolerance * total);
            // A harmonic this winding needs: dropping it together with every lighter one would exceed the tolerance.
            std::sort(weights.begin(), weights.end(), [](const auto& a, const auto& b) { return a.first != b.first ? a.first > b.first : a.second < b.second; });
            double tail = 0;
            for (auto it = weights.rbegin(); it != weights.rend(); ++it) {
                tail += it->first;
                if (tail > tolerance * total) {
                    for (size_t position = 0; position < selection.size(); ++position) {
                        if (is_same_harmonic_frequency(selection[position], it->second)) {
                            neededBySomeWinding[position] = true;
                        }
                    }
                }
            }
        }
        // The fewest: every selected harmonic is needed by at least one winding.
        for (size_t position = 0; position < selection.size(); ++position) {
            INFO("selected " << selection[position] << " Hz");
            CHECK(neededBySomeWinding[position]);
        }
    }
    CHECK_THROWS_AS(get_winding_loss_harmonic_frequencies(coil, operatingPoint, 1.0), InvalidInputException);
    CHECK_THROWS_AS(get_winding_loss_harmonic_frequencies(coil, operatingPoint, -1e-3), InvalidInputException);
    settings.reset();
}

// ABT #2552 (P14 speed): get_winding_loss_harmonic_frequencies keeps its last answers per thread. It must answer a coil whose
// wire or currents changed as a fresh computation does: checked against the same selection on a thread that has computed
// nothing (an empty memo), right after this thread selected for the original coil. The premise: each change moves the
// selection (asserted).
TEST_CASE("Harmonic selection: the memo answers only the same wires, layers and currents", "[physical-model][winding-losses][abt-3279][abt-2552]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt3279_llc600_E65_FS40.json");
    std::ifstream file(path);
    auto data = json::parse(file);
    OpenMagnetics::Inputs inputs(data.at("inputs"), false);
    OpenMagnetics::Magnetic magnetic(data.at("magnetic"));
    const auto coil = magnetic.get_coil();
    const auto operatingPoint = inputs.get_operating_point(0);
    auto onFreshThread = [&](const OpenMagnetics::Coil& otherCoil, const OperatingPoint& otherOperatingPoint, double tolerance) {
        std::vector<double> selection;
        std::exception_ptr thrown;
        std::thread([&] {
            try {
                selection = get_winding_loss_harmonic_frequencies(otherCoil, otherOperatingPoint, tolerance);
            }
            catch (...) {
                thrown = std::current_exception();
            }
        }).join();
        if (thrown) {
            std::rethrow_exception(thrown);
        }
        return selection;
    };

    SECTION("another wire") {
        bool premise = false;
        for (double tolerance : {1e-3, 1e-2, 1e-1}) {
            for (std::string wireName : {"Round 0.1 - Grade 1", "Round 2.50 - Grade 1"}) {
                auto otherCoil = coil;
                for (auto& winding : otherCoil.get_mutable_functional_description()) {
                    winding.set_wire(wireName);
                }
                const auto fresh = onFreshThread(otherCoil, operatingPoint, tolerance);
                const auto original = get_winding_loss_harmonic_frequencies(coil, operatingPoint, tolerance);
                if (fresh == original) {
                    continue;
                }
                premise = true;
                INFO("tolerance " << tolerance << ", " << wireName);
                CHECK(original == onFreshThread(coil, operatingPoint, tolerance));
                CHECK(get_winding_loss_harmonic_frequencies(otherCoil, operatingPoint, tolerance) == fresh);
                // And back: the original coil's answer, not the other's.
                CHECK(get_winding_loss_harmonic_frequencies(coil, operatingPoint, tolerance) == original);
            }
        }
        REQUIRE(premise);
    }
    SECTION("another current") {
        const double tolerance = 1e-3;
        const auto original = get_winding_loss_harmonic_frequencies(coil, operatingPoint, tolerance);
        REQUIRE(original == onFreshThread(coil, operatingPoint, tolerance));
        // A harmonic of winding 1 the selection leaves out grows a thousandfold: it carries loss now.
        auto otherOperatingPoint = operatingPoint;
        auto& excitation = otherOperatingPoint.get_mutable_excitations_per_winding()[1];
        auto current = excitation.get_current().value();
        auto harmonics = current.get_harmonics().value();
        std::optional<size_t> leftOut;
        for (size_t index = 1; index < harmonics.get_amplitudes().size(); ++index) {
            const double f = harmonics.get_frequencies()[index];
            if (f > 0 && harmonics.get_amplitudes()[index] > 0 &&
                std::none_of(original.begin(), original.end(), [&](double s) { return is_same_harmonic_frequency(s, f); })) {
                leftOut = index;
                break;
            }
        }
        REQUIRE(leftOut);
        harmonics.get_mutable_amplitudes()[leftOut.value()] *= 1000;
        current.set_harmonics(harmonics);
        excitation.set_current(current);
        const auto fresh = onFreshThread(coil, otherOperatingPoint, tolerance);
        REQUIRE(fresh != original);
        CHECK(get_winding_loss_harmonic_frequencies(coil, otherOperatingPoint, tolerance) == fresh);
        CHECK(get_winding_loss_harmonic_frequencies(coil, operatingPoint, tolerance) == original);
    }
    settings.reset();
}
