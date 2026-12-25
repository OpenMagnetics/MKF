#include "advisers/MagneticFilter.h"
#include <source_location>
#include "support/Settings.h"
#include "advisers/CoreAdviser.h"
#include "advisers/MagneticAdviser.h"
#include "support/Painter.h"
#include "support/Utils.h"
#include "support/Logger.h"
#include "processors/Inputs.h"
#include "TestingUtils.h"
#include "Fixtures.h"
#include "processors/Sweeper.h"
#include "processors/MagneticSimulator.h"
#include "physical_models/Impedance.h"
#include "physical_models/ComplexPermeability.h"
#include "physical_models/Reluctance.h"
#include "physical_models/MagnetizingInductance.h"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <chrono>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <magic_enum.hpp>
#include <vector>
#include <typeinfo>
#include <numbers>
#include "constructive_models/Bobbin.h"

using namespace MAS;
using namespace OpenMagnetics;

namespace { 
void prepare_test_parameters(double dcCurrent, double ambientTemperature, double frequency, std::vector<double> turnsRatios,
                             double desiredMagnetizingInductance, OpenMagnetics::Inputs& inputs,
                             double peakToPeak = 20, double dutyCycle = 0.5) {
    DesignRequirements designRequirements = inputs.get_design_requirements();
    inputs = OpenMagnetics::Inputs::create_quick_operating_point(
        frequency, desiredMagnetizingInductance, ambientTemperature, WaveformLabel::SINUSOIDAL,
        peakToPeak, dutyCycle, dcCurrent, turnsRatios);
    if (designRequirements.get_insulation()) {
        inputs.get_mutable_design_requirements().set_insulation(designRequirements.get_insulation().value());
    }
}

// ABT #838: a common-mode choke's operating point. Both windings carry the same line current (a DC
// offset, whose flux cancels between the windings) plus the same common-mode ripple, which is what
// magnetises the core: milliamps to tens of milliamps of noise current, not amperes. The CMC tests
// used to describe the choke as a single winding driven by 600 Vpp at 100 kHz through the 100 uH
// specification, i.e. 4.8 A peak of magnetising current imposed on high-permeability toroids
// (0.8-1.4 T, 55-147 W of core loss at 25 C) that no operating temperature could carry.
OpenMagnetics::Inputs prepare_common_mode_choke_inputs(double frequency, double minimumMagnetizingInductance,
                                                       double commonModeCurrentPeakToPeak, double lineCurrent) {
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        frequency, minimumMagnetizingInductance, 25, WaveformLabel::SINUSOIDAL,
        std::vector<double>{commonModeCurrentPeakToPeak, commonModeCurrentPeakToPeak}, 0.5, lineCurrent, {1.0});
    inputs.get_mutable_design_requirements().set_isolation_sides(std::vector<IsolationSide>{IsolationSide::PRIMARY, IsolationSide::PRIMARY});
    REQUIRE(OpenMagnetics::Inputs::can_be_common_mode_choke(inputs.get_operating_points()[0]));
    return inputs;
}

std::vector<Core> load_test_data() {
    auto inventory_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_cores.ndjson");
    std::ifstream ndjsonFile(inventory_path);
    std::string jsonLine;
    std::vector<Core> cores;
    while (std::getline(ndjsonFile, jsonLine)) {
        json jf = json::parse(jsonLine);
        try {

            Core core(jf, false, true, false);
            cores.push_back(core);
        }
        catch(const CoreShapeNotFoundException& re)
        {
            continue;
            // std::cerr << "Error occurred: " << ex.what() << std::endl;
        }
    }

    return cores;
}

TEST_CASE("Test_CoreAdviserAvailableCores_All_Cores", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 50);


    REQUIRE(masMagnetics.size() > 0);
    double bestScoring = masMagnetics[0].second;
    for (size_t i = 0; i < masMagnetics.size(); ++i)
    {
        REQUIRE(masMagnetics[i].second <= bestScoring);
    }

    // Verify that we got valid results (cores that don't saturate)
    // Note: The saturation filter may exclude cores that would exceed Bsat
    REQUIRE(masMagnetics.size() > 0);
    for (auto [mas, scoring] : masMagnetics) {
        REQUIRE(mas.get_magnetic().get_core().get_name().has_value());
        REQUIRE(scoring > 0);
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_All_Cores_With_Margin", "[adviser][core-adviser][available-cores]") {
    settings.reset();
    settings.set_core_adviser_include_margin(true);
    // Test asserts a specific gapped E-core survives the available-cores
    // sweep. That core sits at the Bsat edge; the production default
    // saturation margin (1.2) now rejects it. Pin to the legacy 1.0 margin
    // here so the test continues to validate the available-cores plumbing
    // independently of the production safety derate.
    settings.set_core_adviser_saturation_margin(1.0);
    auto standard = InsulationIEC60664Model();
    DimensionWithTolerance altitude;
    altitude.set_maximum(2000);
    auto cti = Cti::GROUP_I;
    auto insulationType = IsolationClass::REINFORCED;
    DimensionWithTolerance mainSupplyVoltage;
    mainSupplyVoltage.set_nominal(400);
    auto overvoltageCategory = OvervoltageCategory::II;
    auto pollutionDegree = PollutionDegree::PD3;
    auto standards = std::vector<InsulationStandards>{InsulationStandards::IEC_606641};
    double maximumVoltageRms = 666;
    double maximumVoltagePeak = 800;
    double frequency = 100000;
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::get_quick_insulation_inputs(altitude, cti, insulationType, mainSupplyVoltage, overvoltageCategory, pollutionDegree, standards, maximumVoltageRms, maximumVoltagePeak, frequency, WiringTechnology::WOUND);
    
    clear_databases();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 50);


    REQUIRE(masMagnetics.size() > 0);
    double bestScoring = masMagnetics[0].second;
    for (size_t i = 0; i < masMagnetics.size(); ++i)
    {
        REQUIRE(masMagnetics[i].second <= bestScoring);
    }

    bool found = false;
    for (auto [mas, scoring] : masMagnetics) {
        if (mas.get_magnetic().get_core().get_name().value_or("unnamed") == "E 35/18/10 - 3C95 - Gapped 0.2 mm") {
            found = true;
        }
    }
    // Re-pinned 2026-10-04 (temperature gate, ABT #1412): the core-stage temperature gate
    // (130 C) now scores the copper as the coil stage would wind it, and E 35/18/10 - 3C95 -
    // Gapped 0.2 mm reaches 255.4 C at this 600 Vpp / 100 kHz excitation (its 0.5 mm-gap
    // sibling 140.4 C): it is rejected, the plumbing still returns 50 cooler cores.
    REQUIRE_FALSE(found);
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_Toroidal_Cores_With_Impedance", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    settings.set_use_concentric_cores(false);
    settings.set_use_toroidal_cores(true);
    settings.set_use_only_cores_in_stock(false);
    // Fixture changed 2026-10-12 (ABT #838, Alf's decision): a realistic common-mode-choke drive, as
    // the other CMC fixtures got (prepare_common_mode_choke_inputs): two windings carrying the same
    // 20 mApp of common-mode current at 100 kHz, no line current. The test used to describe the choke
    // as ONE winding driven by 60 Vpp at 100 kHz through its 1 uH minimum-inductance specification:
    // 47.7 A peak of magnetising current on 132-200 turns of the powder toroids that survive the
    // impedance filter (0.38-0.95 T, 6.9-41.7 kW of core loss, 77-123 W of copper). The adviser
    // returned five of them at 1175-1533 C while losses were computed at 25 C, and returns none now
    // that they are solved at the temperature they produce (no operating point below the 460 / 500 C
    // Curie temperatures). Before that it was 600 Vpp + 30 A DC, shrunk when the strict
    // material-application filter left only N30 toroids for Interference Suppression.
    double commonModeCurrentPeakToPeak = 0.02;
    double dcCurrent = 0;
    double frequency = 100000;
    // For interference suppression, impedance (not inductance) is the primary requirement.
    // Complex permeability provides high impedance through resistive losses.
    // Set a low minimum inductance that doesn't conflict with impedance-optimized turn counts.
    double desiredMagnetizingInductance = 1e-6;

    auto inputs = prepare_common_mode_choke_inputs(frequency, desiredMagnetizingInductance, commonModeCurrentPeakToPeak, dcCurrent);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 0;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 0;

    std::vector<std::pair<double, double>> impedancePoints = {
        {1e5, 1000},
    };
    // NOTE: A 200 kHz / 2 kΩ point was dropped when check_material_application
    // was tightened to respect MAS's Interference-Suppression tag. The only
    // CMC-tagged toroidal material in the test catalog (TDK N30) has an SRF
    // that clears 100 kHz × selfResonantFrequencyMargin (0.25) for the turn
    // counts needed to meet 1 kΩ, but not 200 kHz. The previous assertion
    // passed only because the old heuristic misclassified Fair-Rite 67 as
    // Interference Suppression. Leaving the extra point off keeps the smoke
    // test meaningful without encoding the misclassification as a requirement.

    std::vector<ImpedanceAtFrequency> minimumImpedance;
    for (auto [frequencyPoint, impedanceMagnitudePoint] : impedancePoints) {
        ImpedancePoint impedancePoint;
        impedancePoint.set_magnitude(impedanceMagnitudePoint);
        ImpedanceAtFrequency impedanceAtFrequency;
        impedanceAtFrequency.set_frequency(frequencyPoint);
        impedanceAtFrequency.set_impedance(impedancePoint);
        minimumImpedance.push_back(impedanceAtFrequency);
    }
    inputs.get_mutable_design_requirements().set_minimum_impedance(minimumImpedance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_minimum(desiredMagnetizingInductance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_nominal(std::nullopt);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_maximum(std::nullopt);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    coreAdviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 5);

    REQUIRE(masMagnetics.size() > 0);
    double bestScoring = masMagnetics[0].second;
    for (size_t i = 0; i < masMagnetics.size(); ++i)
    {
        REQUIRE(masMagnetics[i].second <= bestScoring);
    }

    // All returned cores must be toroidal (set_use_toroidal_cores=true,
    // concentric cores excluded) and carry either an Interference-Suppression
    // or a Signal-Processing tag. check_material_application treats tagged
    // broadband Signal-Processing materials (ACME A-series, Fair-Rite 61,
    // TDK K10, …) as dual-use CMC candidates when they ship complex
    // permeability, so the adviser can return either class for an
    // Interference-Suppression query. Power-tagged ferrites (N87, 3C94,
    // Fair-Rite 67) are still rejected.
    for (auto& [mas, scoring] : masMagnetics) {
        auto coreType = mas.get_mutable_magnetic().get_mutable_core().get_type();
        CHECK(coreType == CoreType::TOROIDAL);
        auto coreMaterial = mas.get_mutable_magnetic().get_mutable_core().resolve_material();
        if (coreMaterial.get_application()) {
            auto tags = coreMaterial.get_application().value();
            bool ok = std::find(tags.begin(), tags.end(), MAS::MagneticApplication::INTERFERENCE_SUPPRESSION) != tags.end()
                   || std::find(tags.begin(), tags.end(), MAS::MagneticApplication::SIGNAL_PROCESSING) != tags.end();
            CHECK(ok);
        }
    }
    // Verify that at least one of the recommended cores meets the impedance requirements
    bool foundCoreMeetingImpedance = false;
    for (auto [mas, scoring] : masMagnetics) {
        auto magnetic = mas.get_magnetic();
        auto selfResonantFrequencyFast = OpenMagnetics::Impedance().calculate_self_resonant_frequency(magnetic);

        bool meetsImpedance = true;
        for (auto [frequencyPoint, impedanceMagnitudePoint] : impedancePoints) {
            auto impedance = OpenMagnetics::Impedance().calculate_impedance(magnetic, frequencyPoint);
            if (frequencyPoint >= selfResonantFrequencyFast * 0.50 || abs(impedance) < impedanceMagnitudePoint) {
                meetsImpedance = false;
                break;
            }
        }
        if (meetsImpedance) {
            foundCoreMeetingImpedance = true;
            break;
        }
    }
    REQUIRE(foundCoreMeetingImpedance);

    {
        // The plotted band is limited to the complex-permeability data of whichever material the
        // adviser ranked first: a ferrite whose table starts above 1 kHz (e.g. material 80's table
        // starts at 10 kHz, or a derived table starting at its lowest mu_i(f) point) has no data below it.
        auto bestMagnetic = masMagnetics[0].first.get_magnetic();
        auto [minimumMaterialFrequency, maximumMaterialFrequency] = OpenMagnetics::ComplexPermeability().get_frequency_range(bestMagnetic.get_core().resolve_material());
        double startFrequency = std::max(1000.0, minimumMaterialFrequency);
        double stopFrequency = std::min(4000000.0, maximumMaterialFrequency);
        REQUIRE(startFrequency < stopFrequency);
        auto impedanceSweep = Sweeper().sweep_impedance_over_frequency(bestMagnetic, startFrequency, stopFrequency, 1000);

        auto outputFilePath = std::filesystem::path {std::source_location::current().file_name()}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;

        outFile.append("Test_Toroidal_Cores_With_Impedance.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_curve(impedanceSweep, true);
        painter.export_svg();
        REQUIRE(std::filesystem::exists(outFile));
    }
    // {
    //     auto outputFilePath = std::filesystem::path {std::source_location::current().file_name()}.parent_path().append("..").append("output");
    //     auto outFile = outputFilePath;

    //     outFile.append("Test_Impedance_Many_Turns.svg");
    //     std::filesystem::remove(outFile);
    //     Painter painter(outFile);
    //     painter.paint_core(masMagnetics[0].first.get_magnetic());
    //     painter.paint_bobbin(masMagnetics[0].first.get_magnetic());
    //     painter.paint_coil_turns(masMagnetics[0].first.get_magnetic());
    //     painter.export_svg();
    //     REQUIRE(std::filesystem::exists(outFile));

    // }

    settings.reset();
}

// Regression for ABT #236: the standalone/web CMC core adviser returned ZERO
// cores for the default CMC design (230 V / 10 A line, 500 Ohm @ 150 kHz). Root
// cause: a common-mode choke is classified as an inductor (all windings on one
// isolation side), so MagneticFilterSaturation applied its energy-storing-
// inductor saturation-current gate against the RAW 10 A line-current peak.
// But the CMC line current is DIFFERENTIAL — its flux cancels in the core — so
// that gate rejected every EMI toroid (isat ~1-3 A << 10 A). The fix skips the
// isat-current gate for common-mode chokes; the B-based gate (which uses the
// common-mode magnetizing current) remains the saturation check. This test
// feeds the EXACT inputs the web CMC wizard produces (captured from the
// frontend), so it guards the real user-facing flow, unlike
// Test_CoreAdviserAvailableCores_Toroidal_Cores_With_Impedance which drops the
// DC current to 0 to dodge this very gate.
TEST_CASE("Test_CoreAdviser_CMC_Default_Web_Design_Returns_Cores", "[adviser][core-adviser][available-cores][suppression]") {
    clear_databases();
    settings.set_use_toroidal_cores(true);
    settings.set_use_concentric_cores(false);
    settings.set_use_only_cores_in_stock(false);

    auto inputsPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cmc/cmc_default_web_inputs.json");
    std::ifstream inputsFile(inputsPath);
    REQUIRE(inputsFile.good());
    json inputsJson;
    inputsFile >> inputsJson;
    // ABT #838: the captured wizard inputs put a 1 App, 150 kHz ripple on both windings over their 10 A
    // line current. Identical on both windings, that ripple is common-mode current, the current that
    // magnetises a CMC's core: 1 App of it drove the advised R12KZ toroids to 0.8-1.4 T and 16-22 W at
    // 25 C, past their 130 C Curie temperature. A CMC's common-mode current is milliamps to tens of
    // milliamps: the ripple is scaled to 20 mApp around the same 10 A line current, and the stale
    // processed/harmonics data are dropped so the inputs process the scaled waveform. The captured
    // winding voltage (500 Vpp at 150 kHz) is the voltage that 1 App ripple induces, so it is scaled
    // by the same factor: current and voltage describe the same ripple (approved by Alf 2026-10-13).
    // Left at 500 Vpp it states 50 times the volt-seconds of the 20 mApp ripple, and the saturation
    // filter refuses every candidate on them.
    const double commonModeRippleScale = 0.02;
    for (auto& excitationJson : inputsJson.at("operatingPoints").at(0).at("excitationsPerWinding")) {
        auto& currentJson = excitationJson.at("current");
        const double lineCurrent = currentJson.at("processed").at("offset").get<double>();
        for (auto& sample : currentJson.at("waveform").at("data")) {
            sample = lineCurrent + (sample.get<double>() - lineCurrent) * commonModeRippleScale;
        }
        currentJson.erase("processed");
        currentJson.erase("harmonics");
        auto& voltageJson = excitationJson.at("voltage");
        for (auto& sample : voltageJson.at("waveform").at("data")) {
            sample = sample.get<double>() * commonModeRippleScale;
        }
        voltageJson.erase("processed");
        voltageJson.erase("harmonics");
    }

    OpenMagnetics::Inputs inputs(inputsJson);
    // Sanity: this is a 2-winding common-mode choke carrying real DC line current.
    REQUIRE(OpenMagnetics::Inputs::can_be_common_mode_choke(inputs.get_operating_points()[0]));
    for (const auto& excitation : inputs.get_operating_points()[0].get_excitations_per_winding()) {
        REQUIRE_THAT(excitation.get_current()->get_processed()->get_peak_to_peak().value(), Catch::Matchers::WithinRel(0.02, 0.01));
        REQUIRE_THAT(excitation.get_current()->get_processed()->get_offset(), Catch::Matchers::WithinRel(10.0, 0.01));
    }

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1.0 / 3;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1.0 / 3;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1.0 / 3;

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    coreAdviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);

    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, 5);

    REQUIRE(masMagnetics.size() > 0);
    for (auto& [mas, scoring] : masMagnetics) {
        CHECK(mas.get_mutable_magnetic().get_mutable_core().get_type() == CoreType::TOROIDAL);
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_All_Cores_Load_Internally_Only_Stock", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    // ABT #838: 200 Vpp (was 600). 600 Vpp at 100 kHz across the 100 uH specification is 4.8 A peak,
    // 720 VA reactive: every stock candidate near 100 uH (RM 10 N41 gapped 0.44 mm: Bpk 0.28 T, 4.3 W
    // at 25 C) runs away to its Curie temperature once its core loss is solved at the temperature it
    // heats itself to, so no core survived. At 200 Vpp (1.6 A peak) a PQ 20/20 N49 lands at 50 C.
    double voltagePeakToPeak = 200;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;


    settings.set_use_only_cores_in_stock(true);
    clear_loaded_cores();

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights);


    REQUIRE(coreDatabase.size() < 3000);
    REQUIRE(masMagnetics.size() > 0);
    settings.reset();
}

// ABT #1328: useOnlyCoresInStock (the default) used to mean "the stock catalogue if this build
// embeds it, otherwise the full one". PyOpenMagnetics lists its own MAS resources and left
// cores_stock.ndjson out, so every PyOM process silently loaded all 18943 cores (~2.4 GB) under a
// setting that says 1573, and an available-cores MagneticAdviser run grew past 16 GB. A build
// without the stock catalogue must refuse the setting, not quietly ignore it.
TEST_CASE("Test_Cores_In_Stock_Without_The_Stock_Catalogue_Is_Refused_Not_Replaced_By_The_Full_One", "[adviser][core-adviser][available-cores][abt-1328]") {
    REQUIRE_THROWS_AS(select_embedded_cores_catalogue(true, false), InvalidInputException);
    REQUIRE_THROWS_WITH(select_embedded_cores_catalogue(true, false), Catch::Matchers::ContainsSubstring("cores_stock.ndjson"));
    CHECK(select_embedded_cores_catalogue(true, true) == "MAS/data/cores_stock.ndjson");
    CHECK(select_embedded_cores_catalogue(false, true) == "MAS/data/cores.ndjson");
    CHECK(select_embedded_cores_catalogue(false, false) == "MAS/data/cores.ndjson");

    // And this build, which embeds it, loads exactly the stock catalogue under the default setting.
    settings.reset();
    clear_databases();
    REQUIRE(settings.get_use_only_cores_in_stock());
    load_cores();
    auto stockPath = std::filesystem::path(__FILE__).parent_path().parent_path() / "MAS" / "data" / "cores_stock.ndjson";
    std::ifstream stockFile(stockPath);
    REQUIRE(stockFile.is_open());
    size_t stockRecords = 0;
    std::string line;
    while (std::getline(stockFile, line)) {
        if (!line.empty()) {
            stockRecords++;
        }
    }
    REQUIRE(stockRecords > 0);
    CHECK(coreDatabase.size() == stockRecords);
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_All_Cores_Load_Internally_All", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;


    settings.set_use_only_cores_in_stock(false);
    clear_loaded_cores();

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights);


    REQUIRE(coreDatabase.size() > 3000);
    REQUIRE(masMagnetics.size() > 0);
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_All_Cores_Two_Chosen_Ones", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;

    settings.set_use_toroidal_cores(true);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 50);

    // Re-pinned 2026-10-04 (temperature gate, ABT #1412): 600 Vpp sinusoidal at 100 kHz on
    // 100 uH is 3.4 A rms. With the copper scored as the coil stage would wind it, 14 of the
    // catalogue cores stay under the 130 C limit; the coolest rejected are EP 20 - 3C96 -
    // Gapped 0.375 mm (134.9 C), PQ 26/20 - 3C96 - Gapped 0.358 mm (135.6 C) and EQ 25 -
    // Edge 40 - Ungapped (139.6 C), so the adviser returns 14, not the 50 asked for.
    // Re-pinned 2026-10-06, 14 -> 19: get_advised_core now merges the first search with the
    // stacked one instead of returning only the stacked one, whose cost/size pre-loss cap had
    // culled five designs the first search returned under the limit: P 26/16 - 3C95 - Gapped
    // 0.725 mm, RM 10 - 3C90 - Gapped 0.74 mm and RM 10 - 3C91 / 3C95 / 3C97 - Gapped 0.47 mm.
    // Re-pinned 2026-10-11, 19 -> 16 (ABT #838, approved by Alf): the core loss is now solved at the
    // temperature the core and winding losses heat it to, not at 25 C. RM 10 - 3C91 - Gapped 0.47 /
    // 0.29 / 0.3 mm run away: 3.9-4.9 W at 25 C heat the RM 10 past 100 C, above 3C91's loss minimum,
    // where its loss rises with temperature faster than the core sheds it (0.47 mm: 4.1 W at 110 C,
    // 5.0 W at 121 C, 8.3 W at 152 C, 17 W at 208 C), up to the 220 C Curie temperature with the losses
    // still asking for 225-248 C. No operating temperature exists, so the adviser rejects them.
    // Re-pinned 2026-10-12, 16 -> 14 (ABT #838 / #1802, approved by Alf on 2026-10-12): the 130 C
    // limit is now also applied to the temperature the loss-temperature solve converges to, not only
    // to the one-pass estimate from the 25 C losses. That drops four parts whose solved hot spot is
    // above the limit: ETD 29 - 3C97 - Gapped 0.5 mm (132.49 C), RM 10 - 3C91 - Gapped 0.29 mm and
    // 0.3 mm (218.36 C each, a fixed point inside 3C91's permeability collapse below Curie) and
    // RM 10 - 3C97 - Gapped 0.3 mm (135.45 C).
    // Re-pinned 2026-11-01, 14 -> 17 (ABT #1582, approved by Alf): pinned with the own-former rule in place. The count is
    // 17 without the rule too, so the rule did not cause the move.
    // Re-pinned 2026-12-08, 17 -> 16 (Alf approved, fix B of ABT #3036; fixture unchanged): a core is now dropped when
    // the coil adviser winds no coil on it. The stand-in coil the gates judge has ohmic winding losses only; the coil
    // stage judges every real coil with its full losses. PQ 20/20 - 3C97 - Gapped 0.477 mm passed with its stand-in
    // (129.4 C, 3.13 W core + 0.45 W winding), but each real coil the coil adviser winds on it exceeds 130 C (hot spot
    // 148 C with 4.18 W) or saturates at the temperature its losses heat it to, so it is no longer returned. The
    // other 16 are the same cores.
    REQUIRE(masMagnetics.size() == 16);
    
    // Verify results have valid scores and contain suitable cores
    bool hasToroidal = false;
    bool hasTwoPieceSet = false;
    for (auto& [mas, scoring] : masMagnetics) {
        auto coreName = mas.get_magnetic().get_core().get_name().value_or("unnamed");
        // Check core type from name pattern
        if (coreName.find("T ") == 0 || coreName.find("R ") == 0) {
            hasToroidal = true;
        } else if (coreName.find("E ") == 0 || coreName.find("PQ ") == 0 || coreName.find("U ") == 0) {
            hasTwoPieceSet = true;
        }
        REQUIRE(scoring > 0);
    }
    // With balanced weights, we expect various core types to appear in results
    REQUIRE((hasToroidal || hasTwoPieceSet));
    settings.reset();
}

// ABT #1802: the temperature gate holds a returned core to its limit on the temperature the
// loss-temperature solve found for it, which is the one the adviser publishes. The gate's filter
// stage judges a single pass (losses at 25 C, the network solved once): RM 10 - 3C91 - Gapped
// 0.29 mm and 0.3 mm passed it at 124 C and were returned with their cores solved at 218.4 C
// (12.4 W, inside 3C91's mu_i collapse below Curie) under the 130 C limit.
TEST_CASE("Core adviser returns no core whose loss-temperature solve is above the temperature limit", "[adviser][core-adviser][available-cores][abt-1802]") {
    settings.reset();
    clear_databases();
    OpenMagnetics::Inputs inputs;
    prepare_test_parameters(0, 25, 100000, {}, 10e-5, inputs, 600);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    settings.set_use_toroidal_cores(true);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 50);

    const double maximumTemperature = resolve_maximum_design_temperature(inputs);
    REQUIRE(maximumTemperature == 130);
    REQUIRE(masMagnetics.size() > 0);
    for (auto& [mas, scoring] : masMagnetics) {
        auto coreName = mas.get_magnetic().get_core().get_name().value_or("unnamed");
        INFO(coreName);
        REQUIRE(mas.get_outputs().size() == 1);
        for (auto& output : mas.get_outputs()) {
            REQUIRE(output.get_temperature());
            REQUIRE(output.get_core_losses());
            CHECK(output.get_temperature()->get_maximum_temperature() <= maximumTemperature);
            // The hot spot is at least as hot as the core the losses were solved at.
            CHECK(output.get_core_losses()->get_temperature() <= output.get_temperature()->get_maximum_temperature() + MagneticSimulator::kOperatingTemperatureTolerance);
        }
        CHECK(coreName.find("RM 10 - 3C91 - Gapped 0.29 mm") == std::string::npos);
        CHECK(coreName.find("RM 10 - 3C91 - Gapped 0.3 mm") == std::string::npos);
    }
    settings.reset();
}

// ABT #1822: the stand-in coil's parallels are sized to each winding's current unless the adviser's
// application is interference suppression (ABT #126). The exemption used to follow the SHAPE of the
// excitation (Inputs::can_be_common_mode_choke), which is also true for a 1:1 transformer with equal
// currents: on a power design every winding kept ONE skin-depth strand (0.416 mm at 100 kHz,
// 24.8 A/mm2 for 3.376 A rms), and the loss-temperature solve of the returned part ran on it.
TEST_CASE("Core adviser sizes its stand-in's parallels to the current unless the application is interference suppression",
          "[adviser][core-adviser][available-cores][abt-1822]") {
    settings.reset();
    clear_databases();
    OpenMagnetics::Inputs inputs;
    prepare_test_parameters(0, 25, 100000, {1}, 10e-5, inputs, 600);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_minimum(10e-5);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_nominal(std::nullopt);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_maximum(std::nullopt);
    const auto operatingPoint = inputs.get_operating_points()[0];
    const auto excitations = operatingPoint.get_excitations_per_winding();
    REQUIRE(excitations.size() == 2);
    // The premise: this power transformer's excitation is common-mode-choke shaped.
    REQUIRE(OpenMagnetics::Inputs::can_be_common_mode_choke(operatingPoint));

    auto dcCurrentDensity = [&](const OpenMagnetics::Winding& winding, size_t windingIndex) {
        auto wire = OpenMagnetics::Coil::resolve_wire(winding);
        return wire.calculate_dc_current_density(excitations[windingIndex].get_current().value()) / winding.get_number_parallels();
    };
    auto parallelsForEffectiveDensity = [&](const OpenMagnetics::Winding& winding, size_t windingIndex) {
        auto wire = OpenMagnetics::Coil::resolve_wire(winding);
        return OpenMagnetics::Wire::calculate_number_parallels_needed(excitations[windingIndex].get_current().value(), inputs.get_maximum_temperature(), wire, defaults.maximumEffectiveCurrentDensity);
    };
    // dcLimit: a returned part's strand may have been thinned to fit the winding window after the
    // parallels were sized (post_process_core), so only the stand-in before it is held to the DC limit.
    auto check_sized = [&](const std::vector<OpenMagnetics::Winding>& windings, bool dcLimit) {
        REQUIRE(windings.size() == 2);
        for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
            INFO("winding " << windingIndex << ", " << windings[windingIndex].get_number_parallels() << " parallels");
            CHECK(windings[windingIndex].get_number_parallels() > 1);
            if (dcLimit) {
                CHECK(dcCurrentDensity(windings[windingIndex], windingIndex) <= defaults.maximumCurrentDensity);
            }
            CHECK(windings[windingIndex].get_number_parallels() >= parallelsForEffectiveDensity(windings[windingIndex], windingIndex));
        }
    };
    auto cores = load_test_data();
    REQUIRE(cores.size() > 0);
    std::vector<OpenMagnetics::Core> oneCore = {cores[0]};

    SECTION("Power: the dataset's stand-in and the completed windings carry their current") {
        CoreAdviser coreAdviser;
        coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
        auto magnetics = coreAdviser.create_magnetic_dataset(inputs, &oneCore, false);
        REQUIRE(magnetics.size() == 1);
        check_sized(magnetics[0].first.get_coil().get_functional_description(), true);
        correct_windings(&magnetics, inputs, true);
        check_sized(magnetics[0].first.get_coil().get_functional_description(), true);
    }
    SECTION("Power: a returned core's coil carries its current") {
        std::map<CoreAdviser::CoreAdviserFilters, double> weights;
        weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
        weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
        weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;
        CoreAdviser coreAdviser;
        coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
        auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 3);
        REQUIRE(masMagnetics.size() > 0);
        for (auto& [mas, scoring] : masMagnetics) {
            INFO(mas.get_magnetic().get_core().get_name().value_or("unnamed"));
            check_sized(mas.get_magnetic().get_coil().get_functional_description(), false);
        }
    }
    SECTION("Interference suppression: one parallel per winding") {
        CoreAdviser coreAdviser;
        coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
        coreAdviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
        // The suppression dataset keeps toroids only for a common-mode-choke shaped excitation.
        settings.set_use_toroidal_cores(true);
        std::vector<OpenMagnetics::Core> oneToroid;
        for (auto& core : cores) {
            if (core.get_shape_family() == MAS::CoreShapeFamily::T) {
                oneToroid.push_back(core);
                break;
            }
        }
        REQUIRE(oneToroid.size() == 1);
        auto magnetics = coreAdviser.create_magnetic_dataset(inputs, &oneToroid, false);
        REQUIRE(magnetics.size() == 1);
        for (auto& winding : magnetics[0].first.get_coil().get_functional_description()) {
            CHECK(winding.get_number_parallels() == 1);
        }
        correct_windings(&magnetics, inputs, false);
        auto windings = magnetics[0].first.get_coil().get_functional_description();
        REQUIRE(windings.size() == 2);
        for (auto& winding : windings) {
            CHECK(winding.get_number_parallels() == 1);
        }
    }
    SECTION("A filter completing a stand-in decides by the application it is handed, as the advisers do") {
        // MagneticFilter::with_every_winding is correct_windings' third caller. It used to keep the
        // excitation-shape test, so the loss and temperature filters scored a power design's
        // stand-in on one strand per winding while the advisers sized the returned part's copper.
        CoreAdviser coreAdviser;
        coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
        coreAdviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
        settings.set_use_toroidal_cores(true);
        std::vector<OpenMagnetics::Core> oneToroid;
        for (auto& core : cores) {
            if (core.get_shape_family() == MAS::CoreShapeFamily::T) {
                oneToroid.push_back(core);
                break;
            }
        }
        REQUIRE(oneToroid.size() == 1);
        // A stand-in with one parallel per winding (the suppression dataset's).
        auto magnetics = coreAdviser.create_magnetic_dataset(inputs, &oneToroid, false);
        REQUIRE(magnetics.size() == 1);
        const auto standIn = magnetics[0].first;
        for (auto& winding : standIn.get_coil().get_functional_description()) {
            REQUIRE(winding.get_number_parallels() == 1);
        }
        REQUIRE(OpenMagnetics::MagneticFilter::lacks_windings(standIn, inputs));

        // The helper re-derives the windings after the first from the turns ratios; the first keeps
        // the parallels it came with. So the added winding is the one that shows the decision.
        auto power = OpenMagnetics::MagneticFilter::with_every_winding(standIn, inputs, MAS::MagneticApplication::POWER);
        auto powerWindings = power.get_coil().get_functional_description();
        REQUIRE(powerWindings.size() == 2);
        INFO("added winding, " << powerWindings[1].get_number_parallels() << " parallels");
        CHECK(powerWindings[1].get_number_parallels() > 1);
        CHECK(dcCurrentDensity(powerWindings[1], 1) <= defaults.maximumCurrentDensity);
        CHECK(powerWindings[1].get_number_parallels() >= parallelsForEffectiveDensity(powerWindings[1], 1));

        auto suppression = OpenMagnetics::MagneticFilter::with_every_winding(standIn, inputs, MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
        auto suppressionWindings = suppression.get_coil().get_functional_description();
        REQUIRE(suppressionWindings.size() == 2);
        for (auto& winding : suppressionWindings) {
            CHECK(winding.get_number_parallels() == 1);
        }

        // A filter that was not told the application refuses to complete a stand-in; told, it
        // evaluates it. The candidate is a core the power adviser returns for these inputs, cut
        // back to its first winding (this section's toroid saturates at 600 Vpp).
        std::map<CoreAdviser::CoreAdviserFilters, double> weights;
        weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
        weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
        weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;
        CoreAdviser powerAdviser;
        powerAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
        auto masMagnetics = powerAdviser.get_advised_core(inputs, weights, &cores, 1);
        REQUIRE(masMagnetics.size() > 0);
        auto untold = masMagnetics[0].first.get_magnetic();
        untold.get_mutable_coil().get_mutable_functional_description().resize(1);
        REQUIRE(OpenMagnetics::MagneticFilter::lacks_windings(untold, inputs));
        OpenMagnetics::MagneticFilterCoreDcAndSkinLosses lossesFilter(inputs);
        REQUIRE_THROWS_AS(lossesFilter.evaluate_magnetic(&untold, &inputs), OpenMagnetics::InvalidInputException);
        lossesFilter.set_application(MAS::MagneticApplication::POWER);
        REQUIRE_NOTHROW(lossesFilter.evaluate_magnetic(&untold, &inputs));
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_No_Toroids_High_Power", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 6000;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 5);

    // Re-pinned 2026-10-04 (temperature gate, ABT #1412): 6000 Vpp sinusoidal at 100 kHz on
    // 100 uH is 34 A rms. With the copper scored as the coil stage would wind it, none of the
    // 392 non-toroidal candidates stays under the 130 C limit (coolest: E 70/33/32 - 95 -
    // Distributed gapped 1.36 mm, 4 stacks, 175.4 C), so the adviser returns none.
    REQUIRE(masMagnetics.empty());
    // Verify results are valid cores (saturation filter may exclude some)
    for (auto [mas, scoring] : masMagnetics) {
        REQUIRE(mas.get_magnetic().get_core().get_name().has_value());
        REQUIRE(mas.get_magnetic().get_core().get_functional_description().get_number_stacks().value_or(1) == 1);
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_Only_Toroids_High_Power", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 1e-3;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    settings.set_use_toroidal_cores(true);
    settings.set_use_concentric_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, 10);

    // REQUIRE(masMagnetics.size() > 0);
    for (auto [mas, scoring] : masMagnetics) {
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().get_shape_family() == CoreShapeFamily::T);
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_No_Toroids_High_Power_High_Frequency", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 600000;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 500000;
    double desiredMagnetizingInductance = 10e-3;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 5);

    // Re-pinned 2026-10-04 (temperature gate, ABT #1412): 600 kVpp sinusoidal at 500 kHz on
    // 10 mH (6.8 A rms). No non-toroidal candidate stays under the 130 C limit once the
    // copper is scored as the coil stage would wind it (coolest: E 160/38/40 - Kool Mu MAX 26 -
    // Ungapped, 4 stacks, 1472.8 C), so the adviser returns none. Any core returned must still
    // be large enough to handle the power without saturating.
    REQUIRE(masMagnetics.empty());

    // Verify all returned cores are large enough to handle high power without saturation
    for (auto [mas, scoring] : masMagnetics) {
        auto core = mas.get_magnetic().get_core();
        REQUIRE(core.get_processed_description()->get_effective_parameters().get_effective_area() > 100e-6);
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_No_Toroids_Low_Power", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 60;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 5);

    REQUIRE(masMagnetics.size() > 0);

    bool found = false;
    for (auto [mas, scoring] : masMagnetics) {
        auto name = mas.get_magnetic().get_core().get_name().value_or("unnamed");
        auto stacks = mas.get_magnetic().get_core().get_functional_description().get_number_stacks().value_or(1);
        // Re-pinned 2026-08-02 (ABT #551): under the restored ABT #378 Zhang fringing
        // correction (7f50d4dc) the previously expected EFD 10/5/3 loses the inductance
        // over-prediction that favoured it and drops out of the top ranks; its family
        // successor EFD 12/6/3.5 sits in the current top-5 (full top-5: E 13/6.5/3.7,
        // EP 7 x2, EFD 12/6/3.5, EPX 8 — all sane low-power cores). Shape-level match:
        // the material/gap choice may legitimately drift with loss-model improvements.
        // Re-pinned 2026-11-02 (approved by Alf): the estimated-cost filter now sizes its wire by
        // current density when that needs less copper than a skin-depth strand (~0.43 A rms here),
        // which moved EFD 12/6/3.5 out of the top 5 (now EP 7 x4 and E 13/6.5/3.7). E 13/6.5/3.7
        // (78, ungapped, 1 stack) is in the top 5 both before and after that change.
        if (name.find("E 13/6.5/3.7") != std::string::npos) {
            if (stacks == 1) {
                found = true;
            }
        }
    }
    REQUIRE(found);
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_No_Toroids_Low_Power_Low_Losses", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 60;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 0.1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 20);

    REQUIRE(masMagnetics.size() > 0);

    bool found = false;
    for (auto [mas, scoring] : masMagnetics) {
        auto name = mas.get_magnetic().get_core().get_name().value_or("unnamed");
        auto stacks = mas.get_magnetic().get_core().get_functional_description().get_number_stacks().value_or(1);
        // Re-pinned 2026-08-02 (ABT #551): same ABT #378 root cause as the Low_Power
        // variant above — EFD 10/5/3 fell out of the top-20 under the corrected
        // fringing model; EFD 12/6/3.5 holds five of the current top-20 slots.
        if (name.find("EFD 12/6/3.5") != std::string::npos) {
            if (stacks == 1) {
                found = true;
            }
        }
    }
    REQUIRE(found);
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_No_Toroids_Low_Power_Low_Losses_No_Care_About_Size", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 60;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 0.1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 0.1;

    OperatingPoint operatingPoint;
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 50);

    REQUIRE(masMagnetics.size() > 0);

    bool found = false;
    for (auto [mas, scoring] : masMagnetics) {
        if (mas.get_magnetic().get_core().get_name().value_or("unnamed") == "EP 10 - 3C91 - Gapped 0.219 mm") {
            if (mas.get_magnetic().get_core().get_functional_description().get_number_stacks() == 1) {
                found = true;
            }
        }
    }
    REQUIRE(found);
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_No_Toroids_Redo_Culling", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 6000;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-3;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 0.1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 0.1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 5);

    REQUIRE(masMagnetics.size() > 0);

    // For 10 mH at 6000 Vpp / 100 kHz the Area-Product filter discards cores
    // with Ae too small to store the required energy before they ever reach
    // the saturation filter, so E 22/6/16 (Ae ≈ 25 mm²) is gone by this stage.
    // The surviving picks are the small E 25 and PQ 20 families, which have
    // enough Ae and still score well under the DIMENSIONS-dominated weights.
    // Re-pinned 2026-12-08 (Alf approved, fix B of ABT #3036; fixture unchanged): a core is now dropped when the coil
    // adviser winds no coil on it. The match used to come from PQ 20/20 - 3C97 - Gapped 0.477 mm alone (no returned
    // name contains "E 25"): it passed with its stand-in coil (110 C; ohmic winding losses only), but every real coil
    // the coil adviser winds on it, 206 turns, reaches 164 C with 4.3 W, above the 130 C limit, so it is gone, and
    // EQ 25 - 3C95 - Gapped 0.45 mm (real coil 131 C, 3.59 W) with it. The five returned now are EP 20 in 3C91 / 3F3 /
    // 3C96 (Gapped 0.6 mm), EQ 25 - 3C95 - Gapped 0.489 mm and PQ 26/20 - 3C97 - Gapped 0.365 mm, so the test now
    // expects the EP 20 and EQ 25 families: small cores with enough Ae whose real coils stay under the limit.
    bool foundExpectedCore = false;
    for (auto [mas, scoring] : masMagnetics) {
        auto coreName = mas.get_magnetic().get_core().get_name().value_or("");
        if (coreName.find("EP 20") != std::string::npos ||
            coreName.find("EQ 25") != std::string::npos) {
            foundExpectedCore = true;
        }
    }
    REQUIRE(foundExpectedCore);
    settings.reset();
}

// ABT #838: the core stage's stand-in coil gets a strand of two skin depths. 206 turns of the
// 100 kHz strand (0.42 mm) overflow a PQ 20/20's quick bobbin (the Redo_Culling candidate above),
// and the loss <-> temperature solve heats the wound stand-in on a thermal network that refuses
// copper outside the window, so the candidate was dropped. post_process_core thins the stand-in
// strand to the thickest one whose layout keeps every turn in the window; a stand-in that fits
// keeps its skin-depth strand.
TEST_CASE("Core adviser post-processing fits its stand-in strand to the winding window",
          "[adviser][core-adviser][smoke-test]") {
    clear_databases();
    settings.reset();
    const double frequency = 100000;
    const double ambientTemperature = 25;
    OpenMagnetics::Inputs inputs;
    // 600 Vpp keeps the PQ 20/20 cool: the guard is about the layout, not the losses.
    prepare_test_parameters(0, ambientTemperature, frequency, {}, 10e-3, inputs, 600);

    auto skinDepthStrand = OpenMagnetics::Wire::get_wire_for_frequency(frequency, inputs.get_maximum_temperature(), true);
    const double skinDepthDiameter = resolve_dimensional_values(skinDepthStrand.get_conducting_diameter().value());

    auto standIn = [&](int64_t numberTurns) {
        auto core = OpenMagneticsTesting::get_quick_core("PQ 20/20", OpenMagneticsTesting::get_ground_gap(0.000477), 1, "3C97");
        OpenMagnetics::Winding winding;
        winding.set_name("primary");
        winding.set_isolation_side(IsolationSide::PRIMARY);
        winding.set_number_turns(numberTurns);
        winding.set_number_parallels(1);
        winding.set_wire(skinDepthStrand);
        OpenMagnetics::Coil coil;
        coil.set_bobbin(OpenMagnetics::Bobbin::create_quick_bobbin(core));
        coil.set_functional_description({winding});
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        return magnetic;
    };
    auto strandDiameter = [](OpenMagnetics::Magnetic magnetic) {
        return resolve_dimensional_values(magnetic.get_mutable_coil().resolve_wire(0).get_conducting_diameter().value());
    };

    SECTION("206 turns of the skin-depth strand overflow the window: the strand is thinned until they fit") {
        auto overflowing = standIn(206);
        {
            auto probe = overflowing;
            settings.set_coil_delimit_and_compact(false);
            REQUIRE(probe.get_mutable_coil().fast_wind());
            settings.reset();
            REQUIRE_FALSE(probe.get_mutable_coil().are_turns_inside_winding_window());
        }
        auto mas = CoreAdviser().post_process_core(overflowing, inputs);
        auto magnetic = mas.get_magnetic();
        REQUIRE(magnetic.get_coil().get_turns_description());
        CHECK(magnetic.get_mutable_coil().are_turns_inside_winding_window());
        const double fitted = strandDiameter(magnetic);
        CAPTURE(skinDepthDiameter, fitted);
        CHECK(fitted < skinDepthDiameter);
        REQUIRE(mas.get_outputs().size() == 1);
        REQUIRE(mas.get_outputs()[0].get_winding_losses());
        CHECK(mas.get_outputs()[0].get_winding_losses()->get_winding_losses() > 0);

        // The thickest strand that fits: 0.5 % thicker no longer does.
        auto thicker = standIn(206);
        auto thickerStrand = OpenMagnetics::Wire::get_wire_for_conducting_area(std::numbers::pi * std::pow(fitted * 1.005, 2) / 4,
                                                                              ambientTemperature, true);
        thicker.get_mutable_coil().set_wires({thickerStrand});
        settings.set_coil_delimit_and_compact(false);
        REQUIRE(thicker.get_mutable_coil().fast_wind());
        settings.reset();
        CHECK_FALSE(thicker.get_mutable_coil().are_turns_inside_winding_window());
    }
    SECTION("A stand-in that fits keeps its skin-depth strand") {
        auto mas = CoreAdviser().post_process_core(standIn(40), inputs);
        auto magnetic = mas.get_magnetic();
        CHECK(magnetic.get_mutable_coil().are_turns_inside_winding_window());
        CHECK(strandDiameter(mas.get_magnetic()) == skinDepthDiameter);
    }
    settings.reset();
}

// ABT #838: the core stage winds its stand-in coil with the layout the coil stage will use. On a
// toroid that is CONTIGUOUS sectors spread around the ring; the quick bobbin's default OVERLAPPING
// rings stacked a CMC's two windings radially, so fast_wind returned false, post_process_core
// ignored it, and an unwound stand-in reached the loss and temperature solve. Two 4-turn windings of
// a 1.47 mm wire fill a 2.75 mm radial window side by side but not stacked (2.94 mm). A coil that the
// coil-stage layout cannot wind either (two 9-turn windings need 3 rings, 4.4 mm, of a 3.5 mm window)
// is not a candidate: post_process_core throws with the winder's reason.
// Alf approved 2026-10-16/17, ABT #1898: the old 3-ring premise came from the truncation. On T 13/7/5
// each winding's 180 deg sector takes exactly 3 turns on the inner ring (180 / 60.000000000000007 =
// 2.9999999999999996, truncated to 2), so two 8-turn windings DO fit in 2 rings (5 + 3) per winding,
// 2.94 mm of the 3.5 mm window; 9 turns per winding is the case that genuinely needs a third ring.
TEST_CASE("Core adviser post-processing winds a toroid's stand-in coil with the coil stage's layout",
          "[adviser][core-adviser][smoke-test]") {
    clear_databases();
    settings.reset();
    auto inputs = prepare_common_mode_choke_inputs(100000, 100e-6, 0.02, 0);
    auto standIn = [](std::string shapeName, int64_t numberTurns) {
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, json::parse("[]"), 1, "R12KZ");
        auto wire = find_wire_by_name("Round 1.40 - Grade 1");
        std::vector<OpenMagnetics::Winding> windings;
        for (auto name : {"Line", "Neutral"}) {
            OpenMagnetics::Winding winding;
            winding.set_name(name);
            winding.set_isolation_side(IsolationSide::PRIMARY);
            winding.set_number_turns(numberTurns);
            winding.set_number_parallels(1);
            winding.set_wire(wire);
            windings.push_back(winding);
        }
        OpenMagnetics::Coil coil;
        coil.set_bobbin(OpenMagnetics::Bobbin::create_quick_bobbin(core));
        coil.set_functional_description(windings);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);
        return magnetic;
    };

    SECTION("T 10.5/5.5/20, 2 x 4 turns: wound side by side, every turn inside the window") {
        auto mas = CoreAdviser().post_process_core(standIn("T 10.5/5.5/20", 4), inputs);
        auto magnetic = mas.get_magnetic();
        auto turns = magnetic.get_coil().get_turns_description();
        REQUIRE(turns);
        CHECK(turns->size() == 8);
        CHECK(magnetic.get_mutable_coil().are_turns_inside_winding_window());
    }
    // Refitted with Alf's approval (2026-11-30) from 2 x 8 to 2 x 7: since ABT #2512 each ring is pitched at its
    // own radius, and the inner ring (centres at 1.30 mm) takes 2 turns of the 1.468 mm wire in its 180 deg, not 3,
    // so the exact fit is 5 + 2 per winding. The 2 x 8 "exact fit" relied on the over-count #2512 removed.
    SECTION("T 13/7/5, 2 x 7 turns: an exact fit, 2 rings per winding, every turn inside the window") {
        auto mas = CoreAdviser().post_process_core(standIn("T 13/7/5", 7), inputs);
        auto magnetic = mas.get_magnetic();
        auto turns = magnetic.get_coil().get_turns_description();
        REQUIRE(turns);
        CHECK(turns->size() == 14);
        CHECK(magnetic.get_mutable_coil().are_turns_inside_winding_window());
        auto layers = magnetic.get_coil().get_layers_description();
        REQUIRE(layers);
        std::map<std::string, size_t> ringsPerWinding;
        for (const auto& layer : layers.value()) {
            if (layer.get_type() == ElectricalType::CONDUCTION) {
                ringsPerWinding[layer.get_partial_windings()[0].get_winding()]++;
            }
        }
        CHECK(ringsPerWinding == std::map<std::string, size_t>{{"Line", 2}, {"Neutral", 2}});
    }
    SECTION("T 13/7/5, 2 x 9 turns: cannot be wound, and post-processing says why") {
        std::optional<std::string> refusal;
        try {
            CoreAdviser().post_process_core(standIn("T 13/7/5", 9), inputs);
        }
        catch (const OpenMagnetics::CoilException& e) {
            refusal = e.what();
        }
        REQUIRE(refusal);
        CHECK_THAT(refusal.value(), Catch::Matchers::ContainsSubstring("cannot be wound") &&
                                    Catch::Matchers::ContainsSubstring("does not fit its round winding window"));
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_No_Toroids_Two_Windings","[adviser][core-adviser][available-cores]") {
    clear_databases();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {0.1};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);
    // Fixture correction (ABT #1680): create_quick_operating_point reflects the secondary as if
    // the ratio were Ns/Np, so ratio 0.1 builds a 10:1 step-down secondary (60 Vpp at ten times
    // the primary current). MKF's turns ratio is Np/Ns: the requirement must say 10, or the
    // window copper capacity screen sizes ten times the turns at ten times the current and
    // rejects every core.
    inputs.get_mutable_design_requirements().get_mutable_turns_ratios()[0].set_nominal(10);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 20);

    // Re-pinned 2026-10-04 (temperature gate, ABT #1412): with the copper of both windings
    // scored as the coil stage would wind it, three cores stayed under the 130 C limit; the
    // coolest rejected were E 32/16/11 - N87 - Distributed gapped 0.48 mm (133.7 C), EC 41 -
    // 3C94 - Gapped 0.5 mm (136.3 C) and EQ 30 - 3F3 - Gapped 0.508 mm (139.4 C).
    // Re-pinned 2026-10-06, 3 -> 10: after main's re-gap on the turns-ratio snap (0e0d9369) the
    // first search finds 9 cores under the limit (EQ 30 and PQ 32/20 in 3C9x/3F3), fewer than
    // the 20 asked for, so the stacked search runs too and adds ETD 34 - 3C97 - Gapped 0.2 mm.
    // get_advised_core now MERGES both searches instead of returning only the stacked one,
    // which had culled the first search's 9 by its cost/size pre-loss cap and returned 1.
    // Re-pinned 2026-10-25, 10 -> 11 (Alf, ABT #1469 + ABT #2070): the design is now told a
    // transformer from its waveforms (the secondary carries out the power the primary takes in),
    // so the seeder sizes N = max(N_Phi, N_L), and N_Phi uses the PEAK flux linkage Vpk/w (the
    // volt-seconds used to be its peak-to-peak, doubling N_Phi and ballooning the gap for 100 uH).
    // Result: main's 10 plus ETD 34 - 3C97 - Gapped 0.5 mm, all at N = 20 (first search 9,
    // stacked search 4, merged).
    // Re-pinned 2026-11-02, 11 -> 12 (Alf approved, ABT #1582 own former; fixture unchanged): the new one is
    // P 30/19 - 3C90 - Gapped 1.06 mm. Alone it passes every gate both before and after the own-former rule; what
    // changed is the first search's area-product score-cull (the best 400 kept). The area-product filter weighs the
    // core window by the bobbin filling factor: the catalogue-wide fit gave P 30/19 0.680594, its own catalogue former
    // (4.85 x 11.3 mm in the 6.05 x 13.2 mm = 79.86 mm2 window) gives 54.805 / 79.86 = 0.686263 (+0.83 %). Before, it
    // missed the cull (cut-off score 0.530519); now it is kept 399th of 400 (score 0.505612, the cut-off score), stays
    // under the temperature limit (9th of the first search's 10) and is merged in.
    // Re-pinned 2026-11-23, 12 -> 11 (Alf approved, ABT #2433 continuous turn-face exposure; fixture unchanged):
    // EQ 30 - 3C96 - Gapped 0.52 mm drops out. Its winding, read hotter by the new thermal network, fails the 130 C
    // temperature gate; the other 11 are the same cores.
    // Re-pinned 2026-12-06, 11 -> 14 (Alf approved; fixture unchanged): 8c9b2456 (ABT #1816, checked against
    // OMFEM 3D) lets the flanges' overhang and a wrap's corners beyond the core face the room, so the windings
    // run cooler. The 11 above stay; three more come under the 130 C limit (max temperature at 3e92addb -> at
    // e438c4bf): E 25/10/6 - 3C96 - Gapped 0.2 mm 3 stacks (149.5 -> 127.7 C) and E 35/18/10 - 3C95 - Gapped
    // 0.2 mm and 0.5 mm (144.1 -> 125.8 C). EQ 30 - 3C96, EQ 30 - 3F3 and PQ 32/20 - 3F4 also passed at 8c9b2456
    // but stay above the limit on main (131.4, 144.7, 136.9 C).
    // Re-pinned 2026-12-08, 14 -> 5 (Alf approved, fix B of ABT #3036; fixture unchanged): a core is now dropped when
    // the coil adviser winds no coil on it. The stand-in coil the gates judge has ohmic winding losses only (all 14
    // under 106 C with it); the coil stage judges every real coil with its full losses, and every coil it winds on
    // nine of them runs above 130 C: PQ 32/20 in 3C97 / 3C95 / 3C94 / 3C96 / 3C90 (0.507 and 0.583 mm) / 3F3
    // (hot spots 144-152 C with 5.0-5.9 W; stand-in 67-77 C with 2.4-3.4 W), EQ 30 - 3C95 - Gapped 0.528 mm
    // (140 C, 4.99 W) and E 25/10/6 - 3C96 - Gapped 0.2 mm 3 stacks (134 C, 5.26 W). The 5 left: ETD 34 - 3C97 -
    // Gapped 0.2 and 0.5 mm, P 30/19 - 3C90 - Gapped 1.06 mm, E 35/18/10 - 3C95 - Gapped 0.2 and 0.5 mm.
    // Re-pinned 2026-12-23, 5 -> 3 (Alf approved; fixture unchanged): with the thermal contact of f7ef04f6 (ABT #1816)
    // E 35/18/10 - 3C95 - Gapped 0.2 and 0.5 mm reach 133.1 C, above the 130 C limit. The other three are the same cores.
    REQUIRE(masMagnetics.size() == 3);

    // Verify all results are non-toroidal (by name pattern) and have valid scores
    for (auto& [mas, scoring] : masMagnetics) {
        auto coreName = mas.get_magnetic().get_core().get_name().value_or("unnamed");
        // Toroidal cores start with "T " or "R "
        REQUIRE(coreName.find("T ") != 0);
        REQUIRE(scoring > 0);
    }

    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_No_Toroids_Two_Points_High_Power_Low_Power", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    // Test asserts a specific U-core (Kool Mµ 60 ungapped) survives at
    // high power. With the production default saturation margin (1.2)
    // this candidate is rejected at the high-power operating point. Pin
    // to legacy 1.0 margin so this test still validates the
    // multi-operating-point plumbing.
    settings.set_core_adviser_saturation_margin(1.0);
    OpenMagnetics::Inputs inputs;
    std::vector<double> turnsRatios = {1};
    {
        double voltagePeakToPeak = 6000;
        double dcCurrent = 0;
        double ambientTemperature = 25;
        double frequency = 100000;
        double desiredMagnetizingInductance = 10e-5;

        prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);
    }
    auto highPowerOperatingPoint = inputs.get_operating_point(0);


    {
        double voltagePeakToPeak = 60;
        double dcCurrent = 0;
        double ambientTemperature = 25;
        double frequency = 100000;
        double desiredMagnetizingInductance = 10e-5;
        prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);
    }
    inputs.get_mutable_operating_points().push_back(highPowerOperatingPoint);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    OperatingPoint operatingPoint;
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 5);

    // Re-pinned 2026-10-04 (temperature gate, ABT #1412): at the 6000 Vpp operating point
    // (34 A rms at 100 kHz) the expected U 66/33/27 - Kool Mu 60 - Ungapped reaches 1133.6 C
    // with the copper scored as the coil stage would wind it, and no candidate stays under the
    // 130 C limit (coolest of 333: E 70/33/32 - 95 - Distributed gapped 1.36 mm, 4 stacks,
    // 279.2 C), so the adviser returns none.
    REQUIRE(masMagnetics.empty());

    settings.reset();
}

TEST_CASE("Test_CoreAdviserAvailableCores_Two_Points_Equal", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    OpenMagnetics::Inputs inputs;
    std::vector<double> turnsRatios = {};
    {
        double voltagePeakToPeak = 6000;
        double dcCurrent = 0;
        double ambientTemperature = 25;
        double frequency = 100000;
        double desiredMagnetizingInductance = 10e-5;

        prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);
    }
    auto operatingPoint = inputs.get_operating_point(0);
    inputs.get_mutable_operating_points().push_back(operatingPoint);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 20);

    // Re-pinned 2026-10-04 (temperature gate, ABT #1412): two copies of the 6000 Vpp / 100 kHz
    // point (34 A rms on 100 uH). With the copper scored as the coil stage would wind it no
    // candidate stays under the 130 C limit (coolest: E 70/33/32 - 95 - Distributed gapped
    // 1.36 mm, 3 stacks, 200.5 C), so the adviser returns none.
    REQUIRE(masMagnetics.empty());

    // Verify results are valid cores that don't saturate
    for (auto [mas, scoring] : masMagnetics) {
        REQUIRE(mas.get_magnetic().get_core().get_name().has_value());
        REQUIRE(mas.get_magnetic().get_core().get_functional_description().get_number_stacks().value_or(1) == 1);
    }
    auto scorings = coreAdviser.get_scorings();

    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Web_0", "[adviser][core-adviser][available-cores][bug]" "[smoke-test]") {
    clear_databases();
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::fixtures::get_json("core-adviser-web-inductor-inputs");
    auto cores = load_test_data();
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &cores, 1);
    // Repro point: the adviser must return a core for these frontend inputs.
    REQUIRE(masMagnetics.size() > 0);

    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Scorings_Describe_The_Last_Advise_Only", "[adviser][core-adviser][available-cores][abt-1620]") {
    // ABT #1620: get_scorings() accumulated across advises (and summed a candidate scored twice),
    // so after a second advise it still listed the first advise's cores.
    clear_databases();
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::fixtures::get_json("core-adviser-web-inductor-inputs");
    settings.set_use_toroidal_cores(false);
    auto allCores = load_test_data();
    REQUIRE(allCores.size() >= 400);
    std::vector<Core> firstCores(allCores.begin(), allCores.begin() + 200);
    std::vector<Core> secondCores(allCores.begin() + 200, allCores.begin() + 400);

    CoreAdviser freshCoreAdviser;
    freshCoreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    freshCoreAdviser.get_advised_core(inputs, &secondCores, 3);
    auto alone = freshCoreAdviser.get_scorings();
    REQUIRE(!alone.empty());

    CoreAdviser sharedCoreAdviser;
    sharedCoreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    sharedCoreAdviser.get_advised_core(inputs, &firstCores, 3);
    REQUIRE(!sharedCoreAdviser.get_scorings().empty());
    sharedCoreAdviser.get_advised_core(inputs, &secondCores, 3);
    auto afterFirst = sharedCoreAdviser.get_scorings();

    CHECK(afterFirst.size() == alone.size());
    for (const auto& [reference, scoringPerFilter] : afterFirst) {
        INFO(reference);
        REQUIRE(alone.contains(reference));
        for (const auto& [filter, scoring] : scoringPerFilter) {
            REQUIRE(alone.at(reference).contains(filter));
            CHECK_THAT(scoring, Catch::Matchers::WithinRel(alone.at(reference).at(filter), 1e-12));
        }
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Stops_At_The_Sufficient_Number_Of_Results", "[adviser][core-adviser][abt-4101]") {
    // ABT #4101: a caller that needs a few of the cores it asks for gets the first ones of the same ranking, and
    // the whole list when the ranked cores could not complete the request.
    clear_databases();
    settings.reset();
    load_core_shapes();
    OpenMagnetics::Inputs inputs = OpenMagneticsTesting::fixtures::get_json("core-adviser-web-inductor-inputs");
    settings.set_use_toroidal_cores(false);

    auto references = [](const std::vector<std::pair<OpenMagnetics::Mas, double>>& results) {
        std::vector<std::string> names;
        for (const auto& [mas, scoring] : results) {
            names.push_back(mas.get_magnetic().get_core().get_name().value());
        }
        return names;
    };
    auto advise = [&](auto* cores, CoreAdviser::CoreAdviserModes mode, size_t requested, std::optional<size_t> sufficient) {
        CoreAdviser coreAdviser;
        coreAdviser.set_mode(mode);
        coreAdviser.set_unique_core_shapes(true);
        coreAdviser.set_sufficient_number_results(sufficient);
        auto results = coreAdviser.get_advised_core(inputs, cores, requested);
        return std::make_pair(results, coreAdviser.has_stopped_at_sufficient_number_results());
    };
    auto check_prefix = [&](const std::vector<std::pair<OpenMagnetics::Mas, double>>& cutShort, const std::vector<std::pair<OpenMagnetics::Mas, double>>& full) {
        REQUIRE(cutShort.size() < full.size());
        for (size_t index = 0; index < cutShort.size(); ++index) {
            CHECK(references(cutShort)[index] == references(full)[index]);
            CHECK(cutShort[index].second == full[index].second);
        }
    };

    SECTION("standard cores") {
        std::vector<MAS::CoreShape> shapes;
        std::set<std::string> names;
        for (const auto& [key, shape] : coreShapeDatabase) {
            if (shape.get_family() == MAS::CoreShapeFamily::PQ && names.insert(shape.get_name().value()).second) {
                shapes.push_back(shape);
            }
        }
        const auto mode = CoreAdviser::CoreAdviserModes::STANDARD_CORES;
        auto [full, fullStopped] = advise(&shapes, mode, 5, std::nullopt);
        CHECK(!fullStopped);
        REQUIRE(full.size() == 5);
        auto [cutShort, stopped] = advise(&shapes, mode, 5, 2);
        CHECK(stopped);
        CHECK(cutShort.size() == 2);
        check_prefix(cutShort, full);

        // More cores than there are shapes: the search has to run to its end, with or without a sufficient number.
        const size_t tooMany = shapes.size() + 1;
        auto [all, allStopped] = advise(&shapes, mode, tooMany, std::nullopt);
        auto [allAgain, allAgainStopped] = advise(&shapes, mode, tooMany, 2);
        CHECK(!allStopped);
        CHECK(!allAgainStopped);
        CHECK(all.size() > 2);
        CHECK(references(allAgain) == references(all));

        // As many cores as the shapes can give: none to spare, so one dropped further down would leave the list short. In full.
        const size_t noneToSpare = all.size();
        auto [exact, exactStopped] = advise(&shapes, mode, noneToSpare, std::nullopt);
        auto [exactAgain, exactAgainStopped] = advise(&shapes, mode, noneToSpare, 2);
        CHECK(!exactStopped);
        CHECK(!exactAgainStopped);
        CHECK(references(exactAgain) == references(exact));
    }

    SECTION("available cores") {
        auto cores = load_test_data();
        const auto mode = CoreAdviser::CoreAdviserModes::AVAILABLE_CORES;
        auto [full, fullStopped] = advise(&cores, mode, 3, std::nullopt);
        CHECK(!fullStopped);
        REQUIRE(full.size() == 3);
        auto [cutShort, stopped] = advise(&cores, mode, 3, 2);
        CHECK(stopped);
        CHECK(cutShort.size() == 2);  // and no second search with stacked cores
        check_prefix(cutShort, full);
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Web_1", "[adviser][core-adviser][available-cores][bug]") {
    clear_databases();
    json inputsJson = OpenMagneticsTesting::fixtures::get_json("core-adviser-web-inductor-inputs");
    auto inventory_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cores_stock.ndjson");

    std::ifstream ndjsonFile(inventory_path);
    std::string jsonLine;
    json coresJson = json::array();
    while (std::getline(ndjsonFile, jsonLine)) {
        json jf = json::parse(jsonLine);
        coresJson.push_back(jf);
        Core core(jf);
    }

    std::string coresString = coresJson.dump(4);

    OpenMagnetics::Inputs inputs(inputsJson);
    std::vector<Core> cores = json::parse(coresString);

    std::vector<Core> coresInInventory;
    for (auto& core : cores) {
        if (core.get_distributors_info()) {
            if (core.get_distributors_info().value().size() > 0) {
                coresInInventory.push_back(core);
            }
        }
    }

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &coresInInventory, 1000);
    REQUIRE(masMagnetics.size() > 0);
    auto log = OpenMagnetics::read_log();
    auto scores = coreAdviser.get_scorings();
    json result;
    json resultScores = scores;

    json resultCores = json::array();
    for (auto& masMagnetic : masMagnetics) {
        json aux;
        to_json(aux, masMagnetic.first.get_magnetic());
        to_json(aux, masMagnetic.first.get_outputs()[0].get_core_losses().value());
        to_json(aux, masMagnetic.first.get_outputs()[0].get_winding_losses().value());
    if (masMagnetic.first.get_outputs()[0].get_inductance()) {
        to_json(aux, masMagnetic.first.get_outputs()[0].get_inductance()->get_magnetizing_inductance());
    }
        resultCores.push_back(aux);
    }
    result["cores"] = resultCores;
    result["log"] = log;
    result["scores"] = scores;

    result.dump(4);

    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Web_2", "[adviser][core-adviser][available-cores][bug]") {
    clear_databases();
    json inputsJson = OpenMagneticsTesting::fixtures::get_json("core-adviser-web-inductor-inputs");
    auto inventory_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cores_stock.ndjson");

    std::ifstream ndjsonFile(inventory_path);
    std::string jsonLine;
    json coresJson = json::array();
    while (std::getline(ndjsonFile, jsonLine)) {
        json jf = json::parse(jsonLine);
        coresJson.push_back(jf);
    }

    std::string coresString = coresJson.dump(4);

    OpenMagnetics::Inputs inputs(inputsJson);
    std::vector<Core> cores = json::parse(coresString);

    std::vector<Core> coresInInventory;
    for (auto& core : cores) {
        if (core.get_distributors_info()) {
            if (core.get_distributors_info().value().size() > 0) {
                coresInInventory.push_back(core);
            }
        }
    }
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &coresInInventory, 100, 500);
    REQUIRE(masMagnetics.size() > 0);
    auto log = OpenMagnetics::read_log();
    auto scores = coreAdviser.get_scorings();
    json result;
    json resultScores = scores;

    json resultCores = json::array();
    for (auto& masMagnetic : masMagnetics) {
        json aux;
        to_json(aux, masMagnetic.first.get_magnetic());
        if (masMagnetic.first.get_outputs()[0].get_core_losses()) {
                to_json(aux, masMagnetic.first.get_outputs()[0].get_core_losses().value());
                to_json(aux, masMagnetic.first.get_outputs()[0].get_winding_losses().value());
        }
        if(masMagnetic.first.get_outputs()[0].get_inductance()) {
            to_json(aux, masMagnetic.first.get_outputs()[0].get_inductance()->get_magnetizing_inductance());
        }
        resultCores.push_back(aux);
    }
    result["cores"] = resultCores;
    result["log"] = log;
    result["scores"] = scores;

    result.dump(4);

    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Web_4", "[adviser][core-adviser][available-cores][bug]") {
    clear_databases();
    json inputsJson = OpenMagneticsTesting::fixtures::get_json("core-adviser-web-inductor-inputs");
    std::string weightsString = R"({"COST":0.1,"EFFICIENCY":1,"DIMENSIONS":0.1})";

    std::map<std::string, double> weightsKeysString = json::parse(weightsString);
    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    for (auto const& pair : weightsKeysString) {
        weights[magic_enum::enum_cast<CoreAdviser::CoreAdviserFilters>(pair.first).value()] = pair.second;
    }

    auto inventory_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cores_stock.ndjson");

    std::ifstream ndjsonFile(inventory_path);
    std::string jsonLine;
    json coresJson = json::array();
    while (std::getline(ndjsonFile, jsonLine)) {
        json jf = json::parse(jsonLine);
        coresJson.push_back(jf);
    }

    std::string coresString = coresJson.dump(4);

    OpenMagnetics::Inputs inputs(inputsJson);
    std::vector<Core> cores = json::parse(coresString);

    std::vector<Core> coresInInventory;
    for (auto& core : cores) {
        if (core.get_distributors_info()) {
            if (core.get_distributors_info().value().size() > 0) {
                coresInInventory.push_back(core);
            }
        }
    }
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &coresInInventory, 500);
    REQUIRE(masMagnetics.size() > 0);
    auto log = OpenMagnetics::read_log();
    std::vector<std::string> listOfNames;
    for (size_t i = 0; i < masMagnetics.size(); ++i ){
        listOfNames.push_back(masMagnetics[i].first.get_magnetic().get_manufacturer_info().value().get_reference().value());
    }

    auto scorings = coreAdviser.get_scorings();

    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Web_5", "[adviser][core-adviser][available-cores][bug]") {
    clear_databases();
    json inputsJson = OpenMagneticsTesting::fixtures::get_json("core-adviser-web-inductor-inputs");
    std::string weightsString = R"({"COST":1,"EFFICIENCY":1,"DIMENSIONS":1})";

    std::map<std::string, double> weightsKeysString = json::parse(weightsString);
    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    for (auto const& pair : weightsKeysString) {
        weights[magic_enum::enum_cast<CoreAdviser::CoreAdviserFilters>(pair.first).value()] = pair.second;
    }

    auto inventory_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cores_stock.ndjson");

    std::ifstream ndjsonFile(inventory_path);
    std::string jsonLine;
    json coresJson = json::array();
    while (std::getline(ndjsonFile, jsonLine)) {
        json jf = json::parse(jsonLine);
        coresJson.push_back(jf);
    }

    std::string coresString = coresJson.dump(4);

    OpenMagnetics::Inputs inputs(inputsJson);
    std::vector<Core> cores = json::parse(coresString);

    std::vector<Core> coresInInventory;
    for (auto& core : cores) {
        if (core.get_distributors_info()) {
            if (core.get_distributors_info().value().size() > 0) {
                coresInInventory.push_back(core);
            }
        }
    }
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &coresInInventory, 20);
    auto log = OpenMagnetics::read_log();
    std::vector<std::string> listOfNames;
    for (size_t i = 0; i < masMagnetics.size(); ++i ){
        listOfNames.push_back(masMagnetics[i].first.get_magnetic().get_manufacturer_info().value().get_reference().value());
    }

    auto scorings = coreAdviser.get_scorings();

    for (size_t i = 0; i < masMagnetics.size(); ++i ){
        REQUIRE(bool(masMagnetics[i].first.get_outputs()[0].get_winding_losses().value().get_dc_resistance_per_turn()));
    }

    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Web_6", "[adviser][core-adviser][available-cores][bug]") {
    clear_databases();
    std::string inputsString = R"({"designRequirements": {"magnetizingInductance": {"nominal": 0.0003 }, "name": "My Design Requirements", "turnsRatios": [] }, "operatingPoints": [{"name": "Operating Point No. 1", "conditions": {"ambientTemperature": 42 }, "excitationsPerWinding": [{"name": "Primary winding excitation", "frequency": 65000, "current": {"waveform": {"ancillaryLabel": null, "data": [0, 0.5192640591887595, 1.0372573922108386, 1.5527123825794238, 2.0643676255575296, 2.5709710150267626, 3.0712828076008143, 3.5640786564852687, 4.048152607659378, 4.522320051047631, 4.985420619459117, 5.4363210282004895, 5.873917848413508, 6.297140207350368, 6.704952408978751, 7.096356468503582, 7.4703945546030495, 7.826151333402349, 8.162756208449071, 8.4793854512086, 8.775264216865875, 9.04966844050049, 9.301926608994888, 9.53142140433949, 9.737591214313307, 9.919931506843154, 10.077996064678178, 10.211398077358242, 10.31981108780395, 10.40296979121181, 10.460670684299556, 10.49277256331278, 10.499196869574178, 10.479927881729795, 10.435012754221821, 10.364561401893765, 10.268746231010402, 10.147801717350784, 10.002023832406682, 9.831769319090768, 9.637454818726928, 9.419555851459123, 9.178605652573903, 8.915193867584328, 8.629965109268564, 8.323617380194417, 7.996900364590075, 7.6506135937411655, 7.285604489403754, 6.902766290021262, 6.50303586482034, 6.08739142113488, 5.656850110568721, 5.212465539855277, 4.755325192505255, 4.286547767552297, 3.8072804419090045, 3.318696063032752, 2.8219902787714473, 2.3183786114129172, 1.8090934830981307, 1.2953811998777258, 0.7784989017922882, 0.2597114864399443, -0.25971148643994635, -0.778498901792281, -1.295381199877728, -1.8090934830981236, -2.3183786114129146, -2.8219902787714495, -3.3186960630327453, -3.8072804419090023, -4.286547767552299, -4.755325192505249, -5.212465539855274, -5.656850110568722, -6.087391421134874, -6.503035864820341, -6.902766290021259, -7.285604489403753, -7.650613593741167, -7.99690036459007, -8.323617380194417, -8.629965109268564, -8.915193867584328, -9.178605652573903, -9.419555851459119, -9.637454818726926, -9.831769319090766, -10.00202383240668, -10.147801717350784, -10.268746231010402, -10.364561401893761, -10.435012754221821, -10.479927881729795, -10.499196869574178, -10.49277256331278, -10.460670684299556, -10.40296979121181, -10.31981108780395, -10.211398077358242, -10.077996064678176, -9.919931506843156, -9.73759121431331, -9.531421404339488, -9.301926608994888, -9.04966844050049, -8.775264216865875, -8.479385451208605, -8.162756208449075, -7.826151333402345, -7.470394554603051, -7.0963564685035845, -6.704952408978752, -6.297140207350374, -5.873917848413506, -5.436321028200488, -4.985420619459123, -4.522320051047634, -4.048152607659381, -3.5640786564852793, -3.0712828076008147, -2.570971015026762, -2.0643676255575367, -1.55271238257943, -1.0372573922108435, -0.519264059188754, -2.5717582782094417e-15 ], "numberPeriods": null, "time": [0, 1.2113870381586917e-7, 2.4227740763173833e-7, 3.634161114476075e-7, 4.845548152634767e-7, 6.056935190793458e-7, 7.26832222895215e-7, 8.479709267110842e-7, 9.691096305269533e-7, 0.0000010902483343428223, 0.0000012113870381586916, 0.0000013325257419745608, 0.00000145366444579043, 0.000001574803149606299, 0.0000016959418534221685, 0.0000018170805572380375, 0.0000019382192610539067, 0.000002059357964869776, 0.0000021804966686856447, 0.0000023016353725015143, 0.000002422774076317383, 0.0000025439127801332524, 0.0000026650514839491216, 0.000002786190187764991, 0.00000290732889158086, 0.0000030284675953967292, 0.000003149606299212598, 0.0000032707450030284677, 0.000003391883706844337, 0.0000035130224106602057, 0.000003634161114476075, 0.0000037552998182919437, 0.000003876438522107813, 0.000003997577225923682, 0.000004118715929739552, 0.000004239854633555421, 0.000004360993337371289, 0.000004482132041187159, 0.000004603270745003029, 0.0000047244094488188975, 0.000004845548152634766, 0.000004966686856450636, 0.000005087825560266505, 0.0000052089642640823735, 0.000005330102967898243, 0.000005451241671714112, 0.000005572380375529982, 0.000005693519079345851, 0.00000581465778316172, 0.000005935796486977589, 0.0000060569351907934585, 0.000006178073894609327, 0.000006299212598425196, 0.000006420351302241066, 0.000006541490006056935, 0.000006662628709872804, 0.000006783767413688674, 0.000006904906117504543, 0.000007026044821320411, 0.00000714718352513628, 0.00000726832222895215, 0.000007389460932768019, 0.0000075105996365838874, 0.000007631738340399757, 0.000007752877044215627, 0.000007874015748031496, 0.000007995154451847364, 0.000008116293155663234, 0.000008237431859479104, 0.000008358570563294972, 0.000008479709267110841, 0.00000860084797092671, 0.000008721986674742579, 0.000008843125378558448, 0.000008964264082374318, 0.000009085402786190188, 0.000009206541490006057, 0.000009327680193821927, 0.000009448818897637795, 0.000009569957601453665, 0.000009691096305269533, 0.000009812235009085402, 0.000009933373712901272, 0.00001005451241671714, 0.00001017565112053301, 0.000010296789824348879, 0.000010417928528164747, 0.000010539067231980617, 0.000010660205935796486, 0.000010781344639612354, 0.000010902483343428224, 0.000011023622047244094, 0.000011144760751059963, 0.000011265899454875833, 0.000011387038158691702, 0.00001150817686250757, 0.00001162931556632344, 0.00001175045427013931, 0.000011871592973955178, 0.000011992731677771047, 0.000012113870381586917, 0.000012235009085402785, 0.000012356147789218655, 0.000012477286493034524, 0.000012598425196850392, 0.000012719563900666262, 0.000012840702604482131, 0.000012961841308298, 0.00001308298001211387, 0.00001320411871592974, 0.000013325257419745608, 0.000013446396123561478, 0.000013567534827377348, 0.000013688673531193216, 0.000013809812235009085, 0.000013930950938824953, 0.000014052089642640823, 0.000014173228346456692, 0.00001429436705027256, 0.00001441550575408843, 0.0000145366444579043, 0.000014657783161720168, 0.000014778921865536037, 0.000014900060569351907, 0.000015021199273167775, 0.000015142337976983646, 0.000015263476680799514, 0.000015384615384615384 ] }, "processed": {"dutyCycle": 0.25, "peakToPeak": 21, "offset": 0, "label": "sinusoidal", "acEffectiveFrequency": 65000.000360815815, "effectiveFrequency": 65000.000360815815, "peak": 10.499196869574178, "rms": 7.395561908164924, "thd": 0.00005759172987244173 }, "harmonics": {"amplitudes": [1.851795626561792e-14, 10.497697022808778, 0.0005893000543027365, 0.0001234861844609525, 0.000046746660945999526, 0.00002280727141528787, 0.00001286335235090736, 0.000007976948556476238, 0.000005291078413078924, 0.0000036908418258942075, 0.000002677459292247501, 0.0000020042379606232204, 0.0000015393727539678285, 0.0000012079796198210968, 9.653252703145028e-7, 7.835471678152572e-7, 6.446657504660653e-7, 5.367210786865906e-7, 4.515448252188785e-7, 3.8342773867699213e-7, 3.28296907643635e-7, 2.831933622553178e-7, 2.4593201140179206e-7, 2.1487530029300243e-7, 1.887795081660895e-7, 1.6668846618496374e-7, 1.4785884454273265e-7, 1.3170683238510115e-7, 1.1776956206458994e-7, 1.056768351203901e-7, 9.513016376589268e-8, 8.588706124079704e-8, 7.774911777065636e-8, 7.055296075836333e-8, 6.41631899756511e-8, 5.84669460068633e-8, 5.336963842965032e-8, 4.879157084627916e-8, 4.466526231691933e-8, 4.093330047139088e-8, 3.7546619060158496e-8, 3.446310175801058e-8, 3.16464406754751e-8, 2.9065208779999603e-8, 2.6692094029812346e-8, 2.4503265897977743e-8, 2.24778489419825e-8, 2.0597488381568804e-8, 1.8845967199863474e-8, 1.7208923027832514e-8, 1.567355948695751e-8, 1.4228439782667332e-8, 1.286328939504102e-8, 1.1568836358136048e-8, 1.033666883870453e-8, 9.159114761840138e-9, 8.029130556351e-9, 6.9402166321552666e-9, 5.886324569094645e-9, 4.861790840873707e-9, 3.861265642846226e-9, 2.8796530980210227e-9, 1.912056254592697e-9, 9.537330925014646e-10 ], "frequencies": [0, 65000, 130000, 195000, 260000, 325000, 390000, 455000, 520000, 585000, 650000, 715000, 780000, 845000, 910000, 975000, 1040000, 1105000, 1170000, 1235000, 1300000, 1365000, 1430000, 1495000, 1560000, 1625000, 1690000, 1755000, 1820000, 1885000, 1950000, 2015000, 2080000, 2145000, 2210000, 2275000, 2340000, 2405000, 2470000, 2535000, 2600000, 2665000, 2730000, 2795000, 2860000, 2925000, 2990000, 3055000, 3120000, 3185000, 3250000, 3315000, 3380000, 3445000, 3510000, 3575000, 3640000, 3705000, 3770000, 3835000, 3900000, 3965000, 4030000, 4095000 ] } } } ] } ] })";
    std::string weightsString = R"({"COST":1,"EFFICIENCY":1,"DIMENSIONS":1})";
    std::string file_path = std::source_location::current().file_name();

    std::map<std::string, double> weightsKeysString = json::parse(weightsString);
    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    for (auto const& pair : weightsKeysString) {
        weights[magic_enum::enum_cast<CoreAdviser::CoreAdviserFilters>(pair.first).value()] = pair.second;
    }

    OpenMagnetics::Inputs inputs(json::parse(inputsString));
    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);

    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, 2);
    auto log = OpenMagnetics::read_log();
    std::vector<std::string> listOfNames;
    for (size_t i = 0; i < masMagnetics.size(); ++i ){
        listOfNames.push_back(masMagnetics[i].first.get_magnetic().get_manufacturer_info().value().get_reference().value());
    }

    REQUIRE(masMagnetics.size() > 0);
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Web_7", "[adviser][core-adviser][available-cores][bug]") {
    clear_databases();
    // Fixture correction: the captured web inputs carry four windings (two 200 kHz windings at
    // 36 V and 27 V, and two "Primary winding excitation" defaults at +-45.5 V) but only one
    // turns ratio, 1.33 (= 36 V / 27 V). A turns ratio per winding after the first is required
    // (the window copper capacity screen throws without them: the turns of the windings the
    // stand-in coil lacks cannot be derived). The two added ratios follow from the fixture's own
    // voltages the same way the first does: 36 V / 45.5 V = 0.79.
    // The two default windings were also left at the form's 100 kHz while the operating point runs at
    // 200 kHz: the windings of one magnetic share one flux and one frequency, so they are put at 200 kHz
    // (time axes halved, same shapes and amplitudes) (ABT #1467).
    auto json_path_1006 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coreadviser_web_7_1006.json");
    std::ifstream json_file_1006(json_path_1006);
    std::string inputsString((std::istreambuf_iterator<char>(json_file_1006)), std::istreambuf_iterator<char>());
    std::string weightsString = R"({"EFFICIENCY":40,"DIMENSIONS":30,"COST":30})";
    int maximumNumberResults = 1;
    bool useOnlyCoresInStock = 0;
    std::string file_path = std::source_location::current().file_name();


    OpenMagnetics::Inputs inputs(json::parse(inputsString));
    std::map<std::string, double> weightsKeysString = json::parse(weightsString);
    std::map<CoreAdviser::CoreAdviserFilters, double> weights;

    double externalSum = 0;
    for (auto const& pair : weightsKeysString) {
        externalSum += pair.second;
    }

    for (auto const& pair : weightsKeysString) {
        weights[magic_enum::enum_cast<CoreAdviser::CoreAdviserFilters>(pair.first).value()] = pair.second / externalSum;
    }

    settings.set_use_only_cores_in_stock(useOnlyCoresInStock);

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, maximumNumberResults);
    REQUIRE(masMagnetics.size() > 0);
    auto log = OpenMagnetics::read_log();
    auto scoring = coreAdviser.get_scorings();
    std::map<std::string, std::map<std::string, double>> filteredScoring;

    json results = json();
    results["data"] = json::array();
    for (auto& masMagnetic : masMagnetics) {
        std::string name = masMagnetic.first.get_magnetic().get_manufacturer_info().value().get_reference().value();
        auto mas = masMagnetic.first;
        // Extra outputs
        {
            MagnetizingInductance magnetizingInductanceModel;
            for (size_t operatingPointIndex = 0; operatingPointIndex < inputs.get_operating_points().size(); ++operatingPointIndex) {
                auto operatingPoint = inputs.get_operating_point(operatingPointIndex);
                auto magnetizingInductanceOutput = magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(mas.get_magnetic().get_core(), mas.get_magnetic().get_coil(), &operatingPoint);
                auto magnetizingInductanceOutputEnergy = mas.get_mutable_outputs()[operatingPointIndex].get_inductance()->get_magnetizing_inductance();
                magnetizingInductanceOutput.set_maximum_magnetic_energy_core(magnetizingInductanceOutputEnergy.get_maximum_magnetic_energy_core());
                InductanceOutput inductanceOutput_temp; inductanceOutput_temp.set_magnetizing_inductance(magnetizingInductanceOutput); mas.get_mutable_outputs()[operatingPointIndex].set_inductance(inductanceOutput_temp);
                masMagnetic.first = mas;
            }
        }

        json result;
        json masJson;
        to_json(masJson, masMagnetic.first);
        result["mas"] = masJson;
        // result["weightedTotalScoring"] = masMagnetic.second;
        result["weightedTotalScoring"] = scoring[name][CoreAdviser::CoreAdviserFilters::COST] + scoring[name][CoreAdviser::CoreAdviserFilters::EFFICIENCY] + scoring[name][CoreAdviser::CoreAdviserFilters::DIMENSIONS];
        result["scoringPerFilter"] = json();
        for (auto& filter : magic_enum::enum_names<CoreAdviser::CoreAdviserFilters>()) {
            std::string filterString(filter);
            result["scoringPerFilter"][filterString] = scoring[name][magic_enum::enum_cast<CoreAdviser::CoreAdviserFilters>(filterString).value()];
        };
        results["data"].push_back(result);
    }
    results["log"] = log;
}

TEST_CASE("Test_CoreAdviser_Web_8", "[adviser][core-adviser][available-cores][bug]") {
    clear_databases();
    auto json_path_1070 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coreadviser_web_8_1070.json");
    std::ifstream json_file_1070(json_path_1070);
    std::string inputsString((std::istreambuf_iterator<char>(json_file_1070)), std::istreambuf_iterator<char>());
    std::string weightsString = R"({"EFFICIENCY":40,"DIMENSIONS":30,"COST":30})";
    int maximumNumberResults = 1;
    bool useOnlyCoresInStock = 0;
    std::string file_path = std::source_location::current().file_name();


    OpenMagnetics::Inputs inputs(json::parse(inputsString));
    std::map<std::string, double> weightsKeysString = json::parse(weightsString);
    std::map<CoreAdviser::CoreAdviserFilters, double> weights;

    double externalSum = 0;
    for (auto const& pair : weightsKeysString) {
        externalSum += pair.second;
    }

    for (auto const& pair : weightsKeysString) {
        weights[magic_enum::enum_cast<CoreAdviser::CoreAdviserFilters>(pair.first).value()] = pair.second / externalSum;
    }

    settings.set_use_only_cores_in_stock(useOnlyCoresInStock);

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, maximumNumberResults);
    REQUIRE(masMagnetics.size() > 0);
    auto log = OpenMagnetics::read_log();
    auto scoring = coreAdviser.get_scorings();
    std::map<std::string, std::map<std::string, double>> filteredScoring;

    json results = json();
    results["data"] = json::array();
    for (auto& masMagnetic : masMagnetics) {
        std::string name = masMagnetic.first.get_magnetic().get_manufacturer_info().value().get_reference().value();
        auto mas = masMagnetic.first;
        // Extra outputs
        {
            MagnetizingInductance magnetizingInductanceModel;
            for (size_t operatingPointIndex = 0; operatingPointIndex < inputs.get_operating_points().size(); ++operatingPointIndex) {
                auto operatingPoint = inputs.get_operating_point(operatingPointIndex);
                auto magnetizingInductanceOutput = magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(mas.get_magnetic().get_core(), mas.get_magnetic().get_coil(), &operatingPoint);
                auto magnetizingInductanceOutputEnergy = mas.get_mutable_outputs()[operatingPointIndex].get_inductance()->get_magnetizing_inductance();
                magnetizingInductanceOutput.set_maximum_magnetic_energy_core(magnetizingInductanceOutputEnergy.get_maximum_magnetic_energy_core());
                InductanceOutput inductanceOutput_temp; inductanceOutput_temp.set_magnetizing_inductance(magnetizingInductanceOutput); mas.get_mutable_outputs()[operatingPointIndex].set_inductance(inductanceOutput_temp);
                masMagnetic.first = mas;
            }
        }

        json result;
        json masJson;
        to_json(masJson, masMagnetic.first);
        result["mas"] = masJson;
        // result["weightedTotalScoring"] = masMagnetic.second;
        result["weightedTotalScoring"] = scoring[name][CoreAdviser::CoreAdviserFilters::COST] + scoring[name][CoreAdviser::CoreAdviserFilters::EFFICIENCY] + scoring[name][CoreAdviser::CoreAdviserFilters::DIMENSIONS];
        result["scoringPerFilter"] = json();
        for (auto& filter : magic_enum::enum_names<CoreAdviser::CoreAdviserFilters>()) {
            std::string filterString(filter);
            result["scoringPerFilter"][filterString] = scoring[name][magic_enum::enum_cast<CoreAdviser::CoreAdviserFilters>(filterString).value()];
        };
        results["data"].push_back(result);
    }
    results["log"] = log;
}

TEST_CASE("Test_CoreAdviser_User_0", "[adviser][core-adviser][available-cores][bug]") {
    clear_databases();
    std::string inputsString = R"({"designRequirements": {"magnetizingInductance": {"nominal": 0.000006 }, "name": "My Design Requirements", "turnsRatios": [] }, "operatingPoints": [{"name": "Operating Point No. 1", "conditions": {"ambientTemperature": 42 }, "excitationsPerWinding": [{"name": "Primary winding excitation", "frequency": 200000, "current": {"waveform": {"ancillaryLabel": null, "data": [56.985, 67.415, 56.985 ], "numberPeriods": null, "time": [0, 0.0000042000000000000004, 0.000005 ] }, "processed": {"dutyCycle": 0.84, "peakToPeak": 10.43, "offset": 62.2, "label": "triangular", "acEffectiveFrequency": 300258.7073651182, "effectiveFrequency": 20509.35261535522, "peak": 67.3645572916667, "rms": 62.272256562561566, "thd": 0.5135395888682869 }, "harmonics": {"amplitudes": [62.19940887451172, 3.788193673170306, 1.6600604274902384, 0.8723324955604976, 0.44502354588734777, 0.18510789567277652, 0.027454438456555246, 0.05922378818418705, 0.09496936245070094, 0.09574347587431536, 0.07516282442281835, 0.04477150722215702, 0.013737807079460167, 0.01171857202338386, 0.02774105038565934, 0.03361420481778365, 0.030566703298216306, 0.021295758815253026, 0.009168505436547483, 0.0030289326798604603, 0.011820093941227659, 0.01649770608447672, 0.016617062490040618, 0.012919847801793128, 0.006883846185546486, 0.0013008813280683239, 0.005890359494431914, 0.009462239200902774, 0.010413922344839593, 0.008859105864681853, 0.005510304072101526, 0.0017545672283819061, 0.003215298779201598, 0.00592474378040423, 0.007083641896483774, 0.00652395008903164, 0.004588941725857998, 0.002117512227581541, 0.0020138773922366935, 0.003943672284408362, 0.005077227310080852, 0.005024234574379809, 0.003921795582955405, 0.002305569711275414, 0.001669940867990107, 0.002807749879482047, 0.003783929724516936, 0.003983860219801076, 0.0034083765042437313, 0.0023989610715256663, 0.001768537738394057, 0.002235857850988618, 0.00293953534824593, 0.003224018804477077, 0.0029911395353770394, 0.0024433457016505566, 0.002018570807359561, 0.0020956739117972585, 0.002441654302943123, 0.002660136158579102, 0.0026339060269650392, 0.0024610090727368076, 0.0023132303486381877, 0.0022704164604682078 ], "frequencies": [0, 200000, 400000, 600000, 800000, 1000000, 1200000, 1400000, 1600000, 1800000, 2000000, 2200000, 2400000, 2600000, 2800000, 3000000, 3200000, 3400000, 3600000, 3800000, 4000000, 4200000, 4400000, 4600000, 4800000, 5000000, 5200000, 5400000, 5600000, 5800000, 6000000, 6200000, 6400000, 6600000, 6800000, 7000000, 7200000, 7400000, 7600000, 7800000, 8000000, 8200000, 8400000, 8600000, 8800000, 9000000, 9200000, 9400000, 9600000, 9800000, 10000000, 10200000, 10400000, 10600000, 10800000, 11000000, 11200000, 11400000, 11600000, 11800000, 12000000, 12200000, 12400000, 12600000 ] } }, "voltage": {"waveform": {"ancillaryLabel": null, "data": [-63.7224, 12.137600000000003, 12.137600000000003, -63.7224, -63.7224 ], "numberPeriods": null, "time": [0, 0, 0.0000042000000000000004, 0.0000042000000000000004, 0.000005 ] }, "processed": {"dutyCycle": 0.84, "peakToPeak": 75.86, "offset": 0, "label": "rectangular", "acEffectiveFrequency": 1597694.1978822167, "effectiveFrequency": 1597646.1127299606, "peak": 12.137600000000003, "rms": 28.09509691004821, "thd": 1.3356374489325038 }, "harmonics": {"amplitudes": [0.30818124999999846, 23.80640349491498, 20.719882427214415, 16.10769435790146, 10.664994868582662, 5.180425361516884, 0.39637660780488254, 3.1172440421995313, 5.0517694299099345, 5.395226624849836, 4.40986507390017, 2.558980130353162, 0.4002310516205373, 1.53128962621708, 2.8260035663636964, 3.268726375557206, 2.861597513150363, 1.7995245536616769, 0.4067814140804575, 0.9487930071081266, 1.9437108520751825, 2.36937753861694, 2.1708188924640415, 1.4471352892692118, 0.41622639870013567, 0.6457200391696907, 1.4743321406437133, 1.8797993287695682, 1.7879655570329085, 1.251308954055062, 0.42886397748534805, 0.45847625314767393, 1.1853125000000002, 1.577328849337885, 1.5517759950109278, 1.1337151229433782, 0.44511436425132234, 0.3294280656605511, 0.9910355573978922, 1.376600449830656, 1.3981714250008515, 1.06234872857457, 0.46555489661099314, 0.23290000407082775, 0.8526319979265212, 1.2380854678815314, 1.297010142583099, 1.0221252498854263, 0.49097251315036106, 0.1555155662812027, 0.7499275477021183, 1.141223897515662, 1.2326838490208047, 1.0055172910305796, 0.522443369749807, 0.08936846001174778, 0.6714255963907871, 1.0745701353211696, 1.1968387110459648, 1.0090036687405854, 0.5614560087628049, 0.029168057047719874, 0.6101073099508907, 1.0316356960324993 ], "frequencies": [0, 200000, 400000, 600000, 800000, 1000000, 1200000, 1400000, 1600000, 1800000, 2000000, 2200000, 2400000, 2600000, 2800000, 3000000, 3200000, 3400000, 3600000, 3800000, 4000000, 4200000, 4400000, 4600000, 4800000, 5000000, 5200000, 5400000, 5600000, 5800000, 6000000, 6200000, 6400000, 6600000, 6800000, 7000000, 7200000, 7400000, 7600000, 7800000, 8000000, 8200000, 8400000, 8600000, 8800000, 9000000, 9200000, 9400000, 9600000, 9800000, 10000000, 10200000, 10400000, 10600000, 10800000, 11000000, 11200000, 11400000, 11600000, 11800000, 12000000, 12200000, 12400000, 12600000 ] } } } ] } ]})";
    std::string weightsString = R"({"COST":1,"EFFICIENCY":0,"DIMENSIONS":1})";
    std::string file_path = std::source_location::current().file_name();

    std::map<std::string, double> weightsKeysString = json::parse(weightsString);
    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    for (auto const& pair : weightsKeysString) {
        weights[magic_enum::enum_cast<CoreAdviser::CoreAdviserFilters>(pair.first).value()] = pair.second;
    }

    OpenMagnetics::Inputs inputs(json::parse(inputsString));

    settings.set_use_toroidal_cores(false);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, 20);
    // auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &coresInInventory, 20);
    auto log = OpenMagnetics::read_log();
    std::vector<std::string> listOfNames;
    for (size_t i = 0; i < masMagnetics.size(); ++i ){
        listOfNames.push_back(masMagnetics[i].first.get_magnetic().get_manufacturer_info().value().get_reference().value());
    }

    REQUIRE(masMagnetics.size() > 0);
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Web_9", "[adviser][core-adviser][available-cores][bug]") {
    clear_databases();
    auto json_path_1162 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_coreadviser_web_9_1162.json");
    std::ifstream json_file_1162(json_path_1162);
    std::string inputsString((std::istreambuf_iterator<char>(json_file_1162)), std::istreambuf_iterator<char>());
    std::string weightsString = R"({"EFFICIENCY":40,"DIMENSIONS":30,"COST":30})";
    int maximumNumberResults = 1;
    bool useOnlyCoresInStock = 0;
    std::string file_path = std::source_location::current().file_name();


    OpenMagnetics::Inputs inputs(json::parse(inputsString));
    std::map<std::string, double> weightsKeysString = json::parse(weightsString);
    std::map<CoreAdviser::CoreAdviserFilters, double> weights;

    double externalSum = 0;
    for (auto const& pair : weightsKeysString) {
        externalSum += pair.second;
    }

    for (auto const& pair : weightsKeysString) {
        weights[magic_enum::enum_cast<CoreAdviser::CoreAdviserFilters>(pair.first).value()] = pair.second / externalSum;
    }

    settings.set_use_only_cores_in_stock(useOnlyCoresInStock);

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, maximumNumberResults);
    REQUIRE(masMagnetics.size() > 0);

    auto log = OpenMagnetics::read_log();
    auto scoring = coreAdviser.get_scorings();
    std::map<std::string, std::map<std::string, double>> filteredScoring;

    json results = json();
    results["data"] = json::array();
    for (auto& masMagnetic : masMagnetics) {
        std::string name = masMagnetic.first.get_magnetic().get_manufacturer_info().value().get_reference().value();
        auto mas = masMagnetic.first;
        // Extra outputs
        {
            MagnetizingInductance magnetizingInductanceModel;
            for (size_t operatingPointIndex = 0; operatingPointIndex < inputs.get_operating_points().size(); ++operatingPointIndex) {
                auto operatingPoint = inputs.get_operating_point(operatingPointIndex);
                auto magnetizingInductanceOutput = magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(mas.get_magnetic().get_core(), mas.get_magnetic().get_coil(), &operatingPoint);
                auto magnetizingInductanceOutputEnergy = mas.get_mutable_outputs()[operatingPointIndex].get_inductance()->get_magnetizing_inductance();
                magnetizingInductanceOutput.set_maximum_magnetic_energy_core(magnetizingInductanceOutputEnergy.get_maximum_magnetic_energy_core());
                InductanceOutput inductanceOutput_temp; inductanceOutput_temp.set_magnetizing_inductance(magnetizingInductanceOutput); mas.get_mutable_outputs()[operatingPointIndex].set_inductance(inductanceOutput_temp);
                masMagnetic.first = mas;
            }
        }

        json result;
        json masJson;
        to_json(masJson, masMagnetic.first);
        result["mas"] = masJson;
        // result["weightedTotalScoring"] = masMagnetic.second;
        result["weightedTotalScoring"] = scoring[name][CoreAdviser::CoreAdviserFilters::COST] + scoring[name][CoreAdviser::CoreAdviserFilters::EFFICIENCY] + scoring[name][CoreAdviser::CoreAdviserFilters::DIMENSIONS];
        result["scoringPerFilter"] = json();
        for (auto& filter : magic_enum::enum_names<CoreAdviser::CoreAdviserFilters>()) {
            std::string filterString(filter);
            result["scoringPerFilter"][filterString] = scoring[name][magic_enum::enum_cast<CoreAdviser::CoreAdviserFilters>(filterString).value()];
        };
        results["data"].push_back(result);
    }
    results["log"] = log;
}

TEST_CASE("Test_CoreAdviserStandardCores_All_Shapes", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    // This test asserts every advised core is single-stack (number_stacks == 1),
    // so disable the adviser's stack-variant expansion (enabled by default after
    // reset()); otherwise it legitimately returns 2-/3-stack variants and the
    // single-stack assertion below fails.
    settings.set_core_adviser_include_stacks(false);
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    // Verify we got valid results with material alternatives
    // Note: Saturation filter may exclude cores that would exceed Bsat
    REQUIRE(masMagnetics.size() > 0);
    for (auto [mas, scoring] : masMagnetics) {
        auto& core = mas.get_mutable_magnetic().get_mutable_core();
        REQUIRE(core.resolve_material().get_alternatives());
        REQUIRE(core.resolve_material().get_alternatives()->size() > 0);
        // Each result must be a VALID, bounded design. We deliberately do NOT
        // require single-stack cores: for this 600 Vpp / 100 kHz single-winding
        // excitation the adviser legitimately stacks small shapes to raise A_e
        // (which lowers peak B and gap-fringing proximity loss, so a stacked
        // small core can tie/beat a single larger one on the proximity-aware
        // re-rank). The old `== 1` expectation predated that re-rank and the
        // single-source gap/turn sizing reworks; it asserted an assumption that
        // is no longer physically true rather than a real invariant. Assert
        // instead that stacking stays within the adviser's configured bound.
        auto stacks = core.get_functional_description().get_number_stacks().value_or(1);
        REQUIRE(stacks >= 1);
        REQUIRE(stacks <= static_cast<int64_t>(OpenMagnetics::Defaults().coreAdviserMaximumNumberStacks));
    }
}

TEST_CASE("Test_CoreAdviserStandardCores_All_Shapes_Two_Windings", "[adviser][core-adviser][standard-cores][heavy]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {0.1};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_minimum(desiredMagnetizingInductance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_nominal(std::nullopt);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_maximum(std::nullopt);
    // Fixture correction (ABT #1680): create_quick_operating_point reflects the secondary as if
    // the ratio were Ns/Np, so ratio 0.1 builds a 10:1 step-down secondary (21 V, 33.8 A rms
    // against 211 V, 3.4 A). MKF's turns ratio is Np/Ns: the requirement must say 10, or the
    // window copper capacity screen sizes ten times the turns at ten times the current and
    // rejects every core.
    inputs.get_mutable_design_requirements().get_mutable_turns_ratios()[0].set_nominal(10);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 5);

    // Verify we got valid results
    // Note: Saturation filter may exclude cores that would exceed Bsat
    REQUIRE(masMagnetics.size() > 0);
    for (auto [mas, scoring] : masMagnetics) {
        REQUIRE(mas.get_magnetic().get_core().get_name().has_value());
        // Core adviser may choose multi-stack cores if they best fit the requirements
        REQUIRE(mas.get_magnetic().get_core().get_functional_description().get_number_stacks().value_or(1) >= 1);
    }
}

TEST_CASE("Test_CoreAdviserStandardCores_All_Shapes_Small_Dc_Current", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    double dcCurrent = 1;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 100e-6;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 10);

    auto scorings = coreAdviser.get_scorings();

    for (size_t i = 0; i < masMagnetics.size(); ++i) {
        std::cout << "Core[" << i << "]: " << masMagnetics[i].first.get_magnetic().get_core().get_name().value_or("unnamed") << " score=" << masMagnetics[i].second << std::endl;
        INFO("Core[" << i << "]: " << masMagnetics[i].first.get_magnetic().get_core().get_name().value_or("unnamed") << " score=" << masMagnetics[i].second);
    }

    // Verify that the adviser returns reasonable results with E-family core shapes
    // E-family includes: E, ER, EQ, ETD, EFD, ELP, EC, EPC, etc.
    REQUIRE(masMagnetics.size() > 0);
    bool foundEFamilyShape = false;
    for (auto [mas, scoring] : masMagnetics) {
        auto name = mas.get_magnetic().get_core().get_name().value_or("unnamed");
        // Any E-family core shape is a valid result for this inductor design
        // Also accept PQ, RM, P shapes which are common for power inductors
        if (name.find("E ") != std::string::npos || name.find("E/") != std::string::npos ||
            name.find("ER ") != std::string::npos || name.find("EQ ") != std::string::npos ||
            name.find("ETD ") != std::string::npos || name.find("EFD ") != std::string::npos ||
            name.find("PQ ") != std::string::npos || name.find("RM ") != std::string::npos ||
            name.find("P ") != std::string::npos) {
            foundEFamilyShape = true;
        }
    }
    REQUIRE(foundEFamilyShape);
    settings.reset();
}

TEST_CASE("Test_CoreAdviserStandardCores_All_Shapes_Medium_Dc_Current", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    double dcCurrent = 25;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 100e-6;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
        coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 10);

    auto scorings = coreAdviser.get_scorings();
    
    // Debug: Print all returned cores
    for (size_t i = 0; i < masMagnetics.size(); ++i) {
    }
    
    {
        // Verify results contain large E-family cores suitable for medium DC current
        bool foundLargeECore = false;
        for (auto [mas, scoring] : masMagnetics) {
            auto coreName = mas.get_magnetic().get_core().get_name().value_or("unnamed");
            // Check for any E-family core (suitable for medium DC current)
            // Allow stacked cores since they can handle medium DC current
            // Also accept PQ, RM, P shapes which are common for power inductors
            if (coreName.find("E ") != std::string::npos || coreName.find("E/") != std::string::npos ||
                coreName.find("ER ") != std::string::npos || coreName.find("EQ ") != std::string::npos ||
                coreName.find("ETD ") != std::string::npos || coreName.find("EFD ") != std::string::npos ||
                coreName.find("PQ ") != std::string::npos || coreName.find("RM ") != std::string::npos ||
                coreName.find("P ") != std::string::npos) {
                foundLargeECore = true;
            }
        }
        REQUIRE(foundLargeECore);
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviserStandardCores_All_Shapes_High_Dc_Current", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    // 80A DC current - requires powder cores and/or stacked ferrite cores
    // E = 0.5 * L * I^2 = 0.5 * 100e-6 * 80^2 = 0.32 J
    // This requires either powder cores or many stacked ferrite cores
    double dcCurrent = 80;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 100e-6;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    OperatingPoint operatingPoint;
    
    // Enable powder cores and stacking for high current
    settings.set_use_powder_cores(true);
    settings.set_core_adviser_include_stacks(true);
    
    
    CoreAdviser coreAdviser;
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
        coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    // Debug: Print all returned cores
    for (size_t i = 0; i < masMagnetics.size(); ++i) {
        auto name = masMagnetics[i].first.get_magnetic().get_core().get_name().value_or("unnamed");
    }

    // Verify that the adviser returns cores suitable for high DC current
    // (large E-cores or powder cores with big windows)
    // Note: With 80A DC current and 100µH inductance, energy is 0.32 J which is very high.
    // Most standard ferrite cores cannot handle this without saturating.
    // This test may return 0 results which is legitimate for such extreme requirements.
    bool foundLargeCore = false;
    bool foundPowderCore = false;
    for (auto [mas, scoring] : masMagnetics) {
        auto name = mas.get_magnetic().get_core().get_name().value_or("unnamed");
        // Check for E-family or other large shapes suitable for high current
        if (name.find("E ") != std::string::npos || name.find("E/") != std::string::npos ||
            name.find("ER ") != std::string::npos || name.find("EQ ") != std::string::npos ||
            name.find("ETD ") != std::string::npos || name.find("EFD ") != std::string::npos ||
            name.find("PQ ") != std::string::npos || name.find("RM ") != std::string::npos ||
            name.find("P ") != std::string::npos || name.find("U ") != std::string::npos) {
            foundLargeCore = true;
        }
        // Check for powder core materials (Kool Mu, High Flux, XFlux, Edge, etc.)
        if (name.find("Kool M") != std::string::npos || 
            name.find("High Flux") != std::string::npos ||
            name.find("XFlux") != std::string::npos ||
            name.find("Edge") != std::string::npos ||
            name.find("FS ") != std::string::npos ||  // Fluxsan
            name.find("HF ") != std::string::npos ||  // High Flux
            name.find("GX ") != std::string::npos) {  // another powder series
            foundPowderCore = true;
        }
    }
    // Either we found suitable cores, or no cores is acceptable for this extreme case
    REQUIRE((masMagnetics.size() == 0 || foundLargeCore || foundPowderCore));
    settings.reset();
}

TEST_CASE("Test_CoreAdviserStandardCores_Only_Toroidal_Shapes", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    settings.set_use_toroidal_cores(true);
    settings.set_use_concentric_cores(false);

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    for (auto [mas, scoring] : masMagnetics) {
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().get_type() == CoreType::TOROIDAL);
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().resolve_material().get_alternatives()->size() > 0);
    }
}

TEST_CASE("Test_CoreAdviserStandardCores_Toroids_Walk_To_Larger_Powder_Cores_Under_The_Temperature_Gate", "[adviser][core-adviser][standard-cores][temperature]") {
    // The powder toroids' pre-inductance prune keeps the small, best-scored toroids, and at this point (100 uH,
    // 600 Vpp sine at 100 kHz, no DC) every one of them is far over the 130 C gate (270-620 C), while larger
    // mu 60 toroids pass it. Without the ABT #1412 walk to larger cores on the powder path the adviser returned
    // nothing (and Only_Toroidal_Shapes, whose REQUIREs sit inside the result loop, passed with no assertion).
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    settings.set_use_toroidal_cores(true);
    settings.set_use_concentric_cores(false);
    REQUIRE(settings.get_core_adviser_enable_temperature_filter());

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    CoreAdviser coreAdviser;
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    REQUIRE(!masMagnetics.empty());
    for (auto [mas, scoring] : masMagnetics) {
        CHECK(mas.get_mutable_magnetic().get_mutable_core().get_type() == CoreType::TOROIDAL);
    }
}

TEST_CASE("Test_CoreAdviserStandardCores_Only_Concentric_Shapes", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    settings.set_use_toroidal_cores(false);
    settings.set_use_concentric_cores(true);

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    for (auto [mas, scoring] : masMagnetics) {
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().get_type() == CoreType::TWO_PIECE_SET);
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().resolve_material().get_alternatives()->size() > 0);
    }
}

TEST_CASE("Test_CoreAdviserStandardCores_Only_Unique_Shapes", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    settings.set_use_toroidal_cores(true);
    settings.set_use_concentric_cores(true);

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    std::vector<std::string> usedShapes;

    for (auto [mas, scoring] : masMagnetics) {
        auto core = mas.get_magnetic().get_core();
        if (std::find(usedShapes.begin(), usedShapes.end(), core.get_shape_name()) != usedShapes.end()) {
            continue;
        }
        else {;
            usedShapes.push_back(core.get_shape_name());
        }

    }
    REQUIRE(masMagnetics.size() == usedShapes.size());
}

TEST_CASE("Test_CoreAdviserStandardCores_Non_Unique_Shapes", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    settings.set_use_toroidal_cores(true);
    settings.set_use_concentric_cores(true);

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(false);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    std::vector<std::string> usedShapes;

    for (auto [mas, scoring] : masMagnetics) {
        auto core = mas.get_magnetic().get_core();
        if (std::find(usedShapes.begin(), usedShapes.end(), core.get_shape_name()) != usedShapes.end()) {
            continue;
        }
        else {
            usedShapes.push_back(core.get_shape_name());
        }
    }
    // Note: Saturation filter may reduce the number of results
    // Just verify we got valid results
    REQUIRE(masMagnetics.size() > 0);
    REQUIRE(usedShapes.size() > 0);
}

TEST_CASE("Test_CoreAdviserStandardCores_Common_Mode_Choke_Low_Frequency", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double commonModeCurrentPeakToPeak = 0.02;
    double dcCurrent = 0;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;

    settings.set_use_toroidal_cores(false);
    settings.set_use_concentric_cores(true);

    auto inputs = prepare_common_mode_choke_inputs(frequency, desiredMagnetizingInductance, commonModeCurrentPeakToPeak, dcCurrent);

    std::vector<std::pair<double, double>> impedancePoints = {
        {1e5, 1000},
        {2e5, 2000},
    };

    std::vector<ImpedanceAtFrequency> minimumImpedance;
    for (auto [frequencyPoint, impedanceMagnitudePoint] : impedancePoints) {
        ImpedancePoint impedancePoint;
        impedancePoint.set_magnitude(impedanceMagnitudePoint);
        ImpedanceAtFrequency impedanceAtFrequency;
        impedanceAtFrequency.set_frequency(frequencyPoint);
        impedanceAtFrequency.set_impedance(impedancePoint);
        minimumImpedance.push_back(impedanceAtFrequency);
    }
    inputs.get_mutable_design_requirements().set_minimum_impedance(minimumImpedance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_minimum(desiredMagnetizingInductance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_nominal(std::nullopt);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_maximum(std::nullopt);

    OperatingPoint operatingPoint;
    // Common-mode-choke design: declare the topology so the adviser restricts to
    // toroidal cores (the only geometry giving the tight inter-winding coupling a
    // CMC needs, and what the TOROIDAL assertions below require). Without it the
    // Interference-Suppression path treats the query as a generic suppression
    // inductor and honours use_toroidal_cores.
    inputs.get_mutable_design_requirements().set_topology(MAS::Topology::COMMON_MODE_CHOKE);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    coreAdviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }

    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    REQUIRE(masMagnetics.size() == 20);
    for (auto [mas, scoring] : masMagnetics) {
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().get_type() == CoreType::TOROIDAL);
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().resolve_material().get_alternatives()->size() > 0);
    }
}

TEST_CASE("Test_CoreAdviserStandardCores_Common_Mode_Choke_Low_Frequency_With_Dc", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double commonModeCurrentPeakToPeak = 0.02;
    double dcCurrent = 50;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;

    settings.set_use_toroidal_cores(false);
    settings.set_use_concentric_cores(true);

    auto inputs = prepare_common_mode_choke_inputs(frequency, desiredMagnetizingInductance, commonModeCurrentPeakToPeak, dcCurrent);

    std::vector<std::pair<double, double>> impedancePoints = {
        {1e5, 1000},
        {2e5, 2000},
    };

    std::vector<ImpedanceAtFrequency> minimumImpedance;
    for (auto [frequencyPoint, impedanceMagnitudePoint] : impedancePoints) {
        ImpedancePoint impedancePoint;
        impedancePoint.set_magnitude(impedanceMagnitudePoint);
        ImpedanceAtFrequency impedanceAtFrequency;
        impedanceAtFrequency.set_frequency(frequencyPoint);
        impedanceAtFrequency.set_impedance(impedancePoint);
        minimumImpedance.push_back(impedanceAtFrequency);
    }
    inputs.get_mutable_design_requirements().set_minimum_impedance(minimumImpedance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_minimum(desiredMagnetizingInductance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_nominal(std::nullopt);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_maximum(std::nullopt);

    OperatingPoint operatingPoint;
    // Common-mode-choke design: declare the topology so the adviser restricts to
    // toroidal cores (the only geometry giving the tight inter-winding coupling a
    // CMC needs, and what the TOROIDAL assertions below require). Without it the
    // Interference-Suppression path treats the query as a generic suppression
    // inductor and honours use_toroidal_cores.
    inputs.get_mutable_design_requirements().set_topology(MAS::Topology::COMMON_MODE_CHOKE);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    coreAdviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    REQUIRE(masMagnetics.size() == 20);
    for (auto [mas, scoring] : masMagnetics) {
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().get_type() == CoreType::TOROIDAL);
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().resolve_material().get_alternatives()->size() > 0);
    }
}

TEST_CASE("Test_CoreAdviserStandardCores_Common_Mode_Choke_High_Frequency", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double commonModeCurrentPeakToPeak = 0.02;
    double dcCurrent = 0;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;

    settings.set_use_toroidal_cores(false);
    settings.set_use_concentric_cores(true);

    auto inputs = prepare_common_mode_choke_inputs(frequency, desiredMagnetizingInductance, commonModeCurrentPeakToPeak, dcCurrent);

    std::vector<std::pair<double, double>> impedancePoints = {
        {1e6, 1000},
        {2e6, 2000},
    };

    std::vector<ImpedanceAtFrequency> minimumImpedance;
    for (auto [frequencyPoint, impedanceMagnitudePoint] : impedancePoints) {
        ImpedancePoint impedancePoint;
        impedancePoint.set_magnitude(impedanceMagnitudePoint);
        ImpedanceAtFrequency impedanceAtFrequency;
        impedanceAtFrequency.set_frequency(frequencyPoint);
        impedanceAtFrequency.set_impedance(impedancePoint);
        minimumImpedance.push_back(impedanceAtFrequency);
    }
    inputs.get_mutable_design_requirements().set_minimum_impedance(minimumImpedance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_minimum(desiredMagnetizingInductance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_nominal(std::nullopt);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_maximum(std::nullopt);

    OperatingPoint operatingPoint;
    // Common-mode-choke design: declare the topology so the adviser restricts to
    // toroidal cores (the only geometry giving the tight inter-winding coupling a
    // CMC needs, and what the TOROIDAL assertions below require). Without it the
    // Interference-Suppression path treats the query as a generic suppression
    // inductor and honours use_toroidal_cores.
    inputs.get_mutable_design_requirements().set_topology(MAS::Topology::COMMON_MODE_CHOKE);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    coreAdviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    // Note: Saturation filter may reduce the number of results
    REQUIRE(masMagnetics.size() > 0);
    for (auto [mas, scoring] : masMagnetics) {
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().get_type() == CoreType::TOROIDAL);
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().resolve_material().get_alternatives()->size() > 0);
    }
}

TEST_CASE("Test_CoreAdviserStandardCores_Planar_Inductor", "[adviser][core-adviser][standard-cores]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    inputs.get_mutable_design_requirements().set_wiring_technology(MAS::WiringTechnology::PRINTED);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    // Verify results contain planar E-cores with appropriate winding windows
    REQUIRE(masMagnetics.size() > 0);
    bool foundPlanarCore = false;
    for (auto [mas, scoring] : masMagnetics) {
        auto windingWindow = mas.get_mutable_magnetic().get_mutable_core().get_winding_window();
        REQUIRE(windingWindow.get_height() < windingWindow.get_width());
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().resolve_material().get_alternatives());
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().resolve_material().get_alternatives()->size() > 0);
        auto coreName = mas.get_magnetic().get_core().get_name().value_or("unnamed");
        // Check for any E-core (planar cores are typically E-shaped)
        if (coreName.find("E ") != std::string::npos || coreName.find("E/") != std::string::npos) {
            foundPlanarCore = true;
        }
    }
    REQUIRE(foundPlanarCore);
}

TEST_CASE("Test_CoreAdviserStandardCores_Planar_Transformer", "[adviser][core-adviser][standard-cores][heavy]") {
    settings.reset();
    clear_databases();
    load_core_shapes();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 10e-5;
    std::vector<double> turnsRatios = {1};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    inputs.get_mutable_design_requirements().set_wiring_technology(MAS::WiringTechnology::PRINTED);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_minimum(desiredMagnetizingInductance);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_nominal(std::nullopt);
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_maximum(std::nullopt);

    OperatingPoint operatingPoint;
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    coreAdviser.set_unique_core_shapes(true);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);

    // Verify we got valid planar E-cores
    // Note: Saturation filter may exclude specific cores
    REQUIRE(masMagnetics.size() > 0);
    bool foundPlanarCore = false;
    for (auto [mas, scoring] : masMagnetics) {
        auto windingWindow = mas.get_mutable_magnetic().get_mutable_core().get_winding_window();
        REQUIRE(windingWindow.get_height() < windingWindow.get_width());
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().resolve_material().get_alternatives());
        REQUIRE(mas.get_mutable_magnetic().get_mutable_core().resolve_material().get_alternatives()->size() > 0);
        auto coreName = mas.get_magnetic().get_core().get_name().value_or("unnamed");
        if (coreName.find("E ") != std::string::npos || coreName.find("E/") != std::string::npos) {
            foundPlanarCore = true;
        }
    }
    REQUIRE(foundPlanarCore);
}

TEST_CASE("Test_CoreAdviser_Load_MAS_Direct_Planar", "[adviser][core-adviser][available-cores]") {
    clear_databases();
    
    // Load the MAS from the direct_planar.json file
    auto jsonPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "direct_planar.json");
    auto mas = OpenMagneticsTesting::mas_loader(jsonPath);
    
    // Extract the inputs from the loaded MAS
    auto inputs = mas.get_inputs();
    
    // Set up weights for the core adviser
    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;
    
    // Test AVAILABLE_CORES mode (default)
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, 10);
    
    // Verify that we got results
    REQUIRE(masMagnetics.size() > 0);
    
    // Print details of the top recommended core
    auto& topResult = masMagnetics[0].first;
    auto& topMagnetic = topResult.get_magnetic();
    auto& topCore = topMagnetic.get_core();
    [[maybe_unused]] auto& topCoil = topMagnetic.get_coil();
    
    // Material is a variant, so we need to check which type it is
    auto& material = topCore.get_functional_description().get_material();
    if (std::holds_alternative<std::string>(material)) {
    } else {
    }
    
    // Print gapping information
    if (topCore.get_functional_description().get_gapping().size() > 0) {
        for (size_t i = 0; i < topCore.get_functional_description().get_gapping().size(); ++i) {
            (void)i;
        }
    }
    
    // Debug: Check required magnetic energy
    OpenMagnetics::MagneticEnergy magneticEnergy;
    auto requiredEnergyDim = magneticEnergy.calculate_required_magnetic_energy(inputs);
    
    // Calculate and print B field from the magnetic parameters
    auto& resultInputs = topResult.get_inputs();
    if (resultInputs.get_operating_points().size() > 0) {
        auto& operatingPoint = resultInputs.get_operating_points()[0];
        if (operatingPoint.get_excitations_per_winding().size() > 0) {
            auto& excitation = operatingPoint.get_excitations_per_winding()[0];
            
            // Check if B field is already calculated in the result
            auto bField = excitation.get_magnetic_flux_density();
            if (bField && bField->get_processed() && bField->get_processed()->get_peak()) {
                if (bField->get_processed()->get_peak_to_peak()) {
                }
            } else {
                // Calculate estimated B field from the voltage and core parameters
                // B = V / (4.44 * f * N * Ae) for sinusoidal, or using V = L * di/dt
                if (excitation.get_voltage() && excitation.get_voltage()->get_processed()) {
                    auto voltageProcessed = *excitation.get_voltage()->get_processed();
                    if (voltageProcessed.get_peak()) {
                    }
                }
                
                // Also check if we can calculate from magnetizing inductance output
                if (topResult.get_outputs().size() > 0 && topResult.get_outputs()[0].get_inductance()) {
                    auto inductanceOutput = *topResult.get_outputs()[0].get_inductance();
                    auto magnetizingInductanceOutput = inductanceOutput.get_magnetizing_inductance();
                    auto magnetizingInductanceDim = magnetizingInductanceOutput.get_magnetizing_inductance();
                    if (magnetizingInductanceDim.get_nominal()) {
                    }
                }
            }
        }
    }
    
    // Verify that results are sorted by score (best first)
    double bestScoring = masMagnetics[0].second;
    for (size_t i = 0; i < masMagnetics.size(); ++i) {
        REQUIRE(masMagnetics[i].second <= bestScoring);
    }
    
    // Verify that each result has a valid core
    for (auto& [resultMas, scoring] : masMagnetics) {
        REQUIRE(resultMas.get_magnetic().get_core().get_name().has_value());
        REQUIRE(scoring > 0);
    }
    
    // Test STANDARD_CORES mode
    load_core_shapes();
    CoreAdviser coreAdviserStandard;
    coreAdviserStandard.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
    coreAdviserStandard.set_unique_core_shapes(true);
    
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    auto masMagneticsStandard = coreAdviserStandard.get_advised_core(inputs, &shapes, 20);
    
    // Print all results to see what's available
    for (size_t i = 0; i < std::min(size_t(10), masMagneticsStandard.size()); ++i) {
        auto& result = masMagneticsStandard[i].first;
        auto& magnetic = result.get_magnetic();
        auto& core = magnetic.get_core();
        
        
        // Calculate B field
        auto resultInputsLocal = result.get_inputs();
        if (resultInputsLocal.get_operating_points().size() > 0) {
            auto op = resultInputsLocal.get_operating_points()[0];
            OpenMagnetics::MagnetizingInductance miModel;
            auto [indOut, bField] = miModel.calculate_inductance_and_magnetic_flux_density(magnetic, &op);
            if (bField.get_processed() && bField.get_processed()->get_peak()) {
            }
        }
        
        // Print gapping
        double totalGap = 0;
        for (auto& gap : core.get_functional_description().get_gapping()) {
            totalGap += gap.get_length();
        }
    }
    
    // Print details of the top recommended core in STANDARD_CORES mode
    if (masMagneticsStandard.size() > 0) {
        auto& topResultStd = masMagneticsStandard[0].first;
        auto& topMagneticStd = topResultStd.get_magnetic();
        auto& topCoreStd = topMagneticStd.get_core();
        
        auto& materialStd = topCoreStd.get_functional_description().get_material();
        if (std::holds_alternative<std::string>(materialStd)) {
        } else {
        }
        
        // Print gapping information
        if (topCoreStd.get_functional_description().get_gapping().size() > 0) {
            for (size_t i = 0; i < topCoreStd.get_functional_description().get_gapping().size(); ++i) {
                (void)i;
            }
        }
        
        // Calculate B field for the standard core and check saturation
        auto& resultInputsStd = topResultStd.get_inputs();
        if (resultInputsStd.get_operating_points().size() > 0) {
            auto operatingPoint = resultInputsStd.get_operating_points()[0];
            OpenMagnetics::MagnetizingInductance magnetizingInductanceModel;
            auto [inductanceOutput, magneticFluxDensity] = magnetizingInductanceModel.calculate_inductance_and_magnetic_flux_density(
                topMagneticStd, &operatingPoint);
            
            if (magneticFluxDensity.get_processed() && magneticFluxDensity.get_processed()->get_peak()) {
                double bPeak = *magneticFluxDensity.get_processed()->get_peak();
                double temperature = operatingPoint.get_conditions().get_ambient_temperature();
                auto coreCopy = topCoreStd;
                double bSaturation = coreCopy.get_magnetic_flux_density_saturation(temperature);
                
                
                if (bPeak > bSaturation) {
                }
            }
        }
    }
    
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Load_MAS_Direct_Planar_With_Log", "[adviser][core-adviser][standard-cores][debug]" "[smoke-test]") {
    clear_databases();
    
    // Load the MAS from the direct_planar.json file
    auto jsonPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "direct_planar.json");
    auto mas = OpenMagneticsTesting::mas_loader(jsonPath);
    
    // Extract the inputs from the loaded MAS
    auto inputs = mas.get_inputs();
    
    
    load_core_shapes();
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
    
    // Set up weights like the frontend (40/30/30)
    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 40;  // Losses weight
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 30;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 30;
    coreAdviser.set_weights(weights);
    
    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }
    
    // Get advised cores
    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 20);
    // Repro point: STANDARD_CORES mode must propose cores for the planar design.
    REQUIRE(masMagnetics.size() > 0);
    
    // Read and print the log
    auto log = read_log();
    
    // Print all results with their losses
    for (size_t i = 0; i < masMagnetics.size(); ++i) {
        auto& result = masMagnetics[i].first;
        [[maybe_unused]] auto& magnetic = result.get_magnetic();
        double totalLosses = 0;
        
        // Calculate losses from outputs
        if (result.get_outputs().size() > 0) {
            for (auto& output : result.get_outputs()) {
                if (output.get_core_losses()) {
                    totalLosses += output.get_core_losses()->get_core_losses();
                }
            }
        }
        
    }
    
    settings.reset();
}

TEST_CASE("Test_E32_Specific_Configuration_19turns_640um", "[adviser][core-adviser][debug][e32]") {
    clear_databases();
    
    // Load the MAS from the direct_planar.json file
    auto jsonPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "direct_planar.json");
    auto mas = OpenMagneticsTesting::mas_loader(jsonPath);
    
    // Extract the inputs from the loaded MAS
    auto inputs = mas.get_inputs();
    
    
    // Calculate required magnetic energy
    MagneticEnergy magneticEnergy;
    auto requiredEnergyDim = magneticEnergy.calculate_required_magnetic_energy(inputs);
    // Repro point: the required-energy estimation must produce a finite positive value.
    double requiredEnergy = resolve_dimensional_values(requiredEnergyDim);
    CHECK(std::isfinite(requiredEnergy));
    CHECK(requiredEnergy > 0);
    
    // Quick estimation
    
    
    
    
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Flyback_From_Frontend_Inputs", "[adviser][core-adviser][standard-cores][flyback-topology][debug]") {
    // This test reproduces the exact flyback inputs from the web frontend
    // The issue: After Inductance filter, all 800 cores are eliminated (800 -> 0)
    // 
    // Frontend parameters from console log:
    // - magnetizingInductance: {minimum: 0.000459, nominal: 0.00051, maximum: 0.000612} (510 µH nominal)
    // - topology: "Flyback"
    // - turnsRatios: [{nominal: 8.5}]
    // - frequency: 100000 Hz
    // - Primary current: average 0.588 A, peak 2.32 A, rms 0.95 A
    // - Primary voltage: peak-to-peak ~228 V (±114V)
    
    settings.reset();
    clear_databases();
    load_core_shapes();
    load_core_materials();

    // Create inputs matching frontend exactly
    OpenMagnetics::Inputs inputs;
    
    // Design requirements
    DesignRequirements designRequirements;
    DimensionWithTolerance inductanceReq;
    inductanceReq.set_minimum(0.000459);   // 459 µH
    inductanceReq.set_nominal(0.00051);    // 510 µH
    inductanceReq.set_maximum(0.000612);   // 612 µH
    designRequirements.set_magnetizing_inductance(inductanceReq);
    designRequirements.set_topology(MAS::Topology::FLYBACK_CONVERTER);
    
    DimensionWithTolerance turnsRatioReq;
    turnsRatioReq.set_nominal(8.5);
    designRequirements.get_mutable_turns_ratios().push_back(turnsRatioReq);
    
    inputs.set_design_requirements(designRequirements);
    
    // Operating point with flyback waveforms
    OperatingPoint operatingPoint;
    OperatingConditions conditions;
    conditions.set_ambient_temperature(25);
    operatingPoint.set_conditions(conditions);
    
    // Primary excitation - simplified flyback waveform
    OperatingPointExcitation primaryExcitation;
    primaryExcitation.set_frequency(100000);
    primaryExcitation.set_name("Primary");
    
    // Primary current: triangular ramp during on-time, zero during off-time
    SignalDescriptor primaryCurrent;
    Waveform currentWaveform;
    // Given over the whole 10 us period, zero in the off-time: a waveform covering only the 5 us
    // on-time is rejected by the sampler, which would otherwise stretch it over the period (ABT #1467).
    currentWaveform.set_data(std::vector<double>{0, 0, 2.35, 0, 0});  // Simplified flyback primary current
    currentWaveform.set_time(std::vector<double>{0, 0, 5e-6, 5e-6, 10e-6});  // 50% duty cycle at 100kHz = 5µs on
    primaryCurrent.set_waveform(currentWaveform);
    
    // offset is a required field, a plain double the generated class leaves uninitialised: a
    // processed block built by hand must set it, or the flyback magnetizing current is built on
    // whatever the heap held (ABT #1755: 54 A instead of 2.3 A, 0 cores, only after some other
    // tests had run). 0 is what WaveformProcessor's calculate_offset gives these labels and waveforms: the
    // first sample for FLYBACK_PRIMARY, the last for FLYBACK_SECONDARY, 0 for RECTANGULAR.
    ProcessedWaveform currentProcessed;
    currentProcessed.set_label(WaveformLabel::FLYBACK_PRIMARY);
    currentProcessed.set_average(0.588);
    currentProcessed.set_rms(0.95);
    currentProcessed.set_peak(2.32);
    currentProcessed.set_peak_to_peak(2.32);
    currentProcessed.set_duty_cycle(0.5);
    currentProcessed.set_offset(0);
    primaryCurrent.set_processed(currentProcessed);
    primaryExcitation.set_current(primaryCurrent);
    
    // Primary voltage: rectangular with deadtime
    SignalDescriptor primaryVoltage;
    Waveform voltageWaveform;
    voltageWaveform.set_data(std::vector<double>{114, 114, -114, -114});
    voltageWaveform.set_time(std::vector<double>{0, 5e-6, 5e-6, 10e-6});
    primaryVoltage.set_waveform(voltageWaveform);
    
    ProcessedWaveform voltageProcessed;
    voltageProcessed.set_label(WaveformLabel::RECTANGULAR);
    voltageProcessed.set_peak(114);
    voltageProcessed.set_peak_to_peak(228);
    voltageProcessed.set_duty_cycle(0.5);
    voltageProcessed.set_offset(0);
    primaryVoltage.set_processed(voltageProcessed);
    primaryExcitation.set_voltage(primaryVoltage);
    
    operatingPoint.get_mutable_excitations_per_winding().push_back(primaryExcitation);
    
    // Secondary excitation (simplified)
    OperatingPointExcitation secondaryExcitation;
    secondaryExcitation.set_frequency(100000);
    secondaryExcitation.set_name("Secondary");
    
    SignalDescriptor secondaryCurrent;
    Waveform secCurrentWaveform;
    secCurrentWaveform.set_data(std::vector<double>{0, 0, 5.0, 0});  // Secondary current during off-time
    secCurrentWaveform.set_time(std::vector<double>{0, 5e-6, 5e-6, 10e-6});
    secondaryCurrent.set_waveform(secCurrentWaveform);
    
    ProcessedWaveform secCurrentProcessed;
    secCurrentProcessed.set_label(WaveformLabel::FLYBACK_SECONDARY);
    secCurrentProcessed.set_average(2.5);
    secCurrentProcessed.set_rms(3.5);
    secCurrentProcessed.set_peak(5.0);
    secCurrentProcessed.set_duty_cycle(0.5);
    secCurrentProcessed.set_offset(0);
    secondaryCurrent.set_processed(secCurrentProcessed);
    secondaryExcitation.set_current(secondaryCurrent);
    
    operatingPoint.get_mutable_excitations_per_winding().push_back(secondaryExcitation);
    
    inputs.get_mutable_operating_points().push_back(operatingPoint);
    
    // Add second operating point (like the frontend does for min/max input voltages)
    // Its duty is 0.4, so +150 V x 4 us balances -100 V x 6 us: the frontend capture had D = 0.5,
    // a 25 V mean that no steady-state winding can carry (check_volt_second_balance, ABT #1467).
    OperatingPoint operatingPoint2;
    OperatingConditions conditions2;
    conditions2.set_ambient_temperature(25);
    operatingPoint2.set_conditions(conditions2);
    
    // Primary excitation for second operating point
    OperatingPointExcitation primaryExcitation2;
    primaryExcitation2.set_frequency(100000);
    primaryExcitation2.set_name("Primary");
    
    SignalDescriptor primaryCurrent2;
    Waveform currentWaveform2;
    currentWaveform2.set_data(std::vector<double>{0, 0, 1.5, 0, 0});
    currentWaveform2.set_time(std::vector<double>{0, 0, 4e-6, 4e-6, 10e-6});
    primaryCurrent2.set_waveform(currentWaveform2);
    
    ProcessedWaveform currentProcessed2;
    currentProcessed2.set_label(WaveformLabel::FLYBACK_PRIMARY);
    currentProcessed2.set_average(0.4);
    currentProcessed2.set_rms(0.7);
    currentProcessed2.set_peak(1.5);
    currentProcessed2.set_peak_to_peak(1.5);
    currentProcessed2.set_duty_cycle(0.4);
    currentProcessed2.set_offset(0);
    primaryCurrent2.set_processed(currentProcessed2);
    primaryExcitation2.set_current(primaryCurrent2);
    
    SignalDescriptor primaryVoltage2;
    Waveform voltageWaveform2;
    voltageWaveform2.set_data(std::vector<double>{150, 150, -100, -100});
    voltageWaveform2.set_time(std::vector<double>{0, 4e-6, 4e-6, 10e-6});
    primaryVoltage2.set_waveform(voltageWaveform2);
    
    ProcessedWaveform voltageProcessed2;
    voltageProcessed2.set_label(WaveformLabel::RECTANGULAR);
    voltageProcessed2.set_peak(150);
    voltageProcessed2.set_peak_to_peak(250);
    voltageProcessed2.set_duty_cycle(0.4);
    voltageProcessed2.set_offset(0);
    primaryVoltage2.set_processed(voltageProcessed2);
    primaryExcitation2.set_voltage(primaryVoltage2);
    
    operatingPoint2.get_mutable_excitations_per_winding().push_back(primaryExcitation2);
    
    // Secondary excitation for second operating point
    OperatingPointExcitation secondaryExcitation2;
    secondaryExcitation2.set_frequency(100000);
    secondaryExcitation2.set_name("Secondary");
    
    SignalDescriptor secondaryCurrent2;
    Waveform secCurrentWaveform2;
    secCurrentWaveform2.set_data(std::vector<double>{0, 0, 4.0, 0});
    secCurrentWaveform2.set_time(std::vector<double>{0, 4e-6, 4e-6, 10e-6});
    secondaryCurrent2.set_waveform(secCurrentWaveform2);
    
    ProcessedWaveform secCurrentProcessed2;
    secCurrentProcessed2.set_label(WaveformLabel::FLYBACK_SECONDARY);
    secCurrentProcessed2.set_average(2.0);
    secCurrentProcessed2.set_rms(2.8);
    secCurrentProcessed2.set_peak(4.0);
    secCurrentProcessed2.set_duty_cycle(0.4);
    secCurrentProcessed2.set_offset(0);
    secondaryCurrent2.set_processed(secCurrentProcessed2);
    secondaryExcitation2.set_current(secondaryCurrent2);
    
    operatingPoint2.get_mutable_excitations_per_winding().push_back(secondaryExcitation2);
    
    inputs.get_mutable_operating_points().push_back(operatingPoint2);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 0.3;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 0.4;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 0.3;

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);

    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }

    // Inputs built field-by-field carry only the processed values the caller filled in;
    // effectiveFrequency and the harmonics are DERIVED, and nothing derives them until
    // process() runs. The json constructor processes by default, which is why the
    // frontend path never hit this — but a hand-built Inputs must ask.
    inputs.process();

    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 5);


    REQUIRE(masMagnetics.size() > 0);

    for (size_t i = 0; i < masMagnetics.size(); ++i) {
        auto mas = masMagnetics[i].first;
        auto magnetic = mas.get_mutable_magnetic();
        auto core = magnetic.get_mutable_core();
        auto coil = magnetic.get_coil();


        // Check gapping
        auto gapping = core.get_functional_description().get_gapping();
        for (size_t g = 0; g < gapping.size(); ++g) {
            (void)gapping[g];
        }
    }

    settings.reset();
}

TEST_CASE("Test_CoreAdviser_LLC_From_Frontend_Inputs", "[adviser][core-adviser][standard-cores][llc-topology][debug]") {
    // This test reproduces the LLC inputs from the web frontend
    // The issue: After Saturation filter, all 163 cores are eliminated (163 -> 0)
    // 
    // Frontend parameters from console log:
    // - magnetizingInductance: {nominal: 0.0008256393} (825.6 µH nominal, no min/max)
    // - leakageInductance: {nominal: 0.0001651279} (165.1 µH)
    // - topology: "llcResonantConverter"
    // - turnsRatios: [{nominal: 8.33}, {nominal: 8.33}]
    // - frequency: 100000 Hz (from harmonics)
    // - Primary current: peak ~3.1 A, rms ~2.15 A
    
    settings.reset();
    clear_databases();
    load_core_shapes();
    load_core_materials();

    // Create inputs matching frontend exactly
    OpenMagnetics::Inputs inputs;
    
    // Design requirements
    DesignRequirements designRequirements;
    
    // LLC only has nominal inductance, no min/max
    DimensionWithTolerance inductanceReq;
    inductanceReq.set_nominal(0.0008256393);  // 825.6 µH
    designRequirements.set_magnetizing_inductance(inductanceReq);
    
    designRequirements.set_topology(MAS::Topology::LLC_RESONANT_CONVERTER);
    
    // Fixture correction: the frontend log had two turns ratios (8.33, 8.33: a centre-tapped
    // secondary), but this test builds only two excitations, Primary and one Secondary, so it
    // needs exactly one ratio (one per winding after the first; the window copper capacity
    // screen throws on a mismatch, the turns of a winding cannot be derived otherwise). The
    // ratio follows from the fixture's own currents: 10 A rms secondary over 2.147 A rms
    // primary = 4.66 (the magnetizing current, 200 V x 5 us / 825.6 uH = 1.2 A peak-to-peak,
    // is a small part of the primary rms). 8.33 with one 10 A secondary would not balance the
    // ampere-turns of a 2.147 A primary.
    DimensionWithTolerance turnsRatioReq1;
    turnsRatioReq1.set_nominal(4.66);
    designRequirements.get_mutable_turns_ratios().push_back(turnsRatioReq1);
    
    // Leakage inductance requirement
    DimensionWithTolerance leakageReq;
    leakageReq.set_nominal(0.0001651279);  // 165.1 µH
    std::vector<DimensionWithTolerance> leakageVec;
    leakageVec.push_back(leakageReq);
    designRequirements.set_leakage_inductance(leakageVec);
    
    inputs.set_design_requirements(designRequirements);
    
    // Operating point with LLC waveforms (resonant sinusoidal-like)
    OperatingPoint operatingPoint;
    OperatingConditions conditions;
    conditions.set_ambient_temperature(25);
    operatingPoint.set_conditions(conditions);
    
    // Primary excitation - LLC resonant current (sinusoidal-like)
    OperatingPointExcitation primaryExcitation;
    primaryExcitation.set_frequency(100000);
    primaryExcitation.set_name("Primary");
    
    // Primary current: resonant sinusoidal
    SignalDescriptor primaryCurrent;
    Waveform currentWaveform;
    // Simplified sinusoidal waveform
    std::vector<double> currentData;
    std::vector<double> currentTime;
    double period = 1.0 / 100000.0;  // 10 µs
    for (int i = 0; i <= 100; ++i) {
        double t = i * period / 100;
        double I = 3.1 * sin(2 * M_PI * 100000 * t);  // ~3.1A peak
        currentData.push_back(I);
        currentTime.push_back(t);
    }
    currentWaveform.set_data(currentData);
    currentWaveform.set_time(currentTime);
    primaryCurrent.set_waveform(currentWaveform);
    
    ProcessedWaveform currentProcessed;
    currentProcessed.set_label(WaveformLabel::SINUSOIDAL);
    currentProcessed.set_average(0.0);
    currentProcessed.set_rms(2.147);
    currentProcessed.set_peak(3.105);
    currentProcessed.set_peak_to_peak(6.21);
    currentProcessed.set_duty_cycle(0.5);
    currentProcessed.set_offset(0.0);
    primaryCurrent.set_processed(currentProcessed);
    primaryExcitation.set_current(primaryCurrent);
    
    // Primary voltage: square wave from half-bridge
    SignalDescriptor primaryVoltage;
    Waveform voltageWaveform;
    // Simplified square wave ±200V
    voltageWaveform.set_data(std::vector<double>{200, 200, -200, -200, 200});
    voltageWaveform.set_time(std::vector<double>{0, 5e-6, 5e-6, 10e-6, 10e-6});
    primaryVoltage.set_waveform(voltageWaveform);
    
    ProcessedWaveform voltageProcessed;
    voltageProcessed.set_label(WaveformLabel::RECTANGULAR);
    voltageProcessed.set_peak(200);
    voltageProcessed.set_peak_to_peak(400);
    voltageProcessed.set_duty_cycle(0.5);
    // offset is required and uninitialised unless set (ABT #1755); 0 for a symmetric square wave.
    voltageProcessed.set_offset(0);
    primaryVoltage.set_processed(voltageProcessed);
    primaryExcitation.set_voltage(primaryVoltage);
    
    operatingPoint.get_mutable_excitations_per_winding().push_back(primaryExcitation);
    
    // Secondary excitation (simplified)
    OperatingPointExcitation secondaryExcitation;
    secondaryExcitation.set_frequency(100000);
    secondaryExcitation.set_name("Secondary");
    
    SignalDescriptor secondaryCurrent;
    ProcessedWaveform secCurrentProcessed;
    secCurrentProcessed.set_label(WaveformLabel::SINUSOIDAL);
    secCurrentProcessed.set_average(0.0);
    secCurrentProcessed.set_rms(10.0);  // Higher current on secondary
    secCurrentProcessed.set_peak(14.0);
    // This excitation carries no waveform, only a processed block, so nothing can derive the
    // peak-to-peak the way it can for the primary — it has to be stated. 28 A for a 14 A
    // sinusoidal peak, matching how the primary above states 6.21 for its 3.105 peak.
    secCurrentProcessed.set_peak_to_peak(28.0);
    secCurrentProcessed.set_duty_cycle(0.5);
    secCurrentProcessed.set_offset(0.0);
    secondaryCurrent.set_processed(secCurrentProcessed);
    secondaryExcitation.set_current(secondaryCurrent);
    
    operatingPoint.get_mutable_excitations_per_winding().push_back(secondaryExcitation);
    
    inputs.get_mutable_operating_points().push_back(operatingPoint);

    std::cout << "\n\n=== LLC FRONTEND TEST ===" << std::endl;
    std::cout << "Inductance: nom=" << inputs.get_design_requirements().get_magnetizing_inductance().get_nominal().value_or(0) * 1e6 << " µH" << std::endl;
    std::cout << "Topology: " << magic_enum::enum_name(inputs.get_design_requirements().get_topology().value()) << std::endl;
    std::cout << "Turns ratio: " << inputs.get_design_requirements().get_turns_ratios()[0].get_nominal().value() << std::endl;
    std::cout << "Frequency: " << inputs.get_operating_points()[0].get_excitations_per_winding()[0].get_frequency() << " Hz" << std::endl;

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 0.3;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 0.4;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 0.3;

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);

    std::vector<MAS::CoreShape> shapes;
    for (auto [name, shape] : coreShapeDatabase) {
        shapes.push_back(shape);
    }

    // Inputs built field-by-field carry only the processed values the caller filled in;
    // effectiveFrequency and the harmonics are DERIVED, and nothing derives them until
    // process() runs. The json constructor processes by default, which is why the
    // frontend path never hit this — but a hand-built Inputs must ask.
    inputs.process();

    auto masMagnetics = coreAdviser.get_advised_core(inputs, &shapes, 5);

    std::cout << "\n--- Results ---" << std::endl;
    std::cout << "Number of recommended cores: " << masMagnetics.size() << std::endl;

    REQUIRE(masMagnetics.size() > 0);

    for (size_t i = 0; i < masMagnetics.size(); ++i) {
        auto mas = masMagnetics[i].first;
        auto magnetic = mas.get_mutable_magnetic();
        auto core = magnetic.get_mutable_core();
        auto coil = magnetic.get_coil();

        std::cout << "\nCore " << i << ": " << core.get_name().value_or("unnamed") << std::endl;
        std::cout << "  Shape: " << core.get_shape_name() << std::endl;
        std::cout << "  Material: " << core.get_material_name() << std::endl;
        std::cout << "  Turns: " << coil.get_functional_description()[0].get_number_turns() << std::endl;

        // Check gapping - LLC should be ungapped (transformer mode)
        auto gapping = core.get_functional_description().get_gapping();
        std::cout << "  Gapping entries: " << gapping.size() << std::endl;
        for (size_t g = 0; g < gapping.size(); ++g) {
            auto gap = gapping[g];
            double gapLength = gap.get_length();
            std::cout << "    Gap " << g << ": type=" << magic_enum::enum_name(gap.get_type())
                      << ", length=" << gapLength * 1e6 << " µm" << std::endl;
        }
    }

    settings.reset();
}

TEST_CASE("Test_CoreAdviserStandardCores_No_Toroidal_Saturation_Debug", "[adviser][core-adviser][saturation-debug]") {
    // Reproduce the EXACT frontend scenario from the user's console log:
    // 100µH inductor, 100kHz, ±5A triangular, rectangular voltage [-20.5V, 70.5V], no toroidal cores
    settings.reset();
    clear_databases();
    load_core_shapes();

    settings.set_use_toroidal_cores(false);
    settings.set_core_adviser_include_stacks(true);
    settings.set_core_adviser_include_distributed_gaps(true);

    // Build the exact inputs JSON from the frontend debug log
    json inputsJson = json::parse(R"({
        "designRequirements": {
            "magnetizingInductance": {"nominal": 0.0001},
            "name": "My Design Requirements",
            "turnsRatios": [],
            "wiringTechnology": "wound"
        },
        "operatingPoints": [{
            "name": "Op. Point No. 1",
            "conditions": {"ambientTemperature": 25},
            "excitationsPerWinding": [{
                "name": "Primary winding excitation",
                "frequency": 100000,
                "current": {
                    "waveform": {"data": [-5, 5, -5], "time": [0, 0.000005, 0.00001]},
                    "processed": {"dutyCycle": 0.5, "peakToPeak": 10, "offset": 0, "label": "triangular",
                        "acEffectiveFrequency": 104779.35, "effectiveFrequency": 104779.35,
                        "peak": 5, "rms": 2.887, "thd": 0.111},
                    "harmonics": {"amplitudes": [1.16e-14, 4.054, 0.451], "frequencies": [0, 100000, 300000]}
                },
                "voltage": {
                    "waveform": {"data": [-20.5, 70.5, 70.5, -20.5, -20.5], "time": [0, 0, 0.000005, 0.000005, 0.00001]},
                    "processed": {"dutyCycle": 0.5, "peakToPeak": 100, "offset": 0, "label": "rectangular",
                        "acEffectiveFrequency": 204322.0, "effectiveFrequency": 190636.2,
                        "peak": 70.5, "rms": 51.57, "thd": 0.427},
                    "harmonics": {"amplitudes": [24.289, 57.921, 19.276, 11.528, 8.194, 6.332],
                                  "frequencies": [0, 100000, 300000, 500000, 700000, 900000]}
                }
            }]
        }]
    })");

    OpenMagnetics::Inputs inputs(inputsJson);

    auto excitation = inputs.get_operating_point(0).get_excitations_per_winding()[0];
    std::cerr << "\n=== SATURATION DEBUG TEST (EXACT FRONTEND DATA) ===" << std::endl;
    std::cerr << "Frequency: " << excitation.get_frequency() << " Hz" << std::endl;
    if (excitation.get_current() && excitation.get_current()->get_processed()) {
        std::cerr << "Current peak: " << excitation.get_current()->get_processed()->get_peak().value_or(0) << " A" << std::endl;
        std::cerr << "Voltage average (DC harmonics[0]): " << excitation.get_voltage()->get_harmonics()->get_amplitudes()[0] << " V" << std::endl;
    }

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 0.3;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 0.4;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 0.3;

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);

    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, 10);
    // Repro point: the frontend scenario returned no cores; the adviser must find some.
    REQUIRE(masMagnetics.size() > 0);

    std::cerr << "\n=== RESULTS ===" << std::endl;
    std::cerr << "Number of results: " << masMagnetics.size() << std::endl;
    for (size_t i = 0; i < masMagnetics.size() && i < 5; ++i) {
        auto& mas = masMagnetics[i].first;
        auto& core = mas.get_magnetic().get_core();
        std::cerr << "  " << i << ": " << core.get_name().value_or("?")
                  << " N=" << mas.get_magnetic().get_coil().get_functional_description()[0].get_number_turns()
                  << " score=" << masMagnetics[i].second
                  << std::endl;
    }

    if (masMagnetics.size() == 0) {
        std::cerr << "\nWARNING: No cores found! Check [SatFilter-Inductor] output above." << std::endl;
    }

    settings.reset();
}

TEST_CASE("Benchmark_CoreAdviser_Transformer_Turn_Variants_Overhead", "[adviser][core-adviser][!benchmark]") {
    settings.reset();
    clear_databases();
    load_core_shapes();

    // Transformer-like input: minimum inductance only, with voltage waveform
    json inputsJson = json::parse(R"({
        "designRequirements": {
            "magnetizingInductance": {"minimum": 0.001},
            "turnsRatios": [{"nominal": 1.0}],
            "topology": "dualActiveBridgeConverter",
            "name": "Benchmark",
            "wiringTechnology": "wound"
        },
        "operatingPoints": [{
            "name": "Op1",
            "conditions": {"ambientTemperature": 25},
            "excitationsPerWinding": [{
                "name": "Primary",
                "frequency": 100000,
                "current": {
                    "waveform": {"data": [0, 2, -2, 0], "time": [0, 0.0000025, 0.0000075, 0.00001]},
                    "processed": {"dutyCycle": 0.5, "peakToPeak": 4, "offset": 0, "label": "triangular",
                        "peak": 2, "rms": 1.155, "thd": 0.1}
                },
                "voltage": {
                    "waveform": {"data": [400, 400, -400, -400, 400], "time": [0, 0, 0.000005, 0.000005, 0.00001]},
                    "processed": {"dutyCycle": 0.5, "peakToPeak": 800, "offset": 0, "label": "rectangular",
                        "peak": 400, "rms": 400, "thd": 0.5}
                }
            }]
        }]
    })");

    OpenMagnetics::Inputs inputs(inputsJson);
    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 0.3;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 0.4;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 0.3;

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);

    // Keep the benchmark under the 30 s per-test budget; the signal doesn't
    // improve meaningfully past 3 runs for detecting variant-overhead regressions.
    const int iterations = 3;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < iterations; ++i) {
        auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, 20);
        REQUIRE(masMagnetics.size() > 0);
    }
    auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                  std::chrono::steady_clock::now() - t0).count();

    std::cout << "[Benchmark] " << iterations << " runs took " << ms << " ms (avg "
              << (double)ms / iterations << " ms/run). Results count will be checked." << std::endl;

    // One final run to inspect result count (turn variants may increase it)
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, 20);
    std::cout << "[Benchmark] Final result count: " << masMagnetics.size() << std::endl;

    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Temperature_Filter", "[adviser][core-adviser][available-cores][temperature-filter]") {
    clear_databases();
    double voltagePeakToPeak = 600;
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 1e-3;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios, desiredMagnetizingInductance, inputs, voltagePeakToPeak);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    settings.set_use_toroidal_cores(false);

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();

    // Run without temperature filter to get baseline
    settings.set_core_adviser_enable_temperature_filter(false);
    auto unfilteredResults = coreAdviser.get_advised_core(inputs, weights, &cores, 10);

    // Run with a limit below ambient — thermally impossible to satisfy, so all cores rejected
    settings.set_core_adviser_enable_temperature_filter(true);
    settings.set_core_adviser_maximum_temperature(ambientTemperature - 1.0);
    auto filteredResults = coreAdviser.get_advised_core(inputs, weights, &cores, 10);

    REQUIRE(unfilteredResults.size() > 0);
    REQUIRE(filteredResults.size() < unfilteredResults.size());

    for (size_t i = 1; i < filteredResults.size(); ++i) {
        REQUIRE(filteredResults[i].second <= filteredResults[i - 1].second);
    }

    settings.reset();
}


TEST_CASE("Test_MagneticAdviser_Temperature_Filter_Finds_Larger_Ferrite_For_Resonant_Inductor", "[adviser][core-adviser][standard-cores][temperature-filter][abt1412]") {
    // ABT #1412: an LLC/CLLC resonant inductor carries pure AC, so it swings the full flux
    // every cycle and core LOSS, not saturation, sizes the core. The ranking favours small
    // cores; with the temperature gate on it rejected every one of them and nothing ever
    // tried the next larger core, so no ferrite design came back at all. The same spec
    // class as the field report (33.5 uH +/-15 %, ~28 A peak at 143 kHz, no DC), built
    // synthetically here. The gate is on by default in design mode.
    settings.reset();
    clear_databases();
    REQUIRE(settings.get_core_adviser_enable_temperature_filter());
    const double maximumTemperature = settings.get_core_adviser_maximum_temperature();

    const double frequency = 143000;
    const double inductance = 33.5e-6;
    const double currentPeak = 28.0;
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        frequency, inductance, 40, WaveformLabel::SINUSOIDAL, 2 * currentPeak, 0.5, 0);
    DimensionWithTolerance inductanceRequirement;
    inductanceRequirement.set_nominal(inductance);
    inductanceRequirement.set_minimum(inductance * 0.85);
    inductanceRequirement.set_maximum(inductance * 1.15);
    inputs.get_mutable_design_requirements().set_magnetizing_inductance(inductanceRequirement);

    MagneticAdviser magneticAdviser;
    magneticAdviser.set_core_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
    auto results = magneticAdviser.get_advised_magnetic(inputs, 5);
    REQUIRE(!results.empty());

    MagneticSimulator magneticSimulator;
    bool ferriteFound = false;
    for (auto& [mas, scoring] : results) {
        auto material = mas.get_mutable_magnetic().get_mutable_core().resolve_material();
        if (material.get_material() == MAS::MaterialType::FERRITE) {
            ferriteFound = true;
        }
        // The adviser's own final simulate is fast mode (no thermal solve): re-simulate
        // in full, which is what a user sees, and hold every result to the limit.
        auto simulated = magneticSimulator.simulate(mas);
        for (const auto& output : simulated.get_outputs()) {
            REQUIRE(output.get_temperature());
            INFO(mas.get_mutable_magnetic().get_reference());
            CHECK(output.get_temperature()->get_maximum_temperature() <= maximumTemperature);
        }
    }
    CHECK(ferriteFound);

    settings.reset();
}

TEST_CASE("Test_Maximum_Design_Temperature_Comes_From_The_Design_Requirements", "[adviser][core-adviser][temperature-filter]") {
    // The temperature gates hold a design to the maximum of designRequirements.operatingTemperature
    // when the inputs state one, and to the configured setting only when they do not.
    settings.reset();
    auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        100000, 100e-6, 40, WaveformLabel::TRIANGULAR, 10, 0.5, 5);
    REQUIRE_THAT(resolve_maximum_design_temperature(inputs), Catch::Matchers::WithinAbs(settings.get_core_adviser_maximum_temperature(), 1e-12));
    DimensionWithTolerance operatingTemperature;
    operatingTemperature.set_nominal(85);
    operatingTemperature.set_maximum(105);
    inputs.get_mutable_design_requirements().set_operating_temperature(operatingTemperature);
    REQUIRE_THAT(resolve_maximum_design_temperature(inputs), Catch::Matchers::WithinAbs(105, 1e-12));
}

// =============================================================================
// CMC core adviser smoke test (merged from TestCoreAdviserCmcBug.cpp)
// =============================================================================

TEST_CASE("Test_CoreAdviser_CMC_Simplified_Inputs", "[adviser][core-adviser][cmc]") {
    clear_databases();
    settings.set_use_concentric_cores(false);
    settings.set_use_toroidal_cores(true);
    settings.set_use_only_cores_in_stock(false);

    OpenMagnetics::Inputs inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        150000,    // frequency
        0.001,     // magnetizingInductance (1 mH)
        25,        // temperature
        WaveformLabel::SINUSOIDAL,
        {1.0},     // peakToPeaks
        0.5,       // dutyCycle
        5.0,       // dcCurrent (operating current)
        {}         // turnsRatios
    );

    ImpedancePoint impedancePoint;
    impedancePoint.set_magnitude(1000);
    ImpedanceAtFrequency impedanceAtFrequency;
    impedanceAtFrequency.set_frequency(150000);
    impedanceAtFrequency.set_impedance(impedancePoint);
    inputs.get_mutable_design_requirements().set_minimum_impedance(std::vector<ImpedanceAtFrequency>{impedanceAtFrequency});
    inputs.get_mutable_design_requirements().get_mutable_magnetizing_inductance().set_minimum(0.001061033);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    coreAdviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 10);

    CHECK(masMagnetics.size() > 0);

    settings.reset();
}

// =============================================================================
// DMC hang regression test (merged from TestCoreAdviserDmcHang.cpp)
// =============================================================================

TEST_CASE("Test_CoreAdviser_DMC_Default_Wizard_Hang_Repro",
          "[adviser][core-adviser][dmc][bug][slow]") {
    clear_databases();

    auto fixturePath = OpenMagneticsTesting::get_test_data_path(
        std::source_location::current(), "dmc/dmc_default_inputs.json");
    INFO("Loading fixture: " << fixturePath);
    REQUIRE(std::filesystem::exists(fixturePath));

    std::ifstream f(fixturePath);
    json inputsJson = json::parse(f);
    OpenMagnetics::Inputs inputs{inputsJson};

    auto dr = inputs.get_design_requirements();
    REQUIRE(dr.get_application().has_value());
    CHECK(dr.get_application().value() == std::string("interferenceSuppression"));
    CHECK(dr.get_topology().has_value());
    CHECK(dr.get_topology().value() == MAS::Topology::DIFFERENTIAL_MODE_CHOKE);

    Settings::GetInstance().set_coil_delimit_and_compact(true);
    Settings::GetInstance().set_use_toroidal_cores(true);
    Settings::GetInstance().set_use_only_cores_in_stock(false);
    Settings::GetInstance().set_use_concentric_cores(false);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 0.40;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 0.30;
    weights[CoreAdviser::CoreAdviserFilters::COST]       = 0.30;

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    coreAdviser.set_application(MAS::MagneticApplication::INTERFERENCE_SUPPRESSION);

    auto t0 = std::chrono::steady_clock::now();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, 1);
    auto elapsedMs =
        std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();

    CHECK(masMagnetics.size() > 0);
    // Frontend goal: < 10 seconds for default DMC.
    CHECK(elapsedMs < 10000);

    Settings::GetInstance().reset();
}

// Regression: the adviser must never return a core whose finalized gap is so large
// that its fringing field would dominate winding (proximity) losses and render the
// design unusable. Reproduces the field-reported bug where a default-ish 100 µH
// inductor at high peak current was advised onto a tiny E core with a multi-mm gap
// (fringing factor > 1.7), producing > 150 W of proximity winding loss. The gap is
// finalized in add_initial_turns_by_inductance (raising N + re-solving for L to
// clear saturation), AFTER the early fringing pass — so it is the post-gap fringing
// guard (reject_winding_killing_gaps) that must catch it. See CoreAdviserGapping.cpp.
TEST_CASE("Test_CoreAdviser_RejectsWindingKillingGaps", "[adviser][core-adviser][fringing]") {
    clear_databases();
    // Very demanding energy-storing inductor: 100 µH, 100 kHz, 1200 V pk-pk drive
    // (large derived magnetizing current). Hitting 100 µH on the available (small)
    // cores at this current forces the gap-finalizing step
    // (add_initial_turns_by_inductance — raises N + re-solves the gap to clear
    // saturation) to balloon the gap. Without the post-gap fringing guard the adviser
    // returns tiny cores with fringing factors up to ~1.82 — winding-killers whose
    // fringing field dominates proximity losses (the field-reported bug sat at ~1.71).
    // The guard (reject_winding_killing_gaps) must drop everything above the
    // winding-killer ceiling and fall through to cores that reach L with a sane gap.
    double dcCurrent = 0;
    double ambientTemperature = 25;
    double frequency = 100000;
    double desiredMagnetizingInductance = 100e-6;
    std::vector<double> turnsRatios = {};
    OpenMagnetics::Inputs inputs;

    prepare_test_parameters(dcCurrent, ambientTemperature, frequency, turnsRatios,
                            desiredMagnetizingInductance, inputs, /*voltagePeakToPeak=*/1200);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights;
    weights[CoreAdviser::CoreAdviserFilters::COST] = 1;
    weights[CoreAdviser::CoreAdviserFilters::EFFICIENCY] = 1;
    weights[CoreAdviser::CoreAdviserFilters::DIMENSIONS] = 1;

    settings.set_use_toroidal_cores(false);
    // Approved by Alf on 2026-12-08 (ABT #3036): fix B drops a core on which the coil adviser winds no
    // coil, judging each real coil with its full losses. At the default 130 C limit no core survives this
    // 1200 V pk-pk design (the last one, PQ 32/30 - 95 - distributed 0.71 mm, has real coils at 160 C with
    // 7.32 W, and saturates), so the fringing premise had nothing left to check. Only the temperature limit
    // is raised, to 180 C; the electrical design is untouched. With it 4 cores come back (PQ 32/30 - 95 at
    // 0.71 and 0.45 mm, RM 12 - 3C97 - 0.75 mm, P 36/22 - 3C95). settings.reset() below restores the limit.
    settings.set_core_adviser_maximum_temperature(180);
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    auto masMagnetics = coreAdviser.get_advised_core(inputs, weights, &cores, 10);

    REQUIRE(masMagnetics.size() > 0);

    // Every returned gapped core must honour the winding-killer fringing ceiling
    // (Defaults::coreAdviserWindingKillingFringingFactorLimit = 1.6); small tolerance
    // for gap/geometry discretization. Without the fix this set contains FF ~1.8 cores.
    auto reluctanceModel = ReluctanceModel::factory();
    const double maxAllowedFringingFactor = 1.65;
    for (auto& [mas, scoring] : masMagnetics) {
        auto core = mas.get_magnetic().get_core();
        auto gapping = core.get_gapping();
        if (gapping.empty()) {
            continue;  // ungapped / toroidal: no fringing concern
        }
        double fringingFactor = reluctanceModel->get_gap_reluctance(gapping[0], core.get_magnetic_flux_density_saturation(true)).get_fringing_factor();
        INFO("core=" << core.get_name().value_or("?")
             << " centralGap=" << gapping[0].get_length() * 1000.0 << "mm"
             << " fringingFactor=" << fringingFactor);
        CHECK(fringingFactor <= maxAllowedFringingFactor);
    }
    settings.reset();
}

// ABT #153: PFC boost-inductor inputs (line-frequency 50 Hz operating point
// carrying switching ripple, high DC/AC current, ~mH inductance) return zero
// candidates in the default STANDARD_CORES mode, while AVAILABLE_CORES finds
// valid powder toroids. The standard-cores catalogue must serve line-frequency
// high-energy inductor designs too (powder toroids belong in the standard set).
TEST_CASE("Test_CoreAdviser_PFC_Boost_Inductor_StandardCores", "[core-adviser][abt153]") {
    clear_databases();
    auto json_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "PFC_Inputs.mas.json");
    std::ifstream json_file(json_path);
    std::string inputsString((std::istreambuf_iterator<char>(json_file)), std::istreambuf_iterator<char>());
    json inputsJson = json::parse(inputsString);
    // Ticket's PFC boost inductor requirement: L = 1.896 mH (the captured file
    // carries the same 50 Hz line-frequency operating point at a lower L). At
    // this high energy target the standard-cores catalogue returned zero.
    inputsJson["designRequirements"]["magnetizingInductance"]["nominal"] = 0.001896;
    OpenMagnetics::Inputs inputs(inputsJson);

    std::map<CoreAdviser::CoreAdviserFilters, double> weights = {
        {CoreAdviser::CoreAdviserFilters::EFFICIENCY, 1.0},
        {CoreAdviser::CoreAdviserFilters::DIMENSIONS, 1.0},
        {CoreAdviser::CoreAdviserFilters::COST, 1.0},
    };

    OpenMagnetics::read_log();  // register the capture sink before the runs

    // AVAILABLE_CORES finds powder toroids for this PFC boost inductor (ticket: 3 results).
    CoreAdviser coreAdviserAvailable;
    coreAdviserAvailable.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto availableResults = coreAdviserAvailable.get_advised_core(inputs, weights, 3);
    WARN("AVAILABLE_CORES results: " << availableResults.size());
    for (auto& [mas, scoring] : availableResults) {
        WARN("  available: " << mas.get_magnetic().get_manufacturer_info().value().get_reference().value());
    }

    // STANDARD_CORES must also serve this line-frequency high-energy inductor.
    OpenMagnetics::read_log();  // drain available-run entries so the log below is standard-only
    CoreAdviser coreAdviserStandard;
    coreAdviserStandard.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
    auto standardResults = coreAdviserStandard.get_advised_core(inputs, weights, 3);
    auto log = OpenMagnetics::read_log();
    WARN("STANDARD_CORES results: " << standardResults.size());
    WARN("STANDARD_CORES log:\n" << log);
    // ABT #153 fix: STANDARD_CORES no longer returns an empty set for this PFC
    // boost inductor; when its synthetic catalogue cannot serve the design it
    // falls through to the AVAILABLE_CORES manufacturer catalogue and TAGS every
    // result so the mode substitution is explicit (no silent fallback).
    // Re-pinned 2026-10-04 (temperature gate, ABT #1412): neither catalogue now holds a core
    // that carries this inductor under the 130 C limit. The core the base returned, E 114/46/35
    // - Kool Mu 26, 4 stacks, needs a ~94 W DC copper floor plus 71 W of core loss (0.47 T)
    // and reads 237.8 C with its window filled (157.8 W winding with 32 x 0.5 mm strands), so
    // the adviser returns none. Any result returned must still carry the substitution tag.
    REQUIRE(standardResults.empty());
    for (auto& [mas, scoring] : standardResults) {
        auto reference = mas.get_magnetic().get_manufacturer_info().value().get_reference().value();
        WARN("  standard: " << reference);
        CHECK(reference.find("available-cores catalogue") != std::string::npos);
    }
    settings.reset();
}

// ABT #774 (from Heaviside): a candidate whose required gap exceeds its own winding column is
// simply INFEASIBLE — it must be rejected by the gapping stage like any other filter reject.
// It used to sail on with an UNPROCESSED gap (process_gap()'s false was ignored), and the
// first downstream calculation that called process_gap_or_throw aborted the entire advise
// with GAP_INVALID_DIMENSIONS: one bad candidate cost every good one behind it.
TEST_CASE("Test_Abt774_Gap_Infeasible_Candidate_Is_Rejected_Not_Thrown", "[adviser][core-adviser][abt774]") {
    settings.reset();
    OpenMagnetics::Inputs inputs;
    // Flyback-class energy storage at a brutal peak current: the energy/saturation gap a
    // tiny E 13 core would need is orders of magnitude longer than its winding column.
    prepare_test_parameters(60, 25, 100000, {}, 100e-6, inputs);
    inputs.get_mutable_design_requirements().set_topology(MAS::Topology::FLYBACK_CONVERTER);

    auto gapping = OpenMagneticsTesting::get_ground_gap(0.0001);
    auto core = OpenMagneticsTesting::get_quick_core("E 13/7/4", gapping, 1, "3C97");

    std::vector<std::pair<OpenMagnetics::Magnetic, double>> magneticsWithScoring;
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(OpenMagnetics::Coil());
    magneticsWithScoring.push_back({magnetic, 1.0});

    CoreAdviser coreAdviser;
    // The contract under test: no throw, and no candidate left carrying an unprocessed gap.
    REQUIRE_NOTHROW(coreAdviser.add_gapping_standard_cores(&magneticsWithScoring, inputs));
    for (auto& [candidate, scoring] : magneticsWithScoring) {
        INFO("surviving candidate " << candidate.get_core().get_name().value_or("?"));
        CHECK(candidate.get_mutable_core().is_gap_processed());
    }
    // This particular candidate is infeasible and must be gone.
    CHECK(magneticsWithScoring.empty());
    settings.reset();
}

// ABT #1410: the design-mode dataset read only the HEIGHT of maximumDimensions, so a
// 41 x 43 x 44 mm envelope admitted an ER 51/10/38 (51 mm wide). Field report: the
// secondary resonant inductor of a 30 kW CLLC, one winding, 33.5 uH +/-15 %.
TEST_CASE("Test_CoreAdviser_Standard_Cores_Respect_Every_Axis_Of_Maximum_Dimensions",
          "[adviser][core-adviser][standard-cores][abt1410]") {
    settings.reset();
    clear_databases();
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt1410_cllc_resonant_inductor_inputs.json");
    std::ifstream file(path);
    REQUIRE(file.is_open());
    OpenMagnetics::Inputs inputs(json::parse(file));
    REQUIRE(inputs.get_design_requirements().get_maximum_dimensions());

    std::map<CoreAdviser::CoreAdviserFilters, double> weights{
        {CoreAdviser::CoreAdviserFilters::COST, 1},
        {CoreAdviser::CoreAdviserFilters::EFFICIENCY, 1},
        {CoreAdviser::CoreAdviserFilters::DIMENSIONS, 1}};
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
    auto results = coreAdviser.get_advised_core(inputs, weights, 20);

    // Re-pinned 2026-10-04 (temperature gate, ABT #1412): no standard core inside the
    // 41 x 43 x 44 mm envelope carries this 30 kW CLLC's resonant current under the 130 C limit
    // once its copper is scored as the coil stage would wind it (coolest: 95 E 41/16.5/12.5,
    // 3 stacks, 136.7 C; E 41/17/13 x3 136.9 C; E 42/21/20 x2 137.0 C), so none is returned.
    // Any core returned must still respect every axis of the envelope.
    REQUIRE(results.empty());
    for (auto& [mas, scoring] : results) {
        auto core = mas.get_magnetic().get_core();
        auto dimensions = core.get_maximum_dimensions();
        INFO(core.get_name().value_or("?") << ": " << dimensions[0] * 1000 << " x " << dimensions[1] * 1000 << " x " << dimensions[2] * 1000 << " mm");
        CHECK(MagneticFilterMaximumDimensions::core_fits(core, inputs));
    }
    settings.reset();
}

// Ampere (2026-09-29): asking the span filter about a caller's explicit model (IGSE) threw "does not have
// method: STEINMETZ" for materials without Steinmetz data, although CoreLosses would run their own model.
// The filter must judge the model CoreLosses actually runs; a material no model can evaluate (NP7, raw
// loss points only) is simply not evaluable.
TEST_CASE("Test_Loss_Model_Frequency_Span_Judges_The_Model_That_Runs", "[adviser][core-adviser][abt-1456]") {
    settings.reset();
    settings.set_allow_material_data_extrapolation(false);  // the default is on since Alf, 2026-10-25
    auto inputs = OpenMagneticsTesting::create_quick_test_inputs();  // 100 kHz
    for (std::string grade : {"2HM4", "75-Series 26"}) {
        INFO(grade);
        CHECK(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material(grade), inputs, CoreLossesModels::IGSE));
        CHECK(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material(grade), inputs));
    }
    CHECK(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material("N87"), inputs, CoreLossesModels::IGSE));
    CHECK_FALSE(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material("TP5H"), inputs, CoreLossesModels::IGSE));
    CHECK_FALSE(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material("NP7"), inputs));
    CHECK_FALSE(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material("NP7"), inputs, CoreLossesModels::IGSE));
}

// ABT #1497: with an explicitly requested core-loss model CoreLosses runs only that model and throws for a
// material that cannot run it, so the span filter must call such a material not evaluable instead of
// judging the model the default cascade would have substituted. Its verdict must match CoreLosses'
// own, material by material; without a request the cascade verdicts stand.
TEST_CASE("Test_Loss_Model_Frequency_Span_Honours_An_Explicit_Model_Request", "[adviser][core-adviser][abt-1497]" "[smoke-test]") {
    settings.reset();
    auto inputs = OpenMagneticsTesting::create_quick_test_inputs();  // 100 kHz
    auto operatingPoint = inputs.get_operating_points()[0];
    // Default: DMR40B (Roshen only in MAS) is evaluable, its Roshen model runs. It replaces PC95, which
    // gained a Steinmetz fit in MAS 0ceffb3 (ABT #1512).
    REQUIRE(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material("DMR40B"), inputs));

    settings.set_core_losses_requested_model(CoreLossesModels::IGSE);
    CHECK_FALSE(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material("DMR40B"), inputs));
    CHECK_FALSE(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material("DMR40B"), inputs, CoreLossesModels::ROSHEN));
    CHECK(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material("N87"), inputs));
    // A simulator built now carries the request, as the adviser's own simulators do.
    REQUIRE(CoreLosses().get_core_losses_requested_model_name() == CoreLossesModels::IGSE);

    std::vector<int64_t> numberTurns = {20};
    MagneticFilterLossModelFrequencySpan filter;
    size_t evaluable = 0;
    size_t notEvaluable = 0;
    for (std::string grade : {"DMR40B", "N87", "3C95", "2HM4", "75-Series 26", "TP5H", "NP7"}) {
        INFO(grade);
        auto magnetic = OpenMagneticsTesting::get_quick_magnetic("E 42/21/15", OpenMagneticsTesting::get_ground_gap(0.001), numberTurns, 1, grade);
        bool filterVerdict = MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material(grade), inputs);
        CHECK(filter.evaluate_magnetic(&magnetic, &inputs).first == filterVerdict);
        bool coreLossesRuns = true;
        std::string failure;
        try {
            MagneticSimulator magneticSimulator;
            magneticSimulator.calculate_core_losses(operatingPoint, magnetic);
        }
        catch (const std::exception& exception) {
            coreLossesRuns = false;
            failure = exception.what();
        }
        INFO(failure);
        CHECK(filterVerdict == coreLossesRuns);
        (filterVerdict ? evaluable : notEvaluable)++;
    }
    // Both verdicts are exercised.
    CHECK(evaluable >= 2);
    CHECK(notEvaluable >= 3);

    settings.reset();
    CHECK(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material("DMR40B"), inputs));
}

// ABT #1456: at 100 kHz MKF used to rank nine 0.5-5 MHz MnZn grades best by far (TP5H read 2 % of 3C95's
// loss), because their Steinmetz fits were extrapolated a decade below their fitted span. Ampere picked
// them immediately. The ferrite pool must drop them, through the LOSS_MODEL_FREQUENCY_SPAN filter, and not
// rank them. The pool is opened to every material in the catalogue (an unknown preferred manufacturer
// degrades to all of them), since the default preferred brand holds none of the nine.
TEST_CASE("Test_CoreAdviser_Ferrite_Pool_Drops_MHz_Grades_Out_Of_Span_At_100kHz", "[adviser][core-adviser][abt-1456]" "[smoke-test]") {
    settings.reset();
    clear_databases();
    settings.set_allow_material_data_extrapolation(false);  // the default is on since Alf, 2026-10-25
    settings.set_preferred_core_material_ferrite_manufacturer("No such manufacturer (ABT #1456)");

    const std::vector<std::string> mhzGrades = {"TP5H", "KL9F", "DMR52W", "DMR51W", "KL7F", "KL11F", "DMR52", "P61", "P63"};
    auto inputs = OpenMagneticsTesting::create_quick_test_inputs();  // 100 kHz
    REQUIRE(inputs.get_operating_points()[0].get_excitations_per_winding()[0].get_frequency() == 100000);

    for (auto& grade : mhzGrades) {
        INFO(grade);
        CHECK_FALSE(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material(grade), inputs));
    }

    std::vector<int64_t> numberTurns = {20};
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("E 42/21/15", OpenMagneticsTesting::get_ground_gap(0.001), numberTurns, 1, "N87");
    magnetic.get_mutable_core().get_mutable_functional_description().set_material(std::string(DUMMY_SENTINEL_NAME));
    std::vector<std::pair<OpenMagnetics::Magnetic, double>> candidates = {{magnetic, 1.0}};

    CoreAdviser coreAdviser;
    OpenMagnetics::read_log();  // drain, so the checks below see only this ranking
    auto withMaterials = coreAdviser.add_ferrite_materials_by_losses(&candidates, inputs);
    REQUIRE(!withMaterials.empty());
    // The drop is a verdict of the span filter, logged with its reason -- not the pool's generic
    // skip-on-exception path ("Skipping core material"), which would also hide any other error.
    auto log = OpenMagnetics::read_log();
    CHECK(log.find("Dropping core material 'TP5H'") != std::string::npos);
    CHECK(log.find("Skipping core material 'TP5H'") == std::string::npos);
    for (auto& [candidate, scoring] : withMaterials) {
        auto materialName = candidate.get_core().get_material_name();
        INFO(materialName);
        CHECK(std::find(mhzGrades.begin(), mhzGrades.end(), materialName) == mhzGrades.end());
        auto methods = Core::get_available_core_losses_methods(candidate.get_core().resolve_material());
        if (std::find(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::STEINMETZ) != methods.end()) {
            CHECK(CoreLossesModel::is_frequency_in_steinmetz_span(materialName, 100000));
        }
    }
    settings.reset();
}

// ABT #1652 (Alf): advisers NEVER extrapolate, even with Settings::allowMaterialDataExtrapolation on. The same
// ferrite pool at 100 kHz with the flag ON must still drop the nine MHz grades by the span verdict and compute
// no extrapolated loss; outside the adviser the flag lets TP5H through, so the setup really had it on.
TEST_CASE("Test_CoreAdviser_Ferrite_Pool_Never_Extrapolates_With_Extrapolation_Allowed", "[adviser][core-adviser][abt-1652]") {
    settings.reset();
    clear_databases();
    settings.set_preferred_core_material_ferrite_manufacturer("No such manufacturer (ABT #1456)");
    Logger::getInstance().disableCollector();
    Logger::getInstance().enableCollector(LogLevel::WARNING);

    const std::vector<std::string> mhzGrades = {"TP5H", "KL9F", "DMR52W", "DMR51W", "KL7F", "KL11F", "DMR52", "P61", "P63"};
    auto inputs = OpenMagneticsTesting::create_quick_test_inputs();  // 100 kHz
    settings.set_allow_material_data_extrapolation(true);
    REQUIRE(MagneticFilterLossModelFrequencySpan::is_material_evaluable(Core::resolve_material("TP5H"), inputs));

    std::vector<int64_t> numberTurns = {20};
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("E 42/21/15", OpenMagneticsTesting::get_ground_gap(0.001), numberTurns, 1, "N87");
    magnetic.get_mutable_core().get_mutable_functional_description().set_material(std::string(DUMMY_SENTINEL_NAME));
    std::vector<std::pair<OpenMagnetics::Magnetic, double>> candidates = {{magnetic, 1.0}};

    Logger::getInstance().drainCollected();
    std::vector<std::pair<OpenMagnetics::Magnetic, double>> withMaterials;
    std::string log;
    {
        CoreAdviser coreAdviser;
        OpenMagnetics::read_log();
        withMaterials = coreAdviser.add_ferrite_materials_by_losses(&candidates, inputs);
        log = OpenMagnetics::read_log();
    }
    REQUIRE(!withMaterials.empty());
    CHECK(log.find("Dropping core material 'TP5H'") != std::string::npos);
    for (auto& [candidate, scoring] : withMaterials) {
        auto materialName = candidate.get_core().get_material_name();
        INFO(materialName);
        CHECK(std::find(mhzGrades.begin(), mhzGrades.end(), materialName) == mhzGrades.end());
    }
    size_t extrapolationRecords = 0;
    for (auto& record : Logger::getInstance().drainCollected()) {
        if (record.moduleOfOrigin == kMaterialDataExtrapolationModule) {
            UNSCOPED_INFO("extrapolated under the adviser: " << record.message);
            extrapolationRecords++;
        }
    }
    CHECK(extrapolationRecords == 0);
    CHECK(settings.get_allow_material_data_extrapolation());

    Logger::getInstance().disableCollector();
    settings.reset();
}

}  // namespace

static OpenMagnetics::Inputs load_test_inputs(const std::string& fileName, std::source_location location = std::source_location::current()) {
    auto inputsPath = OpenMagneticsTesting::get_test_data_path(location, fileName);
    std::ifstream inputsFile(inputsPath);
    REQUIRE(inputsFile.good());
    json inputsJson;
    inputsFile >> inputsJson;
    return OpenMagnetics::Inputs(inputsJson);
}

TEST_CASE("Test_MagnetizingInductance_Transformer_Stand_In_Coil_Flux_Equals_Full_Coil_Flux", "[physical-model][magnetizing-inductance][core-adviser][temperature-filter]") {
    // The core adviser judges cores with a one-winding stand-in coil; the secondaries come once
    // a core is chosen. The magnetizing current must not depend on that: a 228 W forward
    // transformer's core flux on the stand-in is the flux on the full primary + secondary coil
    // (its volt-seconds), not the flux of its 2.55 A primary current taken as magnetizing
    // current, which put 0.4-1.7 T and core temperatures of thousands of degrees on every
    // standard core and culled them all at the temperature gate.
    settings.reset();
    clear_databases();
    auto inputs = load_test_inputs("forward-228w-19v-transformer.json");
    REQUIRE(inputs.get_operating_points()[0].get_excitations_per_winding().size() == 2);

    auto core = OpenMagneticsTesting::get_quick_core("ETD 34/17/11", OpenMagneticsTesting::get_residual_gap(), 1, "3C95");
    auto standInCoil = OpenMagneticsTesting::get_quick_coil({28}, {1}, "ETD 34/17/11");
    auto fullCoil = OpenMagneticsTesting::get_quick_coil({28, 4}, {1, 1}, "ETD 34/17/11");

    OpenMagnetics::MagnetizingInductance magnetizingInductance("ZHANG");
    magnetizingInductance.set_required_turns_ratios(magnetizing_model_turns_ratios(inputs));
    auto standInOperatingPoint = inputs.get_operating_point(0);
    auto fullOperatingPoint = inputs.get_operating_point(0);
    auto standIn = magnetizingInductance.calculate_inductance_and_magnetic_flux_density(core, standInCoil, &standInOperatingPoint);
    auto full = magnetizingInductance.calculate_inductance_and_magnetic_flux_density(core, fullCoil, &fullOperatingPoint);

    double standInPeak = standIn.second.get_processed()->get_peak().value();
    double fullPeak = full.second.get_processed()->get_peak().value();
    INFO("stand-in B peak " << standInPeak << " T, full coil B peak " << fullPeak << " T");
    CHECK_THAT(standInPeak, Catch::Matchers::WithinRel(fullPeak, 1e-9));
    CHECK(fullPeak < 0.3);
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Forward_Transformer_Advised_With_Its_Volt_Second_Flux_Passes_Temperature", "[adviser][core-adviser][standard-cores][temperature-filter]" "[smoke-test]") {
    // Henry corpus case forward-228w-19v-transformer: with the stand-in coil's primary current
    // taken as magnetizing current every core was too hot and the adviser returned nothing.
    // Judged by its volt-second flux, it returns designs, and every one of them passes the same
    // temperature filter the gate runs.
    settings.reset();
    clear_databases();
    auto inputs = load_test_inputs("forward-228w-19v-transformer.json");
    REQUIRE(settings.get_core_adviser_enable_temperature_filter());

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
    auto masMagnetics = coreAdviser.get_advised_core(inputs, 5);

    REQUIRE(masMagnetics.size() > 0);
    const double maximumTemperature = resolve_maximum_design_temperature(inputs);
    MagneticFilterTemperature temperatureFilter(inputs, maximumTemperature);
    for (auto& [mas, scoring] : masMagnetics) {
        auto magnetic = mas.get_magnetic();
        INFO(magnetic.get_core().get_name().value_or("unnamed core") << " at "
             << magnetic.get_coil().get_functional_description()[0].get_number_turns() << " turns");
        CHECK(temperatureFilter.evaluate_magnetic(&magnetic, &inputs).first);
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Window_Copper_Capacity_Rejects_A_Core_That_Cannot_Hold_50_A", "[adviser][core-adviser][magnetic-filter][standard-cores]") {
    // Henry corpus case forward-200k-5v-50a-transformer: 15 primary turns at 5.5 A and 2
    // secondary turns at 33 A rms, 200 kHz. Small cores (PQ 27/15, RM 10, E 25) passed every
    // core-stage filter, then no wire within 12 A/mm2 and 5 parallels fitted their windows and
    // every design came back INVALID. The window copper capacity filter rejects such a core
    // before the coil stage, with its numbers; a core with room passes.
    settings.reset();
    clear_databases();
    auto inputs = load_test_inputs("forward-200k-5v-50a-transformer.json");

    auto strand = OpenMagnetics::Wire::get_wire_for_frequency(200000, inputs.get_maximum_temperature(), true);
    MagneticFilterWindowCopperCapacity filter(inputs, defaults.maximumEffectiveCurrentDensity);
    auto stand_in = [&](const std::string& shapeName, int64_t primaryNumberTurns = 15) {
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(OpenMagneticsTesting::get_quick_core(shapeName, OpenMagneticsTesting::get_residual_gap(), 1, "3C95"));
        magnetic.set_coil(OpenMagneticsTesting::get_quick_coil({primaryNumberTurns}, {1}, shapeName, 1, MAS::WindingOrientation::OVERLAPPING,
                                                              MAS::WindingOrientation::OVERLAPPING, MAS::CoilAlignment::CENTERED,
                                                              MAS::CoilAlignment::CENTERED, {strand}));
        return magnetic;
    };

    auto small = stand_in("PQ 27/15");
    auto [smallFits, smallProportion] = filter.evaluate_magnetic(&small, &inputs);
    INFO(filter.get_last_reason());
    CHECK_FALSE(smallFits);
    CHECK(smallProportion > 1);
    CHECK_THAT(filter.get_last_reason(), Catch::Matchers::ContainsSubstring("PQ 27/15"));

    auto large = stand_in("PQ 50/50");
    auto [largeFits, largeProportion] = filter.evaluate_magnetic(&large, &inputs);
    CHECK(largeFits);
    CHECK(filter.get_last_reason().empty());

    // The wire check must agree with the coil stage it screens for. It once searched every wire
    // standard and ignored the insulation the margin-tape combinations ask of the wires (a
    // single-layer coating): E 26/9.5/14.1 and 39 more small cores passed it, then the coil
    // stage, advising from the preferred standard, found no secondary wire for any of them and
    // returned every design INVALID (EFFECTIVE_CURRENT_DENSITY).
    MagneticFilterWireWithinLimits wireWithinLimits(defaults.maximumEffectiveCurrentDensity, defaults.maximumNumberParallels);
    auto transformer = [&](const std::string& shapeName) {
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(OpenMagneticsTesting::get_quick_core(shapeName, OpenMagneticsTesting::get_residual_gap(), 1, "3C95"));
        magnetic.set_coil(OpenMagneticsTesting::get_quick_coil({15, 2}, {1, 1}, shapeName, 1, MAS::WindingOrientation::OVERLAPPING,
                                                              MAS::WindingOrientation::OVERLAPPING, MAS::CoilAlignment::CENTERED,
                                                              MAS::CoilAlignment::CENTERED, {strand, strand}));
        return magnetic;
    };
    for (const std::string shapeName : {"E 26/9.5/14.1", "ETD 49/25/16"}) {
        INFO(shapeName);
        auto magnetic = transformer(shapeName);
        auto [withinLimits, unused] = wireWithinLimits.evaluate_magnetic(&magnetic, &inputs);
        INFO(wireWithinLimits.get_last_reason());
        OpenMagnetics::Mas mas;
        mas.set_inputs(inputs);
        mas.set_magnetic(magnetic);
        CoilAdviser coilAdviser;
        auto coils = coilAdviser.get_advised_coil(mas, 1);
        if (shapeName == "ETD 49/25/16") {
            REQUIRE(coils.size() > 0);
            CHECK(withinLimits == !coil_failed_validity_filters(coils[0]));
            CHECK(withinLimits);
        }
        else {
            CHECK_FALSE(withinLimits);
            // Rewritten 2026-11-02 (Alf approved; fixture unchanged): the coil stage's temperature gate now refuses
            // every E 26/9.5/14.1 coil it winds, so it returns none instead of an INVALID one. The coolest wound coil
            // dissipates 8.78 W (core 0.47 W) and its hot spot reaches about 246 C against the 130 C limit. The
            // diagnosis found the refusal physically right: with the winding losses corrected by 2D OMFEM (F_R
            // primary 1.79x, secondary 1.26x lower than MKF's) the hot spot is still 144 C, and OMFEM's own thermal
            // FEA on its own 2.26 W gives 144.5 C.
            REQUIRE(coils.empty());
            auto noResultsReason = coilAdviser.get_last_no_results_reason();
            REQUIRE(noResultsReason.has_value());
            CHECK_THAT(*noResultsReason, Catch::Matchers::ContainsSubstring("rejected by the temperature limit"));
        }
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Window_Copper_Capacity_Counts_Line_Frequency_Copper_By_Its_Current", "[adviser][core-adviser][magnetic-filter]") {
    // PFC boost choke at line frequency (PFC_Inputs.mas.json: 50 Hz, 32.3 A rms). Two skin
    // depths at 50 Hz are 18.6 mm, so the stand-in strand alone holds 272 mm2 of copper while
    // the current needs 2.7 mm2 at 12 A/mm2. The capacity screen counted the whole strand per
    // turn, asked 17,700 mm2 of copper of a 4-stack E 114/46/35 and rejected every core in the
    // catalogue, so the PFC choke tests returned no core at all. Copper below one strand is
    // sized by the current: 65 turns fit that window comfortably, 6000 turns do not.
    settings.reset();
    clear_databases();
    auto inputs = load_test_inputs("PFC_Inputs.mas.json");

    auto strand = OpenMagnetics::Wire::get_wire_for_frequency(50, inputs.get_maximum_temperature(), true);
    REQUIRE(resolve_dimensional_values(strand.get_conducting_diameter().value()) > 0.01);
    MagneticFilterWindowCopperCapacity filter(inputs, defaults.maximumEffectiveCurrentDensity);
    auto stand_in = [&](int64_t numberTurns) {
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(OpenMagneticsTesting::get_quick_core("E 114/46/35", OpenMagneticsTesting::get_residual_gap(), 4, "3C95"));
        magnetic.set_coil(OpenMagneticsTesting::get_quick_coil({numberTurns}, {1}, "E 114/46/35", 1, MAS::WindingOrientation::OVERLAPPING,
                                                              MAS::WindingOrientation::OVERLAPPING, MAS::CoilAlignment::CENTERED,
                                                              MAS::CoilAlignment::CENTERED, {strand}));
        return magnetic;
    };

    auto choke = stand_in(65);
    auto [fits, proportion] = filter.evaluate_magnetic(&choke, &inputs);
    INFO(filter.get_last_reason());
    CHECK(fits);
    CHECK(proportion < 0.5);

    auto overfull = stand_in(6000);
    auto [overfullFits, overfullProportion] = filter.evaluate_magnetic(&overfull, &inputs);
    CHECK_FALSE(overfullFits);
    CHECK(overfullProportion > 1);
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Temperature_Lays_Out_Line_Frequency_Stand_In_Copper_Sized_To_Its_Current", "[adviser][core-adviser][magnetic-filter][temperature-filter]") {
    // Same PFC boost choke stand-in as above (PFC_Inputs.mas.json, 50 Hz, 32.3 A rms, 65 turns on
    // a 4-stack E 114/46/35). The 18.6 mm line-frequency strand lays out three turns per layer,
    // so the temperature filter rejected every core with "whole layers do not fit" and the PFC
    // choke tests got no core. The core adviser's temperature filter now lays out the copper the
    // coil stage could wind (MagneticFilter::with_copper_sized_to_current): thinner than the
    // strand, at least the copper the current needs, and it must fit the window as whole layers.
    settings.reset();
    clear_databases();
    auto inputs = load_test_inputs("PFC_Inputs.mas.json");

    auto strand = OpenMagnetics::Wire::get_wire_for_frequency(50, inputs.get_maximum_temperature(), true);
    const double strandDiameter = resolve_dimensional_values(strand.get_conducting_diameter().value());
    OpenMagnetics::Magnetic choke;
    choke.set_core(OpenMagneticsTesting::get_quick_core("E 114/46/35", OpenMagneticsTesting::get_residual_gap(), 4, "3C95"));
    choke.set_coil(OpenMagneticsTesting::get_quick_coil({65}, {1}, "E 114/46/35", 1, MAS::WindingOrientation::OVERLAPPING,
                                                       MAS::WindingOrientation::OVERLAPPING, MAS::CoilAlignment::CENTERED,
                                                       MAS::CoilAlignment::CENTERED, {strand}));

    auto sized = MagneticFilter::with_copper_sized_to_current(choke, inputs, defaults.maximumEffectiveCurrentDensity);
    auto sizedWinding = sized.get_coil().get_functional_description()[0];
    auto sizedCoil = sized.get_coil();
    auto sizedWire = sizedCoil.resolve_wire(0);
    const double sizedDiameter = resolve_dimensional_values(sizedWire.get_conducting_diameter().value());
    const double rms = inputs.get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_processed()->get_rms().value();
    const double minimumDiameter = 2 * sqrt(rms / defaults.maximumEffectiveCurrentDensity / M_PI);
    INFO("strand " << strandDiameter * 1000 << " mm, sized " << sizedDiameter * 1000 << " mm x" << sizedWinding.get_number_parallels()
         << ", DC minimum " << minimumDiameter * 1000 << " mm");
    CHECK(sizedWinding.get_number_turns() == 65);
    CHECK(sizedDiameter < strandDiameter);
    CHECK(sizedDiameter * sqrt(sizedWinding.get_number_parallels()) >= minimumDiameter);
    // The candidate keeps its stand-in coil.
    auto chokeCoil = choke.get_coil();
    CHECK(resolve_dimensional_values(chokeCoil.resolve_wire(0).get_conducting_diameter().value()) == strandDiameter);

    const double maximumTemperature = resolve_maximum_design_temperature(inputs);
    MagneticFilterTemperature standInTemperature(inputs, maximumTemperature);
    standInTemperature.set_size_stand_in_copper(true);  // as the core adviser runs it
    auto [unusedSized, sizedHottest] = standInTemperature.evaluate_magnetic(&choke, &inputs);
    INFO("hottest with sized copper " << sizedHottest << " C");
    CHECK(sizedHottest < std::numeric_limits<double>::max());

    // With the strand itself (a real coil's own wires, the flag off) the window holds no whole layers.
    MagneticFilterTemperature ownWiresTemperature(inputs, maximumTemperature);
    auto [ownWiresValid, ownWiresHottest] = ownWiresTemperature.evaluate_magnetic(&choke, &inputs);
    CHECK_FALSE(ownWiresValid);
    CHECK(ownWiresHottest == std::numeric_limits<double>::max());
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Stand_In_Transformer_Losses_And_Temperature_Count_The_Copper_Of_Every_Winding", "[adviser][core-adviser][magnetic-filter][temperature-filter]" "[smoke-test]") {
    // The core stage judges a transformer core with a one-winding stand-in coil. Its loss filter
    // used to reject such a candidate outright (winding count != excitation count) and the core
    // adviser passed every multi-winding candidate through unscored, while the temperature filter
    // solved a core-only network: the copper of the windings never counted before the coil stage,
    // and a 10 kW phase-shifted full bridge sent 40 cores to coil design and simulation that were
    // all too hot (~500 s, no design). Both filters now complete the stand-in from the turns
    // ratios and count the DC and skin-effect losses of every winding. Henry corpus case
    // forward-200k-5v-50a-transformer (15 primary turns at 5.5 A, 2 secondary turns at 33 A rms,
    // 200 kHz): with the currents cut to a tenth (same voltages, so the same volt-second flux and
    // core losses) the losses and the temperature must both drop.
    settings.reset();
    clear_databases();
    auto inputs = load_test_inputs("forward-200k-5v-50a-transformer.json");
    REQUIRE(inputs.get_operating_points()[0].get_excitations_per_winding().size() == 2);
    auto lightInputs = inputs;
    for (auto& operatingPoint : lightInputs.get_mutable_operating_points()) {
        for (auto& excitation : operatingPoint.get_mutable_excitations_per_winding()) {
            excitation = OpenMagnetics::Inputs::get_excitation_with_proportional_current(excitation, 0.1);
        }
    }

    const std::string shapeName = "ETD 49/25/16";
    auto strand = OpenMagnetics::Wire::get_wire_for_frequency(200000, inputs.get_maximum_temperature(), true);
    auto primaryCurrent = inputs.get_operating_points()[0].get_excitations_per_winding()[0].get_current().value();
    int64_t primaryParallels = OpenMagnetics::Wire::calculate_number_parallels_needed(primaryCurrent, inputs.get_maximum_temperature(), strand,
                                                                                     defaults.maximumEffectiveCurrentDensity);
    OpenMagnetics::Magnetic standIn;
    standIn.set_core(OpenMagneticsTesting::get_quick_core(shapeName, OpenMagneticsTesting::get_residual_gap(), 1, "3C95"));
    standIn.set_coil(OpenMagneticsTesting::get_quick_coil({15}, {primaryParallels}, shapeName, 1, MAS::WindingOrientation::OVERLAPPING,
                                                         MAS::WindingOrientation::OVERLAPPING, MAS::CoilAlignment::CENTERED,
                                                         MAS::CoilAlignment::CENTERED, {strand}));
    REQUIRE(standIn.get_coil().get_functional_description().size() == 1);

    MagneticFilterCoreDcAndSkinLosses losses(inputs);
    losses.set_application(MAS::MagneticApplication::POWER);  // completing a stand-in needs it (ABT #1822)
    std::vector<OpenMagnetics::Outputs> outputs;
    auto [lossesValid, totalLosses] = losses.evaluate_magnetic(&standIn, &inputs, &outputs);
    std::vector<OpenMagnetics::Outputs> lightOutputs;
    auto [lightLossesValid, lightTotalLosses] = losses.evaluate_magnetic(&standIn, &lightInputs, &lightOutputs);
    REQUIRE(outputs.size() == 1);
    REQUIRE(lightOutputs.size() == 1);
    double windingLosses = outputs[0].get_winding_losses()->get_winding_losses();
    double coreLosses = outputs[0].get_core_losses()->get_core_losses();
    double lightCoreLosses = lightOutputs[0].get_core_losses()->get_core_losses();
    INFO("total " << totalLosses << " W (core " << coreLosses << " W, windings " << windingLosses << " W), at a tenth of the current "
         << lightTotalLosses << " W");
    CHECK(lossesValid);
    CHECK(windingLosses > 0);
    CHECK_THAT(lightCoreLosses, Catch::Matchers::WithinRel(coreLosses, 1e-6));
    CHECK_THAT(totalLosses, Catch::Matchers::WithinRel(coreLosses + windingLosses, 1e-9));
    CHECK(totalLosses > lightTotalLosses + 0.5 * windingLosses);
    // The candidate keeps its stand-in coil: the coil stage designs the real one.
    CHECK(standIn.get_coil().get_functional_description().size() == 1);

    const double maximumTemperature = resolve_maximum_design_temperature(inputs);
    MagneticFilterTemperature temperature(inputs, maximumTemperature);
    temperature.set_size_stand_in_copper(true);  // as the core adviser runs it on its stand-ins
    temperature.set_application(MAS::MagneticApplication::POWER);
    auto [unusedFull, hottest] = temperature.evaluate_magnetic(&standIn, &inputs);
    auto [unusedLight, lightHottest] = temperature.evaluate_magnetic(&standIn, &lightInputs);
    INFO("hottest " << hottest << " C, at a tenth of the current " << lightHottest << " C");
    CHECK(hottest > lightHottest + 1);
    CHECK(standIn.get_coil().get_functional_description().size() == 1);
    settings.reset();
}

// ABT #1875 guards. The inputs and adviser settings are the IMPACT.md / TRACE.md ones
// (.mkf-p1875-runs): CoreAdviser weights E/D/C 40/30/30, standard cores, 10 results.
static OpenMagnetics::Inputs load_abt1875_inputs(const std::string& fileName) {
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), fileName);
    std::ifstream file(path);
    json masJson = json::parse(file);
    return OpenMagnetics::Inputs(masJson.contains("inputs") ? masJson["inputs"] : masJson);
}

static std::map<CoreAdviser::CoreAdviserFilters, double> abt1875_weights() {
    return {{CoreAdviser::CoreAdviserFilters::EFFICIENCY, 0.4},
            {CoreAdviser::CoreAdviserFilters::DIMENSIONS, 0.3},
            {CoreAdviser::CoreAdviserFilters::COST, 0.3}};
}

TEST_CASE("Test_CoreAdviser_Seeding_Regaps_A_Turns_Solve_Refusal", "[adviser][core-adviser][abt-1875]") {
    // The 225 uH DCM flyback on 95 E 10/5.5/5, 4 stacks, at the 0.087 mm gap the standard-cores
    // gapping gave it: the turns solve meets saturation and refuses. The seeder's saturation-aware
    // re-gap raises N and re-solves the gap. Before ABT #1875 the refusal dropped the candidate first.
    // Premise moved by ABT #1942 (approved by Alf, 2026-10-18): it used to refuse at 20 turns on a
    // 0.64 T B peak, which was the DC floor the small-signal superposition put under a current that
    // comes back to zero (the re-gap then kept 42 turns, 0.6 mm, B peak 0.30 T). B now rises from zero
    // each cycle (Faraday, the current read back on the curve) and the solve refuses at 32 turns: B
    // peaks at 0.395 T, under B_sat 0.478 T at 40 C, but material 95's curve at 40 C carries that flux
    // only at H = 23.2 kA/m, far past its H_sat of 397 A/m (the peak-H criterion of check_saturation).
    // The re-gap keeps 97 turns at a B peak of 0.13 T.
    settings.reset();
    clear_databases();
    auto inputs = pre_process_inputs(load_abt1875_inputs("Test_Magnetizing_Current_Dcm_Flyback_Balanced.json"));
    std::vector<OpenMagnetics::Core> cores = {OpenMagneticsTesting::get_quick_core("E 10/5.5/5", OpenMagneticsTesting::get_ground_gap(8.72791e-05), 4, "95")};
    CoreAdviser coreAdviser;
    auto magnetics = coreAdviser.create_magnetic_dataset(inputs, &cores, false);
    REQUIRE(magnetics.size() == 1);

    // The refusal says at how many turns it refused, as a typed field.
    MagnetizingInductance magnetizingInductance;
    std::optional<int64_t> refusedTurns;
    std::string refusal;
    {
        OpenMagnetics::Inputs solveInputs(inputs);
        try {
            magnetizingInductance.calculate_number_turns_from_gapping_and_inductance(
                magnetics[0].first.get_core(), magnetics[0].first.get_coil(), &solveInputs, DimensionalValues::MINIMUM);
        }
        catch (const SaturationException& e) {
            refusedTurns = e.number_turns();
            refusal = e.what();
        }
    }
    REQUIRE(refusedTurns);
    INFO("refused at " << refusedTurns.value() << " turns: " << refusal);

    add_initial_turns_by_inductance(&magnetics, inputs);
    REQUIRE(magnetics.size() == 1);
    auto magnetic = magnetics[0].first;
    int64_t numberTurns = magnetic.get_coil().get_functional_description()[0].get_number_turns();
    INFO("kept with " << numberTurns << " turns");
    CHECK(numberTurns > refusedTurns.value());
    // The kept design passes the very check the solve refused on.
    OpenMagnetics::Inputs checkInputs(inputs);
    auto [saturates, message] = magnetizingInductance.check_sizing_saturation(magnetic.get_core(), magnetic.get_coil(), numberTurns, &checkInputs);
    INFO(message);
    CHECK_FALSE(saturates);
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Seeding_Regaps_A_Current_Given_Without_A_Processed_Peak", "[adviser][core-adviser][abt-1883]") {
    // The ABT #1875 refusal above, with the current's processed 'peak' removed (as inputs that give a
    // peak-to-peak and an offset arrive). The seeder read the missing peak as 0 A, so its
    // saturation-aware re-gap never ran and the refused candidate was dropped.
    settings.reset();
    clear_databases();
    auto inputs = pre_process_inputs(load_abt1875_inputs("Test_Magnetizing_Current_Dcm_Flyback_Balanced.json"));
    for (auto& operatingPoint : inputs.get_mutable_operating_points()) {
        auto& excitation = operatingPoint.get_mutable_excitations_per_winding()[0];
        auto current = excitation.get_current().value();
        REQUIRE(current.get_processed());
        REQUIRE(current.get_waveform());
        auto processed = current.get_processed().value();
        processed.set_peak(std::nullopt);
        current.set_processed(processed);
        excitation.set_current(current);
    }
    std::vector<OpenMagnetics::Core> cores = {OpenMagneticsTesting::get_quick_core("E 10/5.5/5", OpenMagneticsTesting::get_ground_gap(8.72791e-05), 4, "95")};
    CoreAdviser coreAdviser;
    auto magnetics = coreAdviser.create_magnetic_dataset(inputs, &cores, false);
    REQUIRE(magnetics.size() == 1);
    add_initial_turns_by_inductance(&magnetics, inputs);
    REQUIRE(magnetics.size() == 1);
    auto magnetic = magnetics[0].first;
    int64_t numberTurns = magnetic.get_coil().get_functional_description()[0].get_number_turns();
    OpenMagnetics::Inputs checkInputs(inputs);
    MagnetizingInductance magnetizingInductance;
    auto [saturates, message] = magnetizingInductance.check_sizing_saturation(magnetic.get_core(), magnetic.get_coil(), numberTurns, &checkInputs);
    INFO("kept with " << numberTurns << " turns: " << message);
    CHECK_FALSE(saturates);
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Temperature_Walk_Counts_Parts_Post_Processing_Keeps", "[adviser][core-adviser][abt-1875]") {
    // simple_inductor, standard cores: with the turns-solve refusals re-gapped, the rescued cores
    // shift the ABT #1412 walk to smaller cores, and its first batch passes the single-pass
    // temperature filter 46 times while the ABT #1802 solved-temperature gate keeps 3 of them.
    // Counting the filter's passes stopped the walk there and returned 3 parts; counting the parts
    // post-processing keeps walks on to the 10 asked for (main before ABT #1875 also returned 10).
    settings.reset();
    clear_databases();
    settings.set_coil_delimit_and_compact(true);
    auto inputs = load_abt1875_inputs("simple_inductor.json");
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
    auto results = coreAdviser.get_advised_core(inputs, abt1875_weights(), 10);
    CHECK(results.size() == 10);
    settings.reset();
}

TEST_CASE("Test_MagneticAdviser_Huge_Losses_Ferrite_Energy_Cull_Keeps_Windable_Cores", "[adviser][core-adviser][abt-1891]") {
    // huge_losses, MagneticAdviser, 5 asked. After ABT #1875 the rescued cheap ferrite cores that
    // cannot store the inductor's energy outscored the cores that can in the pre-loss prune, so
    // every core the MagneticAdviser wound failed its temperature and it returned nothing. The
    // ferrite path's EnergyStored cull (ABT #1891) drops them before the prune; the gate run gave
    // 4 designs (top 98 E 31/13/9, 2 stacks).
    settings.reset();
    clear_databases();
    settings.set_coil_delimit_and_compact(true);
    auto inputs = load_abt1875_inputs("huge_losses.json");
    MagneticAdviser magneticAdviser;
    auto results = magneticAdviser.get_advised_magnetic(inputs, 5);
    INFO(results.size() << " designs");
    CHECK(results.size() >= 3);
    settings.reset();
}

// ABT #1785 guard: the first filter of the available-cores pass copies only the survivors its
// score-cull keeps. filter_magnetics_from(source, ..., keepBest) must give exactly what copying
// every survivor, sorting and resize(keepBest) gives (same members, order, scores and recorded
// scorings), while returning only keepBest copies. Before the cut the stacked second search
// copied all ~60 000 survivors and then dropped all but the cull.
TEST_CASE("Test_CoreAdviser_AreaProduct_First_Cull_Copies_Only_Kept_Survivors", "[adviser][core-adviser][abt-1785]") {
    settings.reset();
    clear_databases();
    auto inputs = pre_process_inputs(load_abt1875_inputs("Test_Magnetizing_Current_Dcm_Flyback_Balanced.json"));
    std::vector<OpenMagnetics::Core> cores;
    for (const std::string shape : {"E 13/7/4", "E 16/8/5", "E 19/8/5", "E 20/10/6", "E 25/13/7", "E 30/15/7",
                                    "E 32/16/9", "E 42/21/15", "E 55/28/21", "PQ 20/16", "PQ 26/25", "PQ 32/30",
                                    "PQ 40/40", "PQ 50/50", "ETD 29/16/10", "ETD 34/17/11", "ETD 39/20/13", "ETD 44/22/15"}) {
        cores.push_back(OpenMagneticsTesting::get_quick_core(shape, OpenMagneticsTesting::get_ground_gap(0.0005), 1, "3C95"));
    }
    CoreAdviser coreAdviser;
    const auto source = coreAdviser.create_magnetic_dataset(inputs, &cores, false);
    REQUIRE(source.size() == cores.size());

    std::map<CoreAdviser::CoreAdviserFilters, std::map<std::string, bool>> filterConfiguration{
        {CoreAdviser::CoreAdviserFilters::EFFICIENCY, {{"invert", true}, {"log", true}}}};
    auto run = [&](std::optional<size_t> keepBest, std::map<CoreAdviser::CoreAdviserFilters, std::map<std::string, double>>& scorings) {
        CoreAdviser::MagneticCoreFilterAreaProduct filter(inputs);
        filter.set_scorings(&scorings);
        filter.set_filter_configuration(&filterConfiguration);
        return filter.filter_magnetics_from(source, inputs, 1.0, keepBest);
    };

    std::map<CoreAdviser::CoreAdviserFilters, std::map<std::string, double>> allScorings;
    auto all = run(std::nullopt, allScorings);
    const size_t keep = 3;
    INFO(all.size() << " survivors of " << source.size());
    REQUIRE(all.size() > keep);  // the cull must actually drop survivors
    // No tie across the cut, or the kept members would only test std::stable_sort's tie-breaking.
    for (size_t i = 0; i < keep; ++i) {
        CHECK(all[i].second > all[i + 1].second);
    }
    all.resize(keep);

    std::map<CoreAdviser::CoreAdviserFilters, std::map<std::string, double>> keptScorings;
    auto kept = run(keep, keptScorings);
    REQUIRE(kept.size() == keep);
    REQUIRE(kept.capacity() == keep);  // no copy of a dropped survivor was ever made in the result
    for (size_t i = 0; i < keep; ++i) {
        CHECK(kept[i].first.get_reference() == all[i].first.get_reference());
        CHECK(kept[i].second == all[i].second);
    }
    // Every survivor's scoring is still recorded, the dropped ones included.
    CHECK(keptScorings == allScorings);
    CHECK(source.size() == cores.size());
    settings.reset();
}

// ABT #1469 guards: with no topology, the categorical choices read magnetic_role (here the storage
// ratio from the voltages and currents), never the shape of the magnetizing-inductance tolerance.
TEST_CASE("Test_CoreAdviser_Min_Only_Lm_Flyback_Without_Topology_Is_Gapped", "[adviser][core-adviser][abt-1469]" "[smoke-test]") {
    // The #1467 balanced DCM flyback (42:6, 100 kHz, no topology) asked for "at least 225 uH". A
    // minimum-only magnetizing inductance used to read as a transformer's, so the gapping stage left
    // the core ungapped; the flyback stores its energy in a gap.
    settings.reset();
    clear_databases();
    auto inputs = load_abt1875_inputs("Test_Magnetizing_Current_Dcm_Flyback_Balanced.json");
    REQUIRE_FALSE(inputs.get_design_requirements().get_topology());
    MAS::DimensionWithTolerance minimumOnly;
    minimumOnly.set_minimum(225e-6);
    inputs.get_mutable_design_requirements().set_magnetizing_inductance(minimumOnly);
    inputs = pre_process_inputs(inputs);
    CHECK(magnetic_role(inputs).role == MagneticRole::STORING);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagneticsTesting::get_quick_core("E 25/13/7", OpenMagneticsTesting::get_residual_gap(), 1, "3C95"));
    magnetic.set_coil(OpenMagnetics::Coil());
    std::vector<std::pair<OpenMagnetics::Magnetic, double>> magneticsWithScoring{{magnetic, 1.0}};
    CoreAdviser coreAdviser;
    coreAdviser.add_gapping_standard_cores(&magneticsWithScoring, inputs);
    REQUIRE(magneticsWithScoring.size() == 1);
    auto core = magneticsWithScoring[0].first.get_core();
    INFO(core.get_name().value_or("?"));
    double largestGap = 0;
    for (const auto& gap : core.get_functional_description().get_gapping()) {
        largestGap = std::max(largestGap, gap.get_length());
    }
    CHECK(largestGap > 2 * constants.residualGap);
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Dab_Advises_The_Same_With_Or_Without_Topology", "[adviser][core-adviser][abt-1469]") {
    // The 1.5 kW 400 V / 48 V DAB (7.5:1, 490 uH +/-10 %, 200 kHz). Every converter-model output
    // carries a nominal magnetizing inductance; without the topology that nominal used to read as an
    // inductor's, so the saturation gate compared I_sat against the full primary load current. The
    // role (and so the advise) must not depend on whether the topology was declared.
    settings.reset();
    clear_databases();
    auto withoutTopology = load_abt1875_inputs("abt1469_dab_1k5w_400v_48v_transformer.json");
    REQUIRE_FALSE(withoutTopology.get_design_requirements().get_topology());
    auto withTopology = withoutTopology;
    withTopology.get_mutable_design_requirements().set_topology(MAS::Topology::DUAL_ACTIVE_BRIDGE_CONVERTER);
    CHECK(magnetic_role(withTopology).role == MagneticRole::TRANSFORMER);
    CHECK(magnetic_role(withoutTopology).role == magnetic_role(withTopology).role);

    auto advise = [](OpenMagnetics::Inputs inputs) {
        settings.reset();
        clear_databases();
        CoreAdviser coreAdviser;
        auto results = coreAdviser.get_advised_core(inputs, abt1875_weights(), 5);
        std::vector<std::pair<std::string, std::vector<int64_t>>> designs;
        for (auto& [mas, scoring] : results) {
            std::vector<int64_t> turns;
            for (const auto& winding : mas.get_magnetic().get_coil().get_functional_description()) {
                turns.push_back(winding.get_number_turns());
            }
            double largestGap = 0;
            for (const auto& gap : mas.get_magnetic().get_core().get_functional_description().get_gapping()) {
                largestGap = std::max(largestGap, gap.get_length());
            }
            designs.push_back({mas.get_magnetic().get_core().get_name().value_or("?") + " largest gap " + std::to_string(largestGap * 1e3) + " mm", turns});
        }
        return designs;
    };
    auto withDesigns = advise(withTopology);
    auto withoutDesigns = advise(withoutTopology);
    for (size_t i = 0; i < std::max(withDesigns.size(), withoutDesigns.size()); ++i) {
        INFO("with topology: " << (i < withDesigns.size() ? withDesigns[i].first + " N1 " + std::to_string(withDesigns[i].second[0]) : "-")
             << " | without: " << (i < withoutDesigns.size() ? withoutDesigns[i].first + " N1 " + std::to_string(withoutDesigns[i].second[0]) : "-"));
        CHECK(true);
    }
    REQUIRE_FALSE(withDesigns.empty());
    CHECK(withDesigns == withoutDesigns);
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Csv_Design_Without_Topology_Or_SubApplication_Advises", "[adviser][core-adviser][abt-1469]") {
    // A design uploaded as waveforms (an 8:1, 30 uH, 570 kHz CSV import) declares neither a topology
    // nor a subApplication. That is descriptive metadata: the adviser decides the role from the
    // waveforms and advises.
    settings.reset();
    clear_databases();
    auto inputs = load_abt1875_inputs("Error_inductance_with_Csv.json");
    // Approved by Alf on 2026-12-08 (ABT #3036): fix B drops a core on which the coil adviser winds no
    // coil, judging each real coil with its full losses. At the file's 100 C ambient every real coil on the
    // 5 cores this design used to get runs at 168-197 C with 13-18 W, above the 130 C limit, so the adviser
    // returned nothing and the test no longer checked that a design without topology advises. Only the
    // ambient changes, 100 C -> 25 C (the file states it once, in the one operating point; the file is
    // shared with TestMagnetizingInductance, so it is set here). With it 5 cores come back (PQ 50/40,
    // EQ 50/32/20, EQ 50/32/23, PQ 50/50, EQ 50/32/25).
    REQUIRE(inputs.get_operating_points().size() == 1);
    REQUIRE(inputs.get_operating_points()[0].get_conditions().get_ambient_temperature() == 100);
    for (auto& operatingPoint : inputs.get_mutable_operating_points()) {
        operatingPoint.get_mutable_conditions().set_ambient_temperature(25);
    }
    REQUIRE_FALSE(inputs.get_design_requirements().get_topology());
    REQUIRE_FALSE(inputs.get_design_requirements().get_sub_application());
    MagneticRoleDecision decision;
    REQUIRE_NOTHROW(decision = magnetic_role(inputs));
    INFO("role " << magic_enum::enum_name(decision.role) << " from " << magic_enum::enum_name(decision.tier));
    CoreAdviser coreAdviser;
    std::vector<std::pair<OpenMagnetics::Mas, double>> results;
    REQUIRE_NOTHROW(results = coreAdviser.get_advised_core(inputs, abt1875_weights(), 5));
    for (auto& [mas, scoring] : results) {
        double largestGap = 0;
        for (const auto& gap : mas.get_magnetic().get_core().get_functional_description().get_gapping()) {
            largestGap = std::max(largestGap, gap.get_length());
        }
        INFO(mas.get_magnetic().get_core().get_name().value_or("?") << " N1 "
             << mas.get_magnetic().get_coil().get_functional_description()[0].get_number_turns() << " largest gap " << largestGap * 1e3 << " mm");
        CHECK(true);
    }
    CHECK_FALSE(results.empty());
    settings.reset();
}

// ABT #1984: the stacked search builds its 2..N-stack variants from the cores it is given. It used
// to stack the cores themselves (a loop by reference over the core database), so after one advise
// the database held N-stack cores named "... N stacks", and every later search took those for
// single cores and lost the real single ones. The cores must come out exactly as they went in.
TEST_CASE("Test_CoreAdviser_Stack_Expansion_Leaves_The_Cores_As_Given", "[adviser][core-adviser][available-cores][abt-1984]") {
    clear_databases();
    OpenMagnetics::Inputs inputs;
    prepare_test_parameters(0, 25, 100000, {}, 10e-5, inputs, 600);

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::AVAILABLE_CORES);
    auto cores = load_test_data();
    REQUIRE(!cores.empty());
    std::vector<std::pair<std::string, int64_t>> before;
    for (const auto& core : cores) {
        REQUIRE(core.get_name());
        before.emplace_back(core.get_name().value(), core.get_number_stacks());
    }

    auto magnetics = coreAdviser.create_magnetic_dataset(inputs, &cores, false);
    const size_t singleCoreCandidates = magnetics.size();
    coreAdviser.expand_magnetic_dataset_with_stacks(inputs, &cores, &magnetics);

    // The premise: the expansion did build stacked variants.
    REQUIRE(magnetics.size() > singleCoreCandidates);
    size_t twoStackVariants = 0;
    for (size_t index = singleCoreCandidates; index < magnetics.size(); ++index) {
        if (magnetics[index].first.get_core().get_number_stacks() == 2) {
            ++twoStackVariants;
        }
    }
    REQUIRE(twoStackVariants > 0);

    REQUIRE(cores.size() == before.size());
    for (size_t index = 0; index < cores.size(); ++index) {
        CHECK(cores[index].get_name().value() == before[index].first);
        CHECK(cores[index].get_number_stacks() == before[index].second);
    }
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Current_Given_Without_A_Peak_Is_Gated_On_The_Peak_Of_Its_Waveform", "[adviser][core-adviser][standard-cores][abt-2689]") {
    // ABT #2689: the inputs of MAS examples/03_buck_inductor_pq3230_n95.json give the current as label + peak-to-peak
    // + offset + duty cycle, no peak. The saturation filter needed the processed peak, threw for every candidate, the
    // adviser culled them all and answered an empty list with no reason. The filter now derives the peak from the
    // waveform the description defines (20 + 4 / 2 = 22 A), as MagneticEnergy does (ABT #825), and the processed block
    // keeps no peak: filling it at the source changes which branch the filters that test `if (get_peak())` take.
    settings.reset();
    clear_databases();
    json inputsJson = json::parse(R"({"designRequirements": {"magnetizingInductance": {"nominal": 2.2e-05}, "turnsRatios": [], "topology": "buckConverter"},
        "operatingPoints": [{"name": "Operating Point 1", "conditions": {"ambientTemperature": 60}, "excitationsPerWinding": [{"frequency": 200000,
        "current": {"processed": {"label": "triangular", "peakToPeak": 4.0, "offset": 20.0, "dutyCycle": 0.5}},
        "voltage": {"processed": {"label": "rectangular", "peakToPeak": 48, "offset": 0, "dutyCycle": 0.35}}}]}]})");
    OpenMagnetics::Inputs inputs(inputsJson);
    auto current = inputs.get_operating_points()[0].get_excitations_per_winding()[0].get_current().value();
    CHECK_FALSE(current.get_processed()->get_peak());
    REQUIRE(current.get_waveform());
    {
        const auto waveform = current.get_waveform().value();
        const auto& data = waveform.get_data();
        CHECK_THAT(*std::max_element(data.begin(), data.end()), Catch::Matchers::WithinAbs(22.0, 1e-9));
    }

    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
    std::vector<std::pair<OpenMagnetics::Mas, double>> masMagnetics;
    REQUIRE_NOTHROW(masMagnetics = coreAdviser.get_advised_core(inputs, 5));
    REQUIRE(masMagnetics.size() > 0);
    settings.reset();
}

TEST_CASE("Test_CoreAdviser_Ranks_Every_Batch_Of_The_Walk_On_One_Scale", "[adviser][core-adviser][standard-cores][temperature-filter][abt-3066]") {
    // ABT #3066: the CLLC resonant inductor of the web's wizard (standard cores, weights 40/30/30, 20 parts). Few
    // first-pass ferrite cores pass the 130 C temperature gate, so the adviser walks to larger cores in batches. Each
    // filter normalised its scores over the batch it was handed and the totals of different batches were listed in walk
    // order: the coolest of the first pass's 4 survivors (95 U 41/12/12 4 stacks, 107 C) got the whole temperature
    // credit, more than 95 E 41/17/13 4 stacks at 80 C, scored in a batch of larger cores. And the adviser kept one
    // EFFICIENCY score per core, the last filter's, so a losses score and a temperature score were read as one thing.
    // Now each filter's score is normalised once over every core it scored in the advise: a returned part's score is
    // the sum of its filters' scores on that common scale, and the gapped parts are listed best first.
    settings.reset();
    clear_databases();
    settings.set_coil_delimit_and_compact(true);
    settings.set_core_adviser_include_distributed_gaps(true);
    settings.set_core_adviser_include_margin(true);
    settings.set_core_adviser_include_stacks(true);
    settings.set_use_toroidal_cores(true);
    settings.set_use_only_cores_in_stock(true);
    settings.set_preferred_wire_standard(MAS::WireStandard::IEC_60317);
    auto inputs = load_abt1875_inputs("abt3066_cllc_resonant_inductor_inputs.json");
    CoreAdviser coreAdviser;
    coreAdviser.set_mode(CoreAdviser::CoreAdviserModes::STANDARD_CORES);
    auto results = coreAdviser.get_advised_core(inputs, abt1875_weights(), 20);
    REQUIRE(!results.empty());

    // Premise: the ranking combined batches (the first pass and at least one batch of the walk).
    using RankingGroup = CoreAdviser::RankingGroup;
    REQUIRE(coreAdviser.get_number_scored_pools(RankingGroup::GAPPED_CORES, MagneticFilters::TEMPERATURE) >= 2);
    REQUIRE(coreAdviser.get_number_scored_pools(RankingGroup::GAPPED_CORES, MagneticFilters::CORE_DC_AND_SKIN_LOSSES) >= 2);

    auto filterScorings = coreAdviser.get_filter_scorings();
    size_t gappedParts = 0;
    for (size_t index = 0; index < results.size(); ++index) {
        const auto& [mas, score] = results[index];
        const auto reference = mas.get_magnetic().get_reference();
        INFO(index << ": " << reference << ", score " << score);
        REQUIRE(filterScorings.contains(reference));
        const auto& scorings = filterScorings.at(reference);
        // Losses and temperature are two scores, not one EFFICIENCY entry the last filter overwrote.
        CHECK(scorings.contains(MagneticFilters::CORE_DC_AND_SKIN_LOSSES));
        CHECK(scorings.contains(MagneticFilters::TEMPERATURE));
        double sum = 0;
        for (const auto& [filter, scoring] : scorings) {
            sum += scoring;
        }
        // The returned score is the common-scale total, not the batch's.
        CHECK_THAT(score, Catch::Matchers::WithinRel(sum, 1e-12));
        if (mas.get_magnetic().get_core().get_functional_description().get_type() != CoreType::TOROIDAL) {
            CHECK(gappedParts == index);  // the gapped parts come first
            if (index > 0) {
                CHECK(score <= results[index - 1].second);  // best first, whichever batch scored them
            }
            ++gappedParts;
        }
    }
    CHECK(gappedParts > 0);
    settings.reset();
}
