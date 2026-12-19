#include <source_location>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <fstream>
#include <sstream>
#include "support/Painter.h"
#include "processors/Sweeper.h"
#include "constructive_models/Bobbin.h"
#include "physical_models/Impedance.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/Reluctance.h"
#include "physical_models/ComplexPermeability.h"
#include "physical_models/InitialPermeability.h"
#include "physical_models/StrayCapacitance.h"
#include "support/Settings.h"
#include "TestingUtils.h"
#include "support/Utils.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

using namespace MAS;
using namespace OpenMagnetics;

namespace {

double maximumError = 0.25;
TEST_CASE("Test_Impedance_0", "[physical-model][impedance]") {

    std::vector<int64_t> numberTurns = {54, 54};
    std::vector<int64_t> numberParallels = {1, 1};
    std::string shapeName = "T 17/10.7/6.8";
    std::vector<OpenMagnetics::Wire> wires;
    auto wire = find_wire_by_name("Round 0.15 - Grade 1");
    wires.push_back(wire);
    wires.push_back(wire);

    WindingOrientation windingOrientation = WindingOrientation::CONTIGUOUS;
    WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
    CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
    CoilAlignment turnsAlignment = CoilAlignment::CENTERED;
    
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns,
                                                     numberParallels,
                                                     shapeName,
                                                     1,
                                                     windingOrientation,
                                                     layersOrientation,
                                                     turnsAlignment,
                                                     sectionsAlignment,
                                                     wires,
                                                     false);

    int64_t numberStacks = 1;
    std::string coreMaterial = "80";
    std::vector<CoreGap> gapping = {};
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, numberStacks, coreMaterial);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    // CHARACTERISATION, not a physics anchor (re-pinned 2026-10-02). The 1.4 MHz this test used to
    // check was measured on a part whose core coating is unknown, while the coating thickness sets
    // the turn-to-core gap that dominates this self-capacitance; so the measurement cannot
    // discriminate the capacitance physics. This core declares no coating, so it is wound on bare
    // ferrite (an undeclared coating is 0), which puts the turns closest to the core and gives the
    // lowest self-resonance. Value: MKF output with the screened turn-to-core elements and the
    // 2*eps0*lt*Y1 Albach pair element on that bare core.
    // The measured anchor for a toroidal CMC with a documented coating is
    // "Toroidal CMC common-mode resonance against its s4p measurement (WE 744824220)".
    double expectedSelfResonantFrequency = 0.72966e6;
    settings._debug = true;
    auto selfResonantFrequency = OpenMagnetics::Impedance().calculate_self_resonant_frequency(magnetic);
    REQUIRE_THAT(selfResonantFrequency, Catch::Matchers::WithinRel(expectedSelfResonantFrequency, 0.02));
    settings._debug = false;

    {
        // Material 80's complex permeability is tabulated from 10 kHz, so the 1 kHz start of this
        // sweep has no data: sweep the part of 1 kHz..4 MHz the material covers.
        auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(coreMaterial);
        double startFrequency = std::max(1000.0, minimumMaterialFrequency);
        double stopFrequency = std::min(4000000.0, maximumMaterialFrequency);
        REQUIRE(startFrequency < stopFrequency);
        auto impedanceSweep = Sweeper().sweep_impedance_over_frequency(magnetic, startFrequency, stopFrequency, 1000);

        auto outputFilePath = std::filesystem::path {std::source_location::current().file_name()}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;

        outFile.append("Test_Impedance_0.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        #ifdef ENABLE_MATPLOTPP
        painter.paint_curve(impedanceSweep, true);
        #else
        #endif

        #ifdef ENABLE_MATPLOTPP
        painter.export_svg();
        REQUIRE(std::filesystem::exists(outFile));
        #else
        #endif


    }
    {
        auto outputFilePath = std::filesystem::path {std::source_location::current().file_name()}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        std::string filename = "Test_Impedance_0_magnetic.svg";
        outFile.append(filename);
        settings.set_painter_include_fringing(false);
        Painter painter(outFile);

        painter.paint_core(magnetic);
        // painter.paint_bobbin(magnetic);
        // painter.paint_coil_turns(magnetic);
        #ifdef ENABLE_MATPLOTPP
        painter.export_svg();
        #else
        #endif

    }
}

TEST_CASE("Test_Impedance_Many_Turns", "[physical-model][impedance]") {

    std::vector<int64_t> numberTurns = {110, 110};
    std::vector<int64_t> numberParallels = {1, 1};
    std::string shapeName = "T 12.5/7.5/5";
    std::vector<OpenMagnetics::Wire> wires;
    auto wire = find_wire_by_name("Round 0.15 - Grade 1");
    wires.push_back(wire);
    wires.push_back(wire);

    WindingOrientation windingOrientation = WindingOrientation::CONTIGUOUS;
    WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
    CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
    CoilAlignment turnsAlignment = CoilAlignment::CENTERED;
    
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns,
                                                     numberParallels,
                                                     shapeName,
                                                     1,
                                                     windingOrientation,
                                                     layersOrientation,
                                                     turnsAlignment,
                                                     sectionsAlignment,
                                                     wires,
                                                     false);

    int64_t numberStacks = 1;
    std::string coreMaterial = "A07";
    std::vector<CoreGap> gapping = {};
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, numberStacks, coreMaterial);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    std::map<double, double> expectedImpedances = {
        {2000, 558},
        {5000, 1350},
        {10000, 2690},
        {25000, 6900},
        {50000, 15900}
    };
    settings._debug = true;

    // A07's complex permeability is tabulated from 9935 Hz (its mu'' table begins there), so at 2 kHz
    // and 5 kHz it is estimated (ABT #1861); every point keeps the measured check.
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(coreMaterial);
    for (auto [frequency, expectedImpedance] : expectedImpedances) {
        if (frequency < minimumMaterialFrequency || frequency > maximumMaterialFrequency) {
            // ABT #1861 (Alf approved 2026-10-14): outside the tabulated range the complex
            // permeability is estimated, and says so; the measured check below holds there too.
            CHECK(ComplexPermeability().get_complex_permeability_with_source(find_core_material_by_name(coreMaterial), frequency).is_estimated());
        }
        auto impedance = OpenMagnetics::Impedance().calculate_impedance(magnetic, frequency);
        REQUIRE_THAT(expectedImpedance, Catch::Matchers::WithinAbs(abs(impedance), expectedImpedance * maximumError));
    }

    // {
    //     auto impedanceSweep = Sweeper().sweep_impedance_over_frequency(magnetic, 1000, 400000, 1000);

    //     auto outputFilePath = std::filesystem::path {std::source_location::current().file_name()}.parent_path().append("..").append("output");
    //     auto outFile = outputFilePath;

    //     outFile.append("Test_Impedance_Many_Turns.svg");
    //     std::filesystem::remove(outFile);
    //     Painter painter(outFile);
    //     painter.paint_curve(impedanceSweep, true);
    //     painter.export_svg();
    //     REQUIRE(std::filesystem::exists(outFile));

    // }
}

// Past its ferromagnetic resonance A07's mu' is negative (MAS: mu' extended to the top of its
// tabulated mu'' by Kramers-Kronig; about -132 at 10 MHz). The impedance takes the complex
// permeability as it is, signed, and the result is finite and passive. Flooring mu' at 1 (as
// get_complex_permeability used to) would turn the core arm's reactance from capacitive to
// inductive there.
TEST_CASE("Test_Impedance_Signed_Complex_Permeability_Above_Resonance", "[physical-model][impedance][complex-permeability-sign]") {
    settings.reset();
    double frequency = 1e7;
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(std::string("A07"));
    REQUIRE(frequency >= minimumMaterialFrequency);
    REQUIRE(frequency <= maximumMaterialFrequency);
    auto [realPart, imaginaryPart] = ComplexPermeability().get_complex_permeability(std::string("A07"), frequency);
    CHECK(realPart < 0);
    CHECK(imaginaryPart > 0);

    std::vector<int64_t> numberTurns = {110, 110};
    std::vector<int64_t> numberParallels = {1, 1};
    std::string shapeName = "T 12.5/7.5/5";
    auto wire = find_wire_by_name("Round 0.15 - Grade 1");
    std::vector<OpenMagnetics::Wire> wires = {wire, wire};
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, shapeName, 1,
                                                     WindingOrientation::CONTIGUOUS, WindingOrientation::OVERLAPPING,
                                                     CoilAlignment::CENTERED, CoilAlignment::CENTERED, wires, false);
    std::vector<CoreGap> gapping = {};
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, 1, "A07");
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    auto impedance = OpenMagnetics::Impedance().calculate_impedance(magnetic, frequency);
    CHECK(std::isfinite(impedance.real()));
    CHECK(std::isfinite(impedance.imag()));
    CHECK(impedance.real() > 0);
}

TEST_CASE("Test_Self_Resonant_Frequency_Many_Turns", "[physical-model][impedance][smoke-test]") {

    // The real part: WE-CMB 744821039, 110 + 110 turns of Round 0.15 - Grade 1 on an ACME A07
    // T 12.7/7.92/4.9 ring with a 0.6 mm epoxy coating, read from its stored MAS (the same file the
    // coated-anchor test below winds).
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cmc_we_coated_anchor/744821039.json");
    std::ifstream file(path);
    REQUIRE(file.good());
    OpenMagnetics::Magnetic magnetic(nlohmann::json::parse(file));
    magnetic = magnetic_autocomplete(magnetic);
    REQUIRE(magnetic.get_coil().get_turns_description());

    // The single-winding SRF with the other winding open is the common-mode resonance: unity coupling makes the open
    // winding mirror the driven one. Its capacitance is checked against a field solve of the layout MKF itself winds
    // (Alf, 2026-12-13, ABT #1738): 2D OMFEM fa0ecdf, planar electrostatics of the ring's section, every turn on the
    // winding's voltage ramp, the core floating at the turns' mean potential; the bore and the outside solved apart,
    // over the straight part of the turns, and their mean over the radial part. OMFEM: 1338.7 pF/m in the bore and
    // 3912.4 pF/m outside, 54.9 pF in all, the same within 1 % on three meshes (run dir .mkf-triage-runs/srf1738,
    // omcap2.py). MKF reads 61.7 pF, 12 % high; the 15 % limit is Alf's (2026-12-13).
    // The measured peak (137.2 kHz, 30.2 pF) is not the reference here: the field solve of the stored layout does not
    // give it either. The measured-anchor test below compares this part and 16 others with their measurements.
    const double omfemCapacitance = 54.9e-12;
    auto selfResonantFrequency = OpenMagnetics::Impedance().calculate_self_resonant_frequency(magnetic);
    double magnetizingInductance = OpenMagnetics::MagnetizingInductance("ZHANG").calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil(), nullptr).get_magnetizing_inductance().get_nominal().value();
    double capacitance = 1 / (std::pow(2 * std::numbers::pi * selfResonantFrequency, 2) * magnetizingInductance);
    INFO("SRF " << selfResonantFrequency << " Hz with " << magnetizingInductance << " H: " << capacitance << " F");
    CHECK_THAT(capacitance, Catch::Matchers::WithinRel(omfemCapacitance, 0.15));

}
TEST_CASE("Test_Self_Resonant_Frequency_Uses_Settings_Stray_Capacitance_Model", "[physical-model][impedance][abt-1221]") {
    // The self-resonance must use the stray-capacitance model selected in the settings, like the
    // magnetizing tank and the differential-mode parameters: with Massarini selected, the SRF must
    // be the one Massarini's capacitance gives, not Albach's (the constructor default).
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cmc_we_coated_anchor/744821039.json");
    std::ifstream file(path);
    REQUIRE(file.good());
    OpenMagnetics::Magnetic magnetic(nlohmann::json::parse(file));
    magnetic = magnetic_autocomplete(magnetic);
    REQUIRE(magnetic.get_coil().get_turns_description());

    auto& settings = Settings::GetInstance();
    settings.reset();
    settings.set_stray_capacitance_model(StrayCapacitanceModels::ALBACH);
    auto albachFrequency = OpenMagnetics::Impedance().calculate_self_resonant_frequency(magnetic);
    settings.set_stray_capacitance_model(StrayCapacitanceModels::MASSARINI);
    auto massariniFrequency = OpenMagnetics::Impedance().calculate_self_resonant_frequency(magnetic);
    settings.reset();

    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    auto windingName = coil.get_functional_description()[0].get_name();
    auto albachCapacitance = StrayCapacitance(StrayCapacitanceModels::ALBACH).calculate_capacitance(coil, core, std::nullopt, magnetic.get_core_electrical_reference()).get_capacitance_among_windings().value()[windingName][windingName];
    auto massariniCapacitance = StrayCapacitance(StrayCapacitanceModels::MASSARINI).calculate_capacitance(coil, core, std::nullopt, magnetic.get_core_electrical_reference()).get_capacitance_among_windings().value()[windingName][windingName];
    INFO("Albach C " << albachCapacitance << " F, SRF " << albachFrequency << " Hz; Massarini C " << massariniCapacitance << " F, SRF " << massariniFrequency << " Hz");
    // The two models disagree on this part, so the setting must move the SRF.
    REQUIRE(std::abs(albachCapacitance / massariniCapacitance - 1) > 0.01);
    CHECK(std::abs(albachFrequency / massariniFrequency - 1) > 0.001);
}
TEST_CASE("Test_Impedance_Few_Turns", "[physical-model][impedance]") {

    std::vector<int64_t> numberTurns = {18, 18};
    std::vector<int64_t> numberParallels = {1, 1};
    std::string shapeName = "T 12.5/7.5/5";
    std::vector<OpenMagnetics::Wire> wires;
    auto wire = find_wire_by_name("Round 0.425 - Grade 1");
    wires.push_back(wire);
    wires.push_back(wire);

    WindingOrientation windingOrientation = WindingOrientation::CONTIGUOUS;
    WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
    CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
    CoilAlignment turnsAlignment = CoilAlignment::CENTERED;
    
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns,
                                                     numberParallels,
                                                     shapeName,
                                                     1,
                                                     windingOrientation,
                                                     layersOrientation,
                                                     turnsAlignment,
                                                     sectionsAlignment,
                                                     wires,
                                                     false);

    int64_t numberStacks = 1;
    std::string coreMaterial = "A07";
    std::vector<CoreGap> gapping = {};
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, numberStacks, coreMaterial);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    std::map<double, double> expectedImpedances = {
        {2000, 12.7},
        {5000, 31.8},
        {10000, 62.6},
        {25000, 153},
        {50000, 305},
    };

    // A07's complex permeability is tabulated from 9935 Hz (its mu'' table begins there), so at 2 kHz
    // and 5 kHz it is estimated (ABT #1861); every point keeps the measured check.
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(coreMaterial);
    for (auto [frequency, expectedImpedance] : expectedImpedances) {
        if (frequency < minimumMaterialFrequency || frequency > maximumMaterialFrequency) {
            // ABT #1861 (Alf approved 2026-10-14): outside the tabulated range the complex
            // permeability is estimated, and says so; the measured check below holds there too.
            CHECK(ComplexPermeability().get_complex_permeability_with_source(find_core_material_by_name(coreMaterial), frequency).is_estimated());
        }
        auto impedance = OpenMagnetics::Impedance().calculate_impedance(magnetic, frequency);
        REQUIRE_THAT(expectedImpedance, Catch::Matchers::WithinAbs(abs(impedance), expectedImpedance * maximumError));
    }

}

TEST_CASE("Test_Impedance_Many_Turns_Larger_Core", "[physical-model][impedance]") {

    std::vector<int64_t> numberTurns = {9, 9};
    std::vector<int64_t> numberParallels = {1, 1};
    std::string shapeName = "T 36/23/15";
    std::vector<OpenMagnetics::Wire> wires;
    auto wire = find_wire_by_name("Round 2.50 - Grade 1");
    wires.push_back(wire);
    wires.push_back(wire);

    WindingOrientation windingOrientation = WindingOrientation::CONTIGUOUS;
    WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
    CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
    CoilAlignment turnsAlignment = CoilAlignment::CENTERED;
    
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns,
                                                     numberParallels,
                                                     shapeName,
                                                     1,
                                                     windingOrientation,
                                                     layersOrientation,
                                                     turnsAlignment,
                                                     sectionsAlignment,
                                                     wires,
                                                     false);

    int64_t numberStacks = 1;
    std::string coreMaterial = "A05";
    std::vector<CoreGap> gapping = {};
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, numberStacks, coreMaterial);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    std::map<double, double> expectedImpedances = {
        {2000, 7.49},
        {5000, 19},
        {10000, 37.9},
        {25000, 93.9},
        {50000, 188},
    };

    // A05's mu'' table starts at 40973 Hz (mu' starts at 1 kHz), so only the 50 kHz point is inside
    // its complex-permeability data; below it mu'' is estimated (ABT #1861). Every point keeps the
    // measured check.
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(coreMaterial);
    for (auto [frequency, expectedImpedance] : expectedImpedances) {
        if (frequency < minimumMaterialFrequency || frequency > maximumMaterialFrequency) {
            // ABT #1861 (Alf approved 2026-10-14): outside the tabulated range the complex
            // permeability is estimated, and says so; the measured check below holds there too.
            CHECK(ComplexPermeability().get_complex_permeability_with_source(find_core_material_by_name(coreMaterial), frequency).is_estimated());
        }
        auto impedance = OpenMagnetics::Impedance().calculate_impedance(magnetic, frequency);
        REQUIRE_THAT(expectedImpedance, Catch::Matchers::WithinAbs(abs(impedance), expectedImpedance * maximumError));
    }
}

TEST_CASE("Test_Impedance_Few_Turns_Larger_Core", "[physical-model][impedance]") {

    std::vector<int64_t> numberTurns = {17, 17};
    std::vector<int64_t> numberParallels = {1, 1};
    std::string shapeName = "T 36/23/15";
    std::vector<OpenMagnetics::Wire> wires;
    auto wire = find_wire_by_name("Round 1.40 - Grade 1");
    wires.push_back(wire);
    wires.push_back(wire);

    WindingOrientation windingOrientation = WindingOrientation::CONTIGUOUS;
    WindingOrientation layersOrientation = WindingOrientation::OVERLAPPING;
    CoilAlignment sectionsAlignment = CoilAlignment::CENTERED;
    CoilAlignment turnsAlignment = CoilAlignment::CENTERED;
    
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns,
                                                     numberParallels,
                                                     shapeName,
                                                     1,
                                                     windingOrientation,
                                                     layersOrientation,
                                                     turnsAlignment,
                                                     sectionsAlignment,
                                                     wires,
                                                     false);

    int64_t numberStacks = 1;
    std::string coreMaterial = "A05";
    std::vector<CoreGap> gapping = {};
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, numberStacks, coreMaterial);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    // Expected |Z| are MKF values, re-pinned when ring cores moved to the IEC 60205 clause 5.1 effective
    // parameters (ABT #1502): le/Ae of T 36/23/15 went 0.9506 -> 0.9350 mm^-1 (TDK publishes 0.94 for R36),
    // so L and |Z| rose 1.67% at every point (before: 26.94 / 67.13 / 134.3 / 335.1 / 675.5 Ohm).
    // The measured references were 21.6 / 54.1 / 108 / 300 / 600 Ohm at 2 / 5 / 10 / 25 / 50 kHz;
    // MKF is +27% above the 2 kHz measurement and +14% above the 50 kHz one.
    std::map<double, double> expectedImpedances = {
        {2000, 27.39},
        {5000, 68.25},
        {10000, 136.5},
        {25000, 340.7},
        {50000, 686.8},
    };

    // A05's mu'' table starts at 40973 Hz (mu' starts at 1 kHz), so only the 50 kHz point is inside
    // its complex-permeability data; below it mu'' is estimated (ABT #1861). Every point keeps the
    // measured check.
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(coreMaterial);
    for (auto [frequency, expectedImpedance] : expectedImpedances) {
        if (frequency < minimumMaterialFrequency || frequency > maximumMaterialFrequency) {
            // ABT #1861 (Alf approved 2026-10-14): outside the tabulated range the complex
            // permeability is estimated, and says so; the measured check below holds there too.
            CHECK(ComplexPermeability().get_complex_permeability_with_source(find_core_material_by_name(coreMaterial), frequency).is_estimated());
        }
        auto impedance = OpenMagnetics::Impedance().calculate_impedance(magnetic, frequency);
        REQUIRE_THAT(expectedImpedance, Catch::Matchers::WithinAbs(abs(impedance), expectedImpedance * maximumError));
    }

}

TEST_CASE("Test_Differential_Mode_Impedance", "[physical-model][impedance][cmc]" "[smoke-test]") {
    // Two-winding toroid = a common-mode choke. In differential mode the core
    // flux cancels, so the impedance is set by the (much smaller) leakage
    // inductance resonating with the inter-winding capacitance. We assert the
    // qualitative physics: DM impedance is finite, far below the common-mode
    // impedance at low frequency, and inductive (rising) there.
    std::vector<int64_t> numberTurns = {54, 54};
    std::vector<int64_t> numberParallels = {1, 1};
    std::string shapeName = "T 17/10.7/6.8";
    std::vector<OpenMagnetics::Wire> wires;
    auto wire = find_wire_by_name("Round 0.15 - Grade 1");
    wires.push_back(wire);
    wires.push_back(wire);

    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, shapeName, 1,
                                                     WindingOrientation::CONTIGUOUS, WindingOrientation::OVERLAPPING,
                                                     CoilAlignment::CENTERED, CoilAlignment::CENTERED, wires, false);
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, std::vector<CoreGap>{}, 1, "80");
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    auto commonMode = abs(OpenMagnetics::Impedance().calculate_impedance(magnetic, frequency));
    auto differentialMode = abs(OpenMagnetics::Impedance().calculate_differential_mode_impedance(magnetic, frequency));

    // DM impedance must be a finite, positive number...
    REQUIRE(std::isfinite(differentialMode));
    REQUIRE(differentialMode > 0);
    // ...and well below the common-mode impedance (leakage ≪ magnetizing L).
    REQUIRE(differentialMode < commonMode);

    // Below its own resonance the DM branch is inductive: |Z| rises with f.
    auto dmLow = abs(OpenMagnetics::Impedance().calculate_differential_mode_impedance(magnetic, 1e4));
    auto dmHigh = abs(OpenMagnetics::Impedance().calculate_differential_mode_impedance(magnetic, 1e5));
    REQUIRE(dmHigh > dmLow);

    // The sweep helper returns a curve of the same length as requested.
    auto sweep = Sweeper().sweep_differential_mode_impedance_over_frequency(magnetic, 1000, 1e8, 50);
    REQUIRE(sweep.get_x_points().size() == 50);
    REQUIRE(sweep.get_y_points().size() == 50);
}

TEST_CASE("Test_Through_Core_Inter_Winding_Capacitance", "[physical-model][impedance][cmc][stray-capacitance]") {
    // The inter-winding capacitance of a separated-winding common-mode choke is the
    // through-core path (turn -> core -> turn): the only capacitive coupling when the
    // two windings have no adjacent turns. Assert the energy/core-potential model gives
    // a finite, positive, physically bounded value, and crucially LESS than the naive
    // parallel-sum series of the two winding-to-core capacitances — the per-turn
    // potential weighting (CPSS core-potential method) must reduce the overestimate.
    std::vector<int64_t> numberTurns = {20, 20};
    std::vector<int64_t> numberParallels = {1, 1};
    std::string shapeName = "T 20/10/7";
    auto wire = find_wire_by_name("Round 0.15 - Grade 1");
    std::vector<OpenMagnetics::Wire> wires = {wire, wire};

    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, shapeName, 1,
                                                     WindingOrientation::CONTIGUOUS, WindingOrientation::OVERLAPPING,
                                                     CoilAlignment::CENTERED, CoilAlignment::CENTERED, wires, false);
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, std::vector<CoreGap>{}, 1, "3C97");
    coil.wind();

    auto primaryName = coil.get_functional_description()[0].get_name();
    auto secondaryName = coil.get_functional_description()[1].get_name();
    std::map<std::string, double> voltageRmsPerWinding = {{primaryName, 10.0}, {secondaryName, 10.0}};
    auto voltagesPerTurn = StrayCapacitance::calculate_voltages_per_turn(coil, voltageRmsPerWinding).get_voltage_per_turn().value();

    double throughCore = StrayCapacitance::calculate_through_core_capacitance(coil, core, primaryName, secondaryName, voltagesPerTurn);
    double primaryToCore = StrayCapacitance::calculate_winding_to_core_capacitance(coil, core, primaryName);
    double secondaryToCore = StrayCapacitance::calculate_winding_to_core_capacitance(coil, core, secondaryName);
    double naiveSeries = (primaryToCore * secondaryToCore) / (primaryToCore + secondaryToCore);

    REQUIRE(std::isfinite(throughCore));
    REQUIRE(throughCore > 0.0);
    REQUIRE(throughCore < 1e-9);             // physically bounded (sub-nF), no divergence
    REQUIRE(throughCore < naiveSeries);      // potential weighting reduces vs the naive sum
}

// ABT #167: the datasheet/REDEXPERT "typical impedance" of a common-mode choke is
// the CM measurement (windings driven in parallel), which excites no leakage
// resonance. sweep_impedance_over_frequency (one winding driven, other floating)
// adds a leakage tank damped only by the mΩ winding resistance, producing a
// near-undamped MΩ spike that measured CM curves do not show. The CM sweep must
// place its single (magnetizing) resonance near the measured one.
// Reference: WE 744834622 measured CM peak 56 kOhm at 0.299 MHz (REDEXPERT .s4p).
TEST_CASE("Test_Impedance_Common_Mode_No_Leakage_Spike", "[physical-model][impedance]") {
    settings.reset();
    auto testDataPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cmc_redexpert_744834405.json");
    std::ifstream file(testDataPath);
    REQUIRE(file.good());
    auto magneticJson = nlohmann::json::parse(file);
    OpenMagnetics::Magnetic magnetic(magneticJson);
    magnetic = magnetic_autocomplete(magnetic);

    // The sweep stops at 1 GHz or at the top of the core material's complex-permeability table,
    // whichever is lower (P41: 110 MHz): above the table there is no data and the sweep throws.
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(magnetic.get_core().resolve_material());
    REQUIRE(minimumMaterialFrequency <= 10e3);
    auto curve = Sweeper::sweep_common_mode_impedance_over_frequency(magnetic, 10e3, std::min(1e9, maximumMaterialFrequency), 300);
    auto frequencies = curve.get_x_points();
    auto impedances = curve.get_y_points();

    size_t peakIndex = 0;
    for (size_t i = 0; i < impedances.size(); ++i) {
        if (impedances[i] > impedances[peakIndex]) {
            peakIndex = i;
        }
    }

    // Single magnetizing resonance near the measured 0.299 MHz (material data is
    // reverse-engineered, so the window is generous but excludes the 1.68 MHz
    // leakage-tank artifact the terminal sweep used to serve as the peak).
    CHECK(frequencies[peakIndex] > 0.15e6);
    CHECK(frequencies[peakIndex] < 0.7e6);
    // No near-undamped leakage spike (the terminal sweep peaked at 1.17 MOhm).
    CHECK(impedances[peakIndex] < 500e3);
    // Capacitive rolloff after the resonance: the top decade must be far below the peak.
    CHECK(impedances.back() < 0.01 * impedances[peakIndex]);
}

// ABT #167: complex-permeability splines are interpolators — past the last measured
// point they diverged polynomially (A10's data ends near 1.2 MHz; µ'' extrapolated to
// -2.5e6 at 1 GHz, i.e. an ACTIVE element), making CMC impedance sweeps rise
// monotonically to 1 GHz instead of rolling off. Clamping to the nearest measured endpoint
// froze µ above the data instead, and throwing outside the tabulated span (86c514b3) refused
// the graph. ABT #1861 (Alf approved 2026-10-14): outside the span the complex permeability is
// ESTIMATED from the material's class neighbours (ComplexPermeabilityEstimator) and marked as
// such: get_complex_permeability_with_source says which part is estimated, the tabulated-only
// getter still throws there, and the impedance sweeps flag the estimated points and ranges.
// Inside the span the values stay passive (µ'' >= 0); µ' is signed (A10's goes negative above its
// ferromagnetic resonance, MAS Kramers-Kronig extension) and is not floored.
TEST_CASE("Test_Impedance_Complex_Permeability_Extrapolation_Marked", "[physical-model][impedance]") {
    settings.reset();
    OpenMagnetics::ComplexPermeability complexPermeabilityModel;
    auto a07 = find_core_material_by_name("A07");
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = complexPermeabilityModel.get_frequency_range(a07);
    REQUIRE(maximumMaterialFrequency < 1e9);

    for (double frequency : {minimumMaterialFrequency, maximumMaterialFrequency}) {
        auto value = complexPermeabilityModel.get_complex_permeability_with_source(a07, frequency);
        CHECK(std::isfinite(value.real));
        CHECK(value.imaginary >= 0.0);
        CHECK_FALSE(value.is_estimated());
    }
    for (double frequency : {2 * maximumMaterialFrequency, 1e9}) {
        auto value = complexPermeabilityModel.get_complex_permeability_with_source(a07, frequency);
        CHECK(value.is_estimated());
        CHECK(value.realSource != ComplexPermeabilitySource::TABULATED);
        CHECK(value.imaginarySource != ComplexPermeabilitySource::TABULATED);
        CHECK(std::isfinite(value.real));
        CHECK(value.imaginary > 0.0);
        CHECK_FALSE(value.realMethod.empty());
        CHECK_FALSE(value.imaginaryMethod.empty());
        // The estimate rolls off above the resonance: no polynomial blow-up, no frozen endpoint.
        auto edge = complexPermeabilityModel.get_complex_permeability(a07, maximumMaterialFrequency);
        CHECK(std::hypot(value.real, value.imaginary) < std::hypot(edge.first, edge.second));
        auto [real, imaginary] = complexPermeabilityModel.get_complex_permeability(std::string("A07"), frequency);
        CHECK(real == value.real);
        CHECK(imaginary == value.imaginary);
        CHECK_THROWS_AS(complexPermeabilityModel.get_tabulated_complex_permeability(a07, frequency), ComplexPermeabilityFrequencyOutOfRangeException);
    }

    // The CMC half (WE 744834622 swept to 1 GHz with its estimated ranges marked) was retired in
    // ABT #2234: that part is truly A10, and A10's mu'' is now tabulated to 110 MHz (MAS c7a7cbc),
    // so the premise (a sweep running past A10's data) is gone; A07 there would be an invented design.
}


// ABT #1861 guard. The web's impedance graph refused DMR51W at 1 kHz: "material DMR51W has complex
// permeability data only from 2.02 MHz to 11.23 MHz" (MAS: mu' from 11 kHz to 11.2 MHz, mu'' from
// 2.02 MHz to 98.5 MHz). Alf, 2026-10-14: complex permeability always extrapolates, and the
// impedance sweep marks the extrapolated ranges. Below 2.02 MHz mu'' is estimated (class
// neighbours, then the class tail) and mu' held flat below 11 kHz; above 11.2 MHz mu' is estimated.
TEST_CASE("Test_Impedance_DMR51W_Answers_At_1kHz_With_Estimated_Ranges_Marked", "[physical-model][impedance][abt-1861]") {
    settings.reset();
    std::vector<int64_t> numberTurns = {110, 110};
    std::vector<int64_t> numberParallels = {1, 1};
    std::string shapeName = "T 12.5/7.5/5";
    auto wire = find_wire_by_name("Round 0.15 - Grade 1");
    std::vector<OpenMagnetics::Wire> wires = {wire, wire};
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, shapeName, 1, WindingOrientation::CONTIGUOUS,
                                                     WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED, CoilAlignment::CENTERED,
                                                     wires, false);
    std::string coreMaterial = "DMR51W";
    std::vector<CoreGap> gapping = {};
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, 1, coreMaterial);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    auto material = find_core_material_by_name(coreMaterial);
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(material);
    // Alf approved 2026-10-17: pin/fixture came from the pre-85130cf9 wrong data (ABT #1865/#1871). MAS
    // 85130cf9 re-read DMR51W from the DMEGC sheet: its mu'' now starts at 1.977 MHz (was 2.021 MHz).
    REQUIRE_THAT(minimumMaterialFrequency, Catch::Matchers::WithinRel(1976968.26872551, 1e-6));
    REQUIRE(maximumMaterialFrequency > 1.1e7);
    REQUIRE(maximumMaterialFrequency < 1.13e7);

    // The point the web refused.
    auto impedanceAt1kHz = OpenMagnetics::Impedance().calculate_impedance(magnetic, 1000);
    CHECK(std::isfinite(std::abs(impedanceAt1kHz)));
    CHECK(std::abs(impedanceAt1kHz) > 0);
    auto valueAt1kHz = ComplexPermeability().get_complex_permeability_with_source(material, 1000);
    CHECK(valueAt1kHz.realSource == ComplexPermeabilitySource::HELD_FLAT);
    CHECK(valueAt1kHz.imaginarySource != ComplexPermeabilitySource::TABULATED);
    CHECK(valueAt1kHz.imaginary > 0);

    const size_t numberPoints = 100;
    auto sweep = Sweeper::sweep_impedance_over_frequency(magnetic, 1e3, 1e8, numberPoints);
    const auto& frequencies = sweep.get_x_points();
    const auto& impedances = sweep.get_y_points();
    REQUIRE(frequencies.size() == numberPoints);
    REQUIRE(sweep.get_extrapolated_points());
    REQUIRE(sweep.get_extrapolated_ranges());
    const auto& flags = sweep.get_extrapolated_points().value();
    const auto& ranges = sweep.get_extrapolated_ranges().value();
    REQUIRE(flags.size() == numberPoints);
    size_t numberFlaggedBelow = 0, numberUnflaggedInside = 0, numberFlaggedAbove = 0;
    for (size_t index = 0; index < numberPoints; ++index) {
        double frequency = frequencies[index];
        INFO("f = " << frequency << " Hz");
        CHECK(std::isfinite(impedances[index]));
        CHECK(impedances[index] > 0);
        if (frequency < minimumMaterialFrequency) {
            CHECK(flags[index]);
            numberFlaggedBelow += flags[index];
        }
        else if (frequency >= 2.03e6 && frequency <= 1.12e7) {
            CHECK_FALSE(flags[index]);
            numberUnflaggedInside += !flags[index];
        }
        else if (frequency > maximumMaterialFrequency) {
            CHECK(flags[index]);
            numberFlaggedAbove += flags[index];
        }
    }
    CHECK(numberFlaggedBelow > 50);
    CHECK(numberUnflaggedInside > 5);
    CHECK(numberFlaggedAbove > 5);
    REQUIRE_FALSE(ranges.empty());
    CHECK(ranges.front().from == frequencies.front());
    CHECK(ranges.back().to == frequencies.back());
    for (const auto& range : ranges) {
        CHECK(range.material == "DMR51W");
        CHECK(range.tabulatedMinimum == minimumMaterialFrequency);
        CHECK(range.tabulatedMaximum == maximumMaterialFrequency);
        CHECK_FALSE(range.source.empty());
    }
    REQUIRE(sweep.get_unavailable_ranges());
    CHECK(sweep.get_unavailable_ranges()->empty());
}


// ABT #1870 guard: the impedance sweep's extrapolatedRanges say which method produced each range.
// TDK K10 (NiZn; mu' tabulated to 284 MHz, mu'' to 1 GHz): from its mu' edge to the end of its mu''
// only mu' is estimated, by Kramers-Kronig from K10's own mu'', moving into the neighbours over the
// last 0.25 decade of that table; above it both parts come from the neighbours, with no Kramers-Kronig
// in their text.
TEST_CASE("Test_Impedance_Sweep_Marks_Kramers_Kronig_Ranges", "[physical-model][impedance][abt-1870]" "[smoke-test]") {
    settings.reset();
    std::vector<int64_t> numberTurns = {10};
    std::vector<int64_t> numberParallels = {1};
    std::string shapeName = "T 12.5/7.5/5";
    auto wire = find_wire_by_name("Round 0.15 - Grade 1");
    std::vector<OpenMagnetics::Wire> wires = {wire};
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, shapeName, 1, WindingOrientation::CONTIGUOUS,
                                                     WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED, CoilAlignment::CENTERED,
                                                     wires, false);
    std::string coreMaterial = "K10";
    std::vector<CoreGap> gapping = {};
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, 1, coreMaterial);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    auto material = find_core_material_by_name(coreMaterial);
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(material);
    // The edges as tabulated, not as rounded numbers. Copies, not a range-for over a temporary's member
    // (it would dangle).
    auto complexData = material.get_permeability().get_complex();
    REQUIRE(complexData);
    auto realPoints = std::get<std::vector<PermeabilityPoint>>(complexData->get_real());
    auto imaginaryPoints = std::get<std::vector<PermeabilityPoint>>(complexData->get_imaginary());
    double realEdge = 0, imaginaryEnd = 0;
    for (const auto& point : realPoints) {
        realEdge = std::max(realEdge, point.get_frequency().value());
    }
    for (const auto& point : imaginaryPoints) {
        if (point.get_value() > 0) imaginaryEnd = std::max(imaginaryEnd, point.get_frequency().value());
    }
    REQUIRE_THAT(maximumMaterialFrequency, Catch::Matchers::WithinRel(realEdge, 1e-9));
    REQUIRE(imaginaryEnd > 5e8);
    REQUIRE(imaginaryEnd < 3e9);
    // The sweep starts inside the tabulated range: nothing estimated below it.
    const double startFrequency = realEdge / 10;
    REQUIRE(startFrequency >= minimumMaterialFrequency);

    const size_t numberPoints = 60;
    auto sweep = Sweeper::sweep_impedance_over_frequency(magnetic, startFrequency, 3e9, numberPoints);
    REQUIRE(sweep.get_extrapolated_ranges());
    REQUIRE(sweep.get_unavailable_ranges());
    CHECK(sweep.get_unavailable_ranges()->empty());
    size_t numberKramersKronig = 0, numberNeighbours = 0;
    for (const auto& range : sweep.get_extrapolated_ranges().value()) {
        INFO(range.from << " .. " << range.to << " Hz: " << range.source);
        CHECK(range.material == "K10");
        CHECK(range.from > maximumMaterialFrequency);
        bool kramersKronig = range.source.find("Kramers-Kronig from K10's own tabulated mu''") != std::string::npos;
        bool neighbours = range.source.find("best shape-matched") != std::string::npos ||
                          range.source.find("beyond the donors' reach") != std::string::npos;
        if (range.to <= imaginaryEnd * (1 + 1e-9)) {
            CHECK(kramersKronig);
            CHECK_FALSE(neighbours);
            CHECK(range.parts == std::vector<std::string>{"real"});
            // The join: KK moves into the neighbours over the last 0.25 decade of K10's own mu''.
            CHECK_THAT(range.source, Catch::Matchers::ContainsSubstring("(the last 0.25 decade of its own mu'') moved linearly in log f into the neighbours' mu'"));
            ++numberKramersKronig;
        }
        else {
            CHECK(range.from >= imaginaryEnd * (1 - 1e-9));
            CHECK(neighbours);
            CHECK(range.source.find("Kramers-Kronig") == std::string::npos);
            CHECK(range.parts == std::vector<std::string>({"real", "imaginary"}));
            ++numberNeighbours;
        }
    }
    CHECK(numberKramersKronig == 1);
    CHECK(numberNeighbours >= 1);
}


// ABT #1861 guard (Alf, 2026-10-14): where the estimator refuses a gap -- A103's mu' above its table
// (97.2 MHz): fewer than 3 of its best-matching MnZn donors have data past the edge -- the impedance
// sweep returns the curve up to the cut and marks the cut with the specific "cannot be estimated"
// error, instead of throwing for the whole sweep.
// Alf approved 2026-10-17: pin/fixture came from the pre-85130cf9 wrong data (ABT #1865/#1871). The
// fixture was A072, refused only because mis-assigned Fair-Rite donors read 0 at its edge; with the
// corrected Fair-Rite records A072's mu' above 97.2 MHz is estimated, so the fixture is now A103.
TEST_CASE("Test_Impedance_Sweep_Stops_Where_Complex_Permeability_Cannot_Be_Estimated", "[physical-model][impedance][abt-1861]") {
    settings.reset();
    std::vector<int64_t> numberTurns = {10};
    std::vector<int64_t> numberParallels = {1};
    std::string shapeName = "T 12.5/7.5/5";
    auto wire = find_wire_by_name("Round 0.15 - Grade 1");
    std::vector<OpenMagnetics::Wire> wires = {wire};
    auto coil = OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, shapeName, 1, WindingOrientation::CONTIGUOUS,
                                                     WindingOrientation::OVERLAPPING, CoilAlignment::CENTERED, CoilAlignment::CENTERED,
                                                     wires, false);
    std::string coreMaterial = "A103";
    std::vector<CoreGap> gapping = {};
    auto core = OpenMagneticsTesting::get_quick_core(shapeName, gapping, 1, coreMaterial);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    auto material = find_core_material_by_name(coreMaterial);
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(material);
    // ABT #2234: <= rather than <, the MAS workbook table for A103 now ends exactly at 1e8 Hz.
    REQUIRE(maximumMaterialFrequency <= 1e8);
    // The refused gap: past the top of the table, A103's complex permeability cannot be estimated.
    double refusedFrequency = 3e8;
    // This premise (the refusal and the sweep cut below) is the flag-off behaviour.
    OpenMagneticsTesting::MaterialDataExtrapolationScope extrapolationOff(false);
    try {
        ComplexPermeability().get_complex_permeability(material, refusedFrequency);
        FAIL("A103's mu' above its table is a refused gap and must throw");
    }
    catch (const ComplexPermeabilityEstimateUnavailableException& e) {
        CHECK(e.material_name() == "A103");
        CHECK_THAT(e.reason(), Catch::Matchers::ContainsSubstring("mu' above"));
    }

    const size_t numberPoints = 60;
    const double start = 1e6, stop = 1e9;
    auto requested = logarithmic_spaced_array(start, stop, numberPoints);
    Curve2D sweep;
    REQUIRE_NOTHROW(sweep = Sweeper::sweep_impedance_over_frequency(magnetic, start, stop, numberPoints));
    const auto& frequencies = sweep.get_x_points();
    const auto& impedances = sweep.get_y_points();
    REQUIRE(sweep.get_unavailable_ranges());
    const auto& cuts = sweep.get_unavailable_ranges().value();
    REQUIRE(cuts.size() == 1);
    const auto& cut = cuts.front();
    INFO(cut.reason);
    // The curve runs up to the cut: every swept frequency below it is there, none from it on.
    REQUIRE_FALSE(frequencies.empty());
    CHECK(frequencies.front() == requested.front());
    CHECK(frequencies.back() < cut.from);
    CHECK(cut.from > maximumMaterialFrequency);
    CHECK(cut.to == requested.back());
    size_t numberOmitted = std::count_if(requested.begin(), requested.end(), [&](double f) { return f >= cut.from && f <= cut.to; });
    CHECK(frequencies.size() + numberOmitted == numberPoints);
    CHECK(frequencies.size() > numberPoints / 2);
    for (size_t index = 0; index < frequencies.size(); ++index) {
        CHECK(frequencies[index] == requested[index]);
        CHECK(std::isfinite(impedances[index]));
        CHECK(impedances[index] > 0);
    }
    // The cut names the material and the gap, with the estimator's specific error.
    CHECK(cut.material == "A103");
    CHECK_THAT(cut.reason, Catch::Matchers::ContainsSubstring("A103"));
    CHECK_THAT(cut.reason, Catch::Matchers::ContainsSubstring("cannot be estimated"));
    CHECK_THAT(cut.reason, Catch::Matchers::ContainsSubstring("mu' above"));
    // The points kept are flagged as usual, one flag each, and the cut survives the JSON.
    REQUIRE(sweep.get_extrapolated_points());
    CHECK(sweep.get_extrapolated_points()->size() == frequencies.size());
    nlohmann::json sweepJson;
    to_json(sweepJson, sweep);
    REQUIRE(sweepJson.contains("unavailableRanges"));
    CHECK(sweepJson["unavailableRanges"].size() == 1);
    CHECK(sweepJson["unavailableRanges"][0]["material"] == "A103");
}


TEST_CASE("Test_Complex_Permeability_Keeps_Falling_Above_The_Anchor", "[physical-model][impedance]") {
    // ABT #843. get_complex_permeability CLAMPS its interpolation to the tabulated
    // frequency range, so a table that stopped at 100x the anchor handed back the same
    // mu' and mu'' for every frequency above it. Nanoperm 80000 anchors at 18.8 kHz, so
    // everything above 1.88 MHz read as mu' = 19210.6, mu'' = 13647.3 — identical at
    // 4.33 MHz, 10 MHz, 50 MHz and 100 MHz, while the material's own initial-permeability
    // table falls to 156 by 25.6 MHz. Downstream that moved a common-mode choke's
    // modelled self-resonance from ~50 MHz to 4.33 MHz and overstated its peak impedance
    // 12x.
    settings.reset();
    OpenMagnetics::ComplexPermeability complexPermeabilityModel;
    auto coreMaterial = OpenMagnetics::find_core_material_by_name("Nanoperm 80000");

    std::vector<double> frequencies = {1e6, 4.33e6, 1e7, 2.56e7, 5e7, 1e8};
    std::vector<double> magnitudes;
    for (auto frequency : frequencies) {
        auto [real, imaginary] = complexPermeabilityModel.get_complex_permeability(coreMaterial, frequency);
        magnitudes.push_back(sqrt(real * real + imaginary * imaginary));
    }

    // It must keep falling, not freeze: every step strictly below the one before it.
    for (size_t index = 1; index < magnitudes.size(); ++index) {
        CHECK(magnitudes[index] < magnitudes[index - 1]);
    }

    // And it must track the material's own curve, not merely differ. Nanoperm 80000's
    // table falls 2,378 -> 156 between 1 MHz and 25.6 MHz; |mu| now reads 2,822 -> 184
    // across the same span (the excess over mu' is mu''), against 30,116 -> 23,565 before.
    CHECK(magnitudes.back() < 0.1 * magnitudes.front());
    CHECK(magnitudes[3] < 400.0);   // 25.6 MHz, the material's last tabulated point (156)
}


TEST_CASE("PROBE_CMC622_CM_Curve_Dump", "[probe622]" "[smoke-test]") {
    settings.reset();
    auto testDataPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cmc_redexpert_744834622.json");
    std::ifstream file(testDataPath);
    REQUIRE(file.good());
    auto magneticJson = nlohmann::json::parse(file);
    OpenMagnetics::Magnetic magnetic(magneticJson);
    magnetic = magnetic_autocomplete(magnetic);
    // 744834622 is wound on A10, whose mu' table ends near 1.2 MHz (mu'' reaches 14-17 MHz; the
    // mu' gap is a MAS data gap): the 1e4..1e8 probe sweeps the part of it A10 has data for.
    auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(std::string("A10"));
    double startFrequency = std::max(1e4, minimumMaterialFrequency);
    double stopFrequency = std::min(1e8, maximumMaterialFrequency);
    REQUIRE(startFrequency < stopFrequency);
    auto curve = Sweeper::sweep_common_mode_impedance_over_frequency(magnetic, startFrequency, stopFrequency, 120);
    std::ofstream out("/tmp/mkf_zcm_622.txt");
    auto fs = curve.get_x_points();
    auto zs = curve.get_y_points();
    for (size_t i = 0; i < fs.size(); ++i) out << fs[i] << " " << zs[i] << "\n";
    out.close();
    CHECK(fs.size() == 120);
}

// ABT #383: a core carrying only its functionalDescription is a normal thing to hand around —
// it is how MAS files are written when the constructive description is the source of truth and
// the processed values are meant to be derived. Impedance reads the PROCESSED effective area and
// length, and without them it returned garbage that looked like an answer: NaN for drumRing,
// exactly 0 for drumSemishielded, ~1e-10 ohm for molded. The NaN then surfaced far away as
// "Waveform data contains NaN" out of the waveform processor, which points at the wrong
// component entirely — the reporter filed a model bug against impedance because of it.
TEST_CASE("Test_Impedance_Refuses_Unprocessed_Core", "[physical-model][impedance]") {
    settings.reset();
    clear_databases();

    auto processedCore = OpenMagneticsTesting::get_quick_core("E 42/21/20", json::array(), 1, "3C97");
    auto coil = OpenMagneticsTesting::get_quick_coil({10}, {1}, "E 42/21/20");
    OpenMagnetics::Magnetic processedMagnetic;
    processedMagnetic.set_core(processedCore);
    processedMagnetic.set_coil(coil);

    // With the processed description present it answers, and the answer is finite and positive.
    OpenMagnetics::Impedance impedanceModel;
    auto processedImpedance = impedanceModel.calculate_impedance(processedMagnetic, 100000);
    UNSCOPED_INFO("processed core impedance " << std::abs(processedImpedance));
    CHECK(std::isfinite(std::abs(processedImpedance)));
    CHECK(std::abs(processedImpedance) > 0);

    // Strip the processed description and it must refuse rather than answer with NaN/0/1e-10.
    auto unprocessedCore = processedCore;
    unprocessedCore.set_processed_description(std::nullopt);
    OpenMagnetics::Magnetic unprocessedMagnetic;
    unprocessedMagnetic.set_core(unprocessedCore);
    unprocessedMagnetic.set_coil(coil);
    std::string message;
    try {
        impedanceModel.calculate_impedance(unprocessedMagnetic, 100000);
        message = "no exception";
    }
    catch (const std::exception& exception) {
        message = exception.what();
    }
    UNSCOPED_INFO("unprocessed core -> " << message);
    CHECK(message.find("processedDescription) has not been computed from its shape") != std::string::npos);
    settings.reset();
}

// Data-driven competitor cable-core impedance export. Reads /tmp/fr_parts.json
// [{mpn, material, od, id, h}] (toroid dims in mm), computes |Z|(f) 1 MHz..1 GHz
// for a 1-turn core in MKF, writes /tmp/fr_curves.json [{mpn, f[], z[]}]. Lets the
// ingest compute vendor-agnostic curves from material + geometry (the OM way).
TEST_CASE("Competitor_Cable_Core_Impedance_Export", "[cable-core-export]") {
    std::ifstream in("/tmp/fr_parts.json");
    if (!in.good()) { WARN("no /tmp/fr_parts.json — skipping"); return; }
    json parts = json::parse(in);
    json out = json::array();
    for (auto& p : parts) {
        json c;
        c["mpn"] = p.value("mpn", std::string(""));
        try {
            double od = p.at("od").get<double>() / 1000.0;  // mm -> m
            double id = p.at("id").get<double>() / 1000.0;
            double h  = p.at("h").get<double>() / 1000.0;
            std::string material = p.at("material").get<std::string>();
            int turns = p.value("turns", 1);
            json shapeJson = {
                {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "t"},
                {"aliases", json::array()}, {"name", "cable core"},
                {"dimensions", {{"A", {{"nominal", od}}}, {"B", {{"nominal", id}}}, {"C", {{"nominal", h}}}}}
            };
            json coreJson;
            coreJson["functionalDescription"] = {
                {"type", "toroidal"}, {"material", material}, {"shape", shapeJson},
                {"gapping", json::array()}, {"numberStacks", 1}
            };
            Core core(coreJson);
            auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, true);
            json coilJson;
            to_json(coilJson["bobbin"], bobbin);
            coilJson["functionalDescription"] = json::array();
            json wj;
            wj["name"] = "cable"; wj["numberTurns"] = turns; wj["numberParallels"] = 1;
            wj["isolationSide"] = "primary"; wj["wire"] = "Round 0.475 - Grade 1";
            coilJson["functionalDescription"].push_back(wj);
            OpenMagnetics::Coil coil(coilJson);
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);
            auto curve = Sweeper().sweep_impedance_over_frequency(magnetic, 1e6, 1e9, 150);
            c["f"] = curve.get_x_points();
            c["z"] = curve.get_y_points();
        } catch (const std::exception& e) {
            c["error"] = e.what();
        }
        out.push_back(c);
    }
    std::ofstream of("/tmp/fr_curves.json");
    of << out.dump();
    of.close();
    CHECK(out.size() == parts.size());
}

}  // namespace

TEST_CASE("Test_Core_Dimensional_Attenuation_From_Real_Permittivity", "[physical-model][impedance]") {
    // ABT #848: a MnZn ferrite core is a lossy dielectric with eps' ~ 1e5 (Ferroxcube handbook
    // Table 5) and a conductor (resistivity), so across a 15 mm cross-section the wave is
    // attenuated by 2-4x in the 0.3-1 MHz band. The factor must be ~1 at audio/low-RF, fall to
    // the 0.2-0.5 range around 1 MHz on 15 mm, and be EXACTLY 1 for a material without
    // permittivity data (no invented correction).
    auto a07 = find_core_material_by_name("A07");
    REQUIRE(a07.get_permittivity());
    std::vector<double> dims = {0.005, 0.015};  // T25x15x15 cross-section: 5 mm radial, 15 mm high
    auto mu10k = OpenMagnetics::ComplexPermeability().get_complex_permeability(a07, 1e4);
    auto f10k = OpenMagnetics::Impedance::core_dimensional_attenuation(a07, 1e4, std::complex<double>(mu10k.first, mu10k.second), dims);
    CHECK(std::abs(f10k) > 0.97);
    auto mu1m = OpenMagnetics::ComplexPermeability().get_complex_permeability(a07, 1e6);
    auto f1m = OpenMagnetics::Impedance::core_dimensional_attenuation(a07, 1e6, std::complex<double>(mu1m.first, mu1m.second), dims);
    // Physical check: on a 5 x 15 mm section the field enters mainly through the faces 5 mm
    // apart, and the 15 mm faces only ADD penetration — so the 2D result must be at least the
    // slab factor of the 5 mm thickness (which ignores the extra faces), well above the slab
    // factor of the 15 mm thickness, and below 1.
    auto slab5 = OpenMagnetics::Impedance::core_dimensional_attenuation(a07, 1e6, std::complex<double>(mu1m.first, mu1m.second), {0.005});
    auto slab15 = OpenMagnetics::Impedance::core_dimensional_attenuation(a07, 1e6, std::complex<double>(mu1m.first, mu1m.second), {0.015});
    CHECK(std::abs(f1m) >= std::abs(slab5) * 0.98);
    CHECK(std::abs(f1m) > std::abs(slab15));
    CHECK(std::abs(f1m) < 1.0);
    // monotone: stronger attenuation at higher frequency
    auto mu300k = OpenMagnetics::ComplexPermeability().get_complex_permeability(a07, 3e5);
    auto f300k = OpenMagnetics::Impedance::core_dimensional_attenuation(a07, 3e5, std::complex<double>(mu300k.first, mu300k.second), dims);
    CHECK(std::abs(f300k) > std::abs(f1m));
    // a material WITHOUT permittivity data gets no correction at all
    auto n87 = find_core_material_by_name("N87");
    REQUIRE(!n87.get_permittivity());
    auto fNone = OpenMagnetics::Impedance::core_dimensional_attenuation(n87, 1e6, std::complex<double>(1000, 100), dims);
    CHECK(std::abs(fNone - 1.0) < 1e-12);
}

// Toroidal CMC inter-winding (DM) capacitance with neighbour-screened turn-to-core elements.
// WE 744822222 (T 14/8/9 A07 MnZn in a 0.6 mm case, 2 x 18 turns of 0.5 mm, sectored). Measured
// (REDEXPERT .s4p): DM resonance 40.27 MHz with L_DM 9.93 uH at 1 MHz -> 1.57 pF; a complex
// (R+jwL)||C||Rp fit around the resonance gives 1.97 pF. The isolated (Smythe) turn-to-core
// element gave 4.54 pF (2.3-2.9x high): the close-wound bore row (pitch = wire OD) screens each
// turn's flanks, 23.6 vs 50.9 pF/m. Screened: 2.55 pF (1.3-1.6x). The CM tank capacitance moves
// with it (8.43 -> 6.79 pF), CM peak 0.73 -> 0.98 MHz against 0.93 MHz measured.
TEST_CASE("Toroidal CMC inter-winding capacitance with screened turn-to-core elements (WE 744822222)", "[physical-model][impedance][cmc][stray-capacitance]") {
    auto testDataPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cmc_we_744822222_enriched.json");
    std::ifstream file(testDataPath);
    OpenMagnetics::Magnetic magnetic(nlohmann::json::parse(file));
    magnetic = magnetic_autocomplete(magnetic);
    auto parameters = OpenMagnetics::Impedance().calculate_differential_mode_parameters(magnetic, 1e6);
    // Re-pinned 2026-10-03, 2.551 -> 2.667 pF: with the section margins (1.5 mm per side, a 3 mm bar)
    // as a flat bar instead of a chord at the innermost radius, each winding's bore ring holds 11 turns
    // instead of 10 (41.1..138.9 deg instead of 46.0..134.0 deg) and the second ring 7 instead of 8.
    // The end turns of the two windings sit nearer the bar faces, so the windings face each other across
    // 82.2 deg of the bore ring (4.12 mm between centres) instead of 92.0 deg (4.51 mm), and the
    // inter-winding capacitance rises. It was already above both measured values; this widens the
    // overestimate (1.70x the 1.57 pF resonance value, 1.35x the 1.97 pF fit), which stays open.
    // Re-pinned 2026-12-19 (ABT #3675), 2.667 -> 2.577 pF: turn centres at the wire's mean potential (N-k-1/2)/N and the
    // energy reduced against the terminal voltages; 1.64x the 1.57 pF resonance value, 1.31x the 1.97 pF fit.
    CHECK_THAT(parameters.interWindingCapacitance, Catch::Matchers::WithinRel(2.577e-12, 0.02));
    // Within 2x of both measured values, and well below the unscreened 4.54 pF.
    CHECK(parameters.interWindingCapacitance < 2 * 1.57e-12);
    CHECK(parameters.interWindingCapacitance > 0.5 * 1.97e-12);

    auto commonModeModel = OpenMagnetics::Impedance().build_common_mode_impedance_model(magnetic);
    // Characterisation (re-pinned 2026-10-01): 6.795 pF before the Albach pair element was corrected
    // from (2/3)*eps0*lt*Y1 to 2*eps0*lt*Y1 (Albach 2017 eq. 3.14) and toroid turn pairs were split
    // between the bore and the outer-crossing gap. The s4p-derived C_cm of this part is 13.4 pF,
    // but its CM peak is flagged weak/low-Q, so it is not used as an anchor here.
    // Re-pinned 2026-10-03, 14.033 -> 12.806 pF, with the flat-bar winding above (11 + 7 turns per
    // winding in the two rings instead of 10 + 8): 4.4% under that s4p value instead of 4.7% over it.
    // Re-pinned 2026-12-19 (ABT #3675), 12.806 -> 11.429 pF, same cause as C_iw above: 15% under the weak s4p 13.4 pF.
    CHECK_THAT(commonModeModel.tanks[0].capacitance, Catch::Matchers::WithinRel(11.429e-12, 0.02));

    // The DM path honours the magnetic's core electrical reference: a GROUNDED core diverts the
    // through-core path to the reference, and these sectored windings have no adjacent turns,
    // so nothing couples them directly.
    CoreElectricalReference groundedReference;
    groundedReference.set_type(CoreElectricalReferenceType::GROUNDED);
    auto grounded = magnetic;
    grounded.set_core_electrical_reference(groundedReference);
    auto groundedParameters = OpenMagnetics::Impedance().calculate_differential_mode_parameters(grounded, 1e6);
    CHECK(groundedParameters.interWindingCapacitance == 0.0);
    // Floating (absent reference) through the Core/Coil overload equals the Magnetic overload.
    auto coreCoilParameters = OpenMagnetics::Impedance().calculate_differential_mode_parameters(magnetic.get_core(), magnetic.get_coil(), 1e6);
    CHECK_THAT(coreCoilParameters.interWindingCapacitance, Catch::Matchers::WithinRel(parameters.interWindingCapacitance, 1e-12));
}

// MEASURED ANCHOR for the common-mode self-capacitance of epoxy-coated toroidal CMCs.
//
// Parts: every WE-CMB catalogue part that (a) the WE requirements sheet gives a 0.6 mm epoxy core
// coating, (b) has a WE s4p measurement whose CM peak is a clean LC resonance (measDB
// cm_quality_flag 'good': no weak/low-Q/multi-peak/mu-rolloff flag), and (c) MKF winds. 17 parts
// meet (a)+(b), and all 17 meet (c): 744821240 (35 + 35 turns of 0.4 mm, 3 mm spacer in a 3.36 mm
// coated bore) was left out while the section margins were held as angles at the innermost radius,
// which left it unwound; with the margins as a flat bar across the window it winds. The core is
// ACME A07 in all 17. No part was selected by its result.
// Measured values (cmc_impedance_whitepaper/work/measdb/ciw_measured.csv): CM impedance peak
// frequency and CM inductance at 10 kHz, both from the WE s4p file. The s4p grid is logarithmic
// with ratio 1.01742 and every peak sits on a grid point: +-0.87% (half a step) reading error.
//
// What is compared: f_res ~ 1/sqrt(L*C), so the modelled peak is rescaled by sqrt(L_model/L_meas)
// at 10 kHz. That removes the A07 initial-permeability tolerance (7000 +-25%, ACME catalogue,
// i.e. up to +-15% on f) using each sample's own measured inductance and leaves the frequency
// error to the capacitance (and to the shape of mu(f), assumed common to the lot).
//
// Coating: the requirements sheet states 0.6 mm; ACME's catalogue states "0.6 mm max" for T9 and
// above. No nominal is documented. A thinner coating raises the capacitance and LOWERS f, so the
// documented bounds are 0 (no coating) and 0.6 mm, and the model must bracket the measurement:
//   median ln(f(0.6 mm)/f_meas) >= -tol   and   median ln(f(0 mm)/f_meas) <= +tol.
// Tolerance: two standard errors of the median of the per-part log ratios (1.2533 s/sqrt(n), s the
// sample standard deviation; ~95% for a normal spread), plus the s4p half-step. The per-part
// scatter (s ~0.13) is not covered by any documented input uncertainty; it is reported, not tested.
// The bracket alone does not reject the pre-fix element (its 0 mm median lands on the
// measurement); the third check, at the requirements-sheet value, does: with (2/3)*eps0*lt*Y1 and
// unsplit toroid pairs the 0.6 mm median sits 28% high (19% before the turn-to-core screening),
// against 3% low now, with a tolerance of ~9%.
TEST_CASE("Toroidal CMC common-mode resonance against its s4p measurement (WE-CMB, 0.6 mm epoxy coating)", "[physical-model][impedance][cmc][stray-capacitance][measured-anchor]") {
    struct MeasuredPart { std::string partNumber; double peakFrequency; double inductanceAt10kHz; };
    const std::vector<MeasuredPart> parts = {
        {"744821039", 137246, 0.044589},   {"744821110", 331131, 0.00976392}, {"744821120", 215030, 0.0211613},
        {"744821150", 444120, 0.00500236}, {"744822110", 331131, 0.00985155}, {"744822120", 197242, 0.0214343},
        {"744823210", 226464, 0.0105858},  {"744823220", 174783, 0.023393},   {"744823305", 336899, 0.00523203},
        {"744823333", 467735, 0.00360972}, {"744824220", 128086, 0.0214685},  {"744824310", 278612, 0.00816787},
        {"744824407", 273842, 0.00692025}, {"744824433", 501187, 0.00311928}, {"744825320", 152230, 0.0202871},
        {"744825433", 113501, 0.0295728},  {"744821240", 475883, 0.00420793},
    };
    const double s4pHalfStep = std::log(std::sqrt(1.01742));

    auto peakOf = [](const Curve2D& curve) {
        auto x = curve.get_x_points();
        auto y = curve.get_y_points();
        return x[std::max_element(y.begin(), y.end()) - y.begin()];
    };
    // ln(f_model * sqrt(L_model / L_meas) / f_meas) for one part at one coating thickness.
    auto logRatio = [&](const MeasuredPart& part, double coatingThickness) {
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cmc_we_coated_anchor/" + part.partNumber + ".json");
        std::ifstream file(path);
        REQUIRE(file.good());
        auto json = nlohmann::json::parse(file);
        json["core"]["functionalDescription"]["coating"]["thickness"] = {{"nominal", coatingThickness}};
        OpenMagnetics::Magnetic magnetic(json);
        magnetic = magnetic_autocomplete(magnetic);
        REQUIRE(magnetic.get_coil().get_turns_description());
        // All 17 parts are A07, whose complex permeability is tabulated from 9935 Hz (mu'') to about
        // 1.57 MHz (mu'; mu'' reaches 14-17 MHz, the mu' gap is a MAS data gap). The coarse 1 kHz..1 GHz
        // search sweeps the part of it A07 has data for; every measured peak (113-501 kHz) is inside.
        auto [minimumMaterialFrequency, maximumMaterialFrequency] = ComplexPermeability().get_frequency_range(magnetic.get_core().resolve_material());
        double coarsePeak = peakOf(Sweeper::sweep_common_mode_impedance_over_frequency(magnetic, std::max(1e3, minimumMaterialFrequency), std::min(1e9, maximumMaterialFrequency), 400, "log"));
        double peak = peakOf(Sweeper::sweep_common_mode_impedance_over_frequency(magnetic, coarsePeak / 1.1, coarsePeak * 1.1, 401, "linear"));
        auto lowFrequency = Sweeper::sweep_common_mode_impedance_over_frequency(magnetic, 1e4, 2e4, 2, "linear");
        double modelInductance = lowFrequency.get_y_points()[0] / (2 * std::numbers::pi * lowFrequency.get_x_points()[0]);
        return std::log(peak * std::sqrt(modelInductance / part.inductanceAt10kHz) / part.peakFrequency);
    };
    auto median = [](std::vector<double> v) {
        std::sort(v.begin(), v.end());
        size_t n = v.size();
        return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
    };
    auto tolerance = [&](const std::vector<double>& v) {
        double mean = 0;
        for (double x : v) mean += x;
        mean /= static_cast<double>(v.size());
        double variance = 0;
        for (double x : v) variance += (x - mean) * (x - mean);
        double sampleDeviation = std::sqrt(variance / static_cast<double>(v.size() - 1));
        return 2.0 * 1.2533 * sampleDeviation / std::sqrt(static_cast<double>(v.size())) + s4pHalfStep;
    };

    std::vector<double> atSheetValue, uncoated;
    for (const auto& part : parts) {
        atSheetValue.push_back(logRatio(part, 0.6e-3));
        uncoated.push_back(logRatio(part, 0.0));
        UNSCOPED_INFO(part.partNumber << ": model/measured " << std::exp(atSheetValue.back()) << " at 0.6 mm, " << std::exp(uncoated.back()) << " uncoated");
    }
    double medianAtSheetValue = median(atSheetValue);
    double medianUncoated = median(uncoated);
    double toleranceAtSheetValue = tolerance(atSheetValue);
    double toleranceUncoated = tolerance(uncoated);
    UNSCOPED_INFO("median model/measured: " << std::exp(medianAtSheetValue) << " at 0.6 mm (tol " << toleranceAtSheetValue
                  << "), " << std::exp(medianUncoated) << " uncoated (tol " << toleranceUncoated << ")");
    // The documented coating bounds bracket the measurement.
    CHECK(medianAtSheetValue >= -toleranceAtSheetValue);
    CHECK(medianUncoated <= toleranceUncoated);
    // At the requirements-sheet value itself.
    CHECK(std::abs(medianAtSheetValue) <= toleranceAtSheetValue);
}

// The DM port of a two-winding choke (windings in series opposition, far ends joined) charges
// more than the inter-winding path: the turns of each winding sit at the DM ramp, so the
// turn-to-turn capacitances INSIDE each winding store energy too, and so does every turn's element
// to the core. calculate_differential_mode_capacitance must be exactly the energy method over all
// of them, C_DM = 2 W / V_port^2, with the first winding's turns at +v_i, the second's at -v_j:
//   floating core: W = sum_pairs 1/2 C_ij dV^2 + calculate_winding_pair_to_core_energy (offset 0);
//   grounded core: W = sum_pairs 1/2 C_ij dV^2 + 1/2 sum_i C_i V_i^2 (each winding's self energy
//   against a core held at 0, the sign of -v_j squaring away).
// And the DM impedance must resonate the leakage against C_DM, not against C_iw.
TEST_CASE("Test_Impedance_Differential_Mode_Capacitance_Is_The_DM_Port_Energy", "[physical-model][impedance][cmc][stray-capacitance][captot]" "[smoke-test]") {
    auto testDataPath = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "cmc_we_744822222_enriched.json");
    std::ifstream file(testDataPath);
    OpenMagnetics::Magnetic magnetic(nlohmann::json::parse(file));
    magnetic = magnetic_autocomplete(magnetic);
    auto coil = magnetic.get_coil();
    auto core = magnetic.get_core();
    if (!coil.get_turns_description()) {
        coil.wind();
    }
    auto windings = coil.get_functional_description();
    REQUIRE(windings.size() == 2);
    auto firstName = windings[0].get_name();
    auto secondName = windings[1].get_name();
    StrayCapacitance strayCapacitance(Settings::GetInstance().get_stray_capacitance_model());

    std::map<std::string, double> voltageRmsPerWinding;
    for (auto& winding : windings) {
        voltageRmsPerWinding[winding.get_name()] = 10.0 * winding.get_number_turns() / windings[0].get_number_turns();
    }
    auto voltages = StrayCapacitance::calculate_voltages_per_turn(coil, voltageRmsPerWinding).get_voltage_per_turn().value();
    auto turns = coil.get_turns_description().value();
    std::vector<double> portPotential(turns.size());
    for (size_t i = 0; i < turns.size(); ++i) {
        bool first = turns[i].get_winding() == firstName;
        portPotential[i] = first ? voltages[i] : -voltages[i];
    }
    // ABT #3675: the port is across the two start TERMINALS (each winding's full voltage); the turn centres sit half a
    // turn inside them, so their extremes are not the port voltage.
    const double portVoltage = voltageRmsPerWinding.at(firstName) + voltageRmsPerWinding.at(secondName);
    double turnToTurnEnergy = 0;
    size_t intraWindingPairs = 0;
    for (const auto& [key, capacitance] : strayCapacitance.calculate_capacitance_among_turns(coil)) {
        if (key.first < key.second) {
            turnToTurnEnergy += 0.5 * capacitance * std::pow(portPotential[key.first] - portPotential[key.second], 2);
            intraWindingPairs += turns[key.first].get_winding() == turns[key.second].get_winding();
        }
    }
    // The DM ramp puts real energy inside each winding: this is what C_iw leaves out.
    REQUIRE(intraWindingPairs > 0);
    REQUIRE(turnToTurnEnergy > 0);

    double floatingCoreEnergy = StrayCapacitance::calculate_winding_pair_to_core_energy(coil, core, firstName, secondName, voltages, 0.0);
    double floating = strayCapacitance.calculate_differential_mode_capacitance(coil, core);
    CHECK_THAT(floating, Catch::Matchers::WithinRel(2 * (turnToTurnEnergy + floatingCoreEnergy) / (portVoltage * portVoltage), 1e-9));

    CoreElectricalReference groundedReference;
    groundedReference.set_type(CoreElectricalReferenceType::GROUNDED);
    double groundedCoreEnergy = StrayCapacitance::calculate_winding_to_core_self_energy(coil, core, firstName, voltages, std::nullopt, 0.0) +
                                StrayCapacitance::calculate_winding_to_core_self_energy(coil, core, secondName, voltages, std::nullopt, 0.0);
    double grounded = strayCapacitance.calculate_differential_mode_capacitance(coil, core, std::nullopt, groundedReference);
    CHECK_THAT(grounded, Catch::Matchers::WithinRel(2 * (turnToTurnEnergy + groundedCoreEnergy) / (portVoltage * portVoltage), 1e-9));

    // The DM parameters carry C_DM (second pass at its own resonance), keep C_iw beside it, and
    // the DM impedance is the leakage branch in parallel with C_DM.
    auto parameters = OpenMagnetics::Impedance().calculate_differential_mode_parameters(magnetic, 1e6);
    double resonance = 1.0 / (2 * std::numbers::pi * std::sqrt(parameters.leakageInductance *
                                                              strayCapacitance.calculate_differential_mode_capacitance(coil, core)));
    CHECK_THAT(parameters.differentialModeCapacitance,
               Catch::Matchers::WithinRel(strayCapacitance.calculate_differential_mode_capacitance(coil, core, resonance), 1e-9));
    CHECK(parameters.differentialModeCapacitance > parameters.interWindingCapacitance);
    for (double frequency : {1e6, 3e7, 1e8}) {
        double omega = 2 * std::numbers::pi * frequency;
        std::complex<double> inductive(parameters.windingResistance, omega * parameters.leakageInductance);
        std::complex<double> capacitive(0, -1.0 / (omega * parameters.differentialModeCapacitance));
        auto expected = 1.0 / (1.0 / inductive + 1.0 / capacitive);
        CHECK_THAT(std::abs(OpenMagnetics::Impedance().differential_mode_impedance_from_parameters(parameters, frequency)),
                   Catch::Matchers::WithinRel(std::abs(expected), 1e-12));
    }
    std::cout << "744822222: C_iw " << parameters.interWindingCapacitance * 1e12 << " pF, C_DM " << parameters.differentialModeCapacitance * 1e12
              << " pF (measured DM resonance 40.27 MHz -> 1.57 pF; fit 1.97 pF)" << std::endl;
}

TEST_CASE("Test_Impedance_Common_Mode_Includes_The_Gap_Reluctance", "[physical-model][impedance][cm-gap-reluctance]") {
    // The magnetizing tank used to be N^2 mu(f) / (R_core(mu=1) + R_gap): the gap reluctance,
    // weighted by mu along with the core, vanished, and a gapped core's common-mode inductance came
    // out at its gapless value. The core and the gap are in series, L(f) = N^2/(R_core(mu=1)/mu(f) + R_gap),
    // which at low frequency is the magnetizing inductance MagnetizingInductance computes with the
    // same reluctance model.
    //
    // Tolerance, derived rather than chosen: the two differ only in the permeability -- complex
    // mu(f) at the sweep frequency against the initial permeability mu_i MagnetizingInductance
    // uses -- and in the tank's shunt capacitance. dL/L = [R_core/mu / (R_core/mu + R_gap)] dmu/mu
    // <= |mu(f) - mu_i| / mu_i, and the capacitance raises the apparent inductance by w^2 L C.
    settings.reset();
    std::vector<std::pair<std::string, json>> cases = {
        {"E 42/21/15", OpenMagneticsTesting::get_ground_gap(0.5e-3)},  // 0.5 mm ground gap
        {"T 25/15/10", json::array()},                                 // gapless toroid: no R_gap at all
    };
    for (const auto& [shapeName, gapping] : cases) {
        INFO(shapeName);
        auto magnetic = OpenMagneticsTesting::get_quick_magnetic(shapeName, gapping, {20}, 1, "N87");
        auto core = magnetic.get_core();
        auto coil = magnetic.get_coil();
        auto magnetizingInductanceOutput = MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(core, coil, nullptr);
        double magnetizingInductance = magnetizingInductanceOutput.get_magnetizing_inductance().get_nominal().value();

        auto reluctanceModel = ReluctanceModel::factory();
        double initialPermeability = reluctanceModel->get_ungapped_core_reluctance(core, 1.0) /
                                     magnetizingInductanceOutput.get_ungapped_core_reluctance().value();

        auto material = core.resolve_material();
        double frequency = ComplexPermeability().get_frequency_range(material).first;
        auto [permeabilityReal, permeabilityImaginary] = ComplexPermeability().get_complex_permeability(material, frequency);
        double angularFrequency = 2 * std::numbers::pi * frequency;

        Impedance impedance;
        auto model = impedance.build_common_mode_impedance_model(magnetic);
        auto commonModeImpedance = impedance.impedance_from_model(model, frequency);
        double commonModeInductance = commonModeImpedance.imag() / angularFrequency;

        double permeabilityDeviation = std::abs(std::complex<double>(permeabilityReal, -permeabilityImaginary) - initialPermeability) / initialPermeability;
        double capacitiveDeviation = pow(angularFrequency, 2) * magnetizingInductance * model.tanks[0].capacitance;
        INFO("f " << frequency << " Hz, L_CM " << commonModeInductance << " H, L_mag " << magnetizingInductance
             << " H, |mu(f)-mu_i|/mu_i " << permeabilityDeviation << ", w^2LC " << capacitiveDeviation);
        CHECK_THAT(commonModeInductance, Catch::Matchers::WithinRel(magnetizingInductance, permeabilityDeviation + capacitiveDeviation));
    }
}

// User report 2026-10-09: the impedance graph of a GPC 26 design refused 1 kHz with "material GPC 26
// has complex permeability data only from 10 kHz". GPC 26 has no measured mu(f): its permeability is
// Poco's frequency-factor formula, defined down to DC. The 10 kHz limit was the synthesized table's
// own grid (0.01x its roll-off anchor), not the material's. Down there mu' is the DC permeability.
TEST_CASE("Test_Complex_Permeability_Formula_Material_Reaches_Low_Frequency", "[physical-model][impedance]") {
    settings.reset();
    ComplexPermeability complexPermeabilityModel;
    auto material = Core::resolve_material(std::string("GPC 26"));
    REQUIRE(std::holds_alternative<PermeabilityPoint>(material.get_permeability().get_initial()));

    auto [minimumFrequency, maximumFrequency] = complexPermeabilityModel.get_frequency_range(material);
    CHECK(minimumFrequency <= 1.0 + 1e-9);
    auto [realAt1kHz, imaginaryAt1kHz] = complexPermeabilityModel.get_complex_permeability(material, 1000);
    CHECK_THAT(realAt1kHz, Catch::Matchers::WithinRel(InitialPermeability::get_initial_permeability(material, std::nullopt, std::nullopt, 1000.0), 0.02));
    CHECK(imaginaryAt1kHz >= 0);
    CHECK(imaginaryAt1kHz < 0.01 * realAt1kHz);

    // A material with a measured table still answers only inside its data.
    auto [tableMinimum, tableMaximum] = complexPermeabilityModel.get_frequency_range(std::string("A10"));
    CHECK(tableMinimum > 1.0);
    settings.reset();
}

// ABT #2593 (Alf, 2026-11-27): a powder whose maker publishes no mu(f) (TMSC 26, TDG, FeSiAl) gets its complex
// permeability as the median of the powders of its composition and initial permeability that have one, each scaled
// to its own mu_i: a class estimate, never one vendor's grade. Without it the impedance graph refused the part.
TEST_CASE("Test_Complex_Permeability_Of_A_Powder_Without_Frequency_Data_Is_Its_Class_Median", "[physical-model][impedance][smoke-test]") {
    settings.reset();
    auto material = Core::resolve_material(std::string("TMSC 26"));
    REQUIRE(!InitialPermeability::has_frequency_dependency(material));
    REQUIRE(!material.get_permeability().get_complex());

    auto donors = ComplexPermeability::find_powder_permeability_donors(material);
    REQUIRE(donors.size() >= 3);
    bool hasKoolMu = false;
    for (const auto& donor : donors) {
        CHECK(donor.get_material_composition() == material.get_material_composition());
        CHECK(InitialPermeability::has_frequency_dependency(donor));
        hasKoolMu = hasKoolMu || donor.get_name() == "Kool Mµ 26";
    }
    CHECK(hasKoolMu);

    ComplexPermeability complexPermeabilityModel;
    const double initialPermeability = InitialPermeability::get_initial_permeability(material);
    for (double frequency : {1e4, 1e5, 1e6}) {
        INFO(frequency << " Hz");
        auto [real, imaginary] = complexPermeabilityModel.get_complex_permeability(material, frequency);
        // The median of the scaled donors' own values (each read from its own table).
        std::vector<double> reals, imaginaries;
        for (const auto& donor : donors) {
            double ratio = initialPermeability / InitialPermeability::get_initial_permeability(donor);
            auto [donorReal, donorImaginary] = complexPermeabilityModel.get_complex_permeability(donor, frequency);
            reals.push_back(donorReal * ratio);
            imaginaries.push_back(donorImaginary * ratio);
        }
        std::sort(reals.begin(), reals.end());
        std::sort(imaginaries.begin(), imaginaries.end());
        CHECK(real >= reals.front());
        CHECK(real <= reals.back());
        CHECK(imaginary >= imaginaries.front());
        CHECK(imaginary <= imaginaries.back());
        CHECK(real > 0);
        CHECK(imaginary > 0);
    }

    // The customer's toroid now has an impedance.
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("T 120/70/40", json::parse("[]"), {38}, 1, "TMSC 26");
    auto impedance = Impedance().calculate_impedance(magnetic, 1e5);
    CHECK(std::isfinite(std::abs(impedance)));
    CHECK(std::abs(impedance) > 0);
    settings.reset();
}
