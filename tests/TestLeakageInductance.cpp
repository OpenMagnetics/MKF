#include <source_location>
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <optional>
#include <regex>
#include <set>
#include <sstream>
#include <iomanip>
#include <map>
#include <filesystem>
#include <iostream>
#include "physical_models/LeakageInductance.h"
#include "physical_models/MagnetizingInductance.h"
#include "support/Painter.h"
#include "support/Utils.h"
#include "constructive_models/Core.h"
#include "constructive_models/Coil.h"
#include "constructive_models/Wire.h"
#include "constructive_models/Mas.h"
#include "processors/Inputs.h"
#include "processors/MagneticSimulator.h"
#include "TestingUtils.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

using namespace MAS; 
using namespace OpenMagnetics;
using Catch::Matchers::WithinRel;
using Catch::Matchers::WithinAbs;

static double maximumError = 0.3;

// Reference values (ABT #1211). Until 2026-09-13 the Energy method divided the peak stored energy by
// I_rms^2 and doubled every result; the constants below were snapshots of that output. They are now
// OMFEM 2D energy-method leakage values of the SAME fixture, serialized from MKF as {"magnetic": ...}
// and run with `omfem_leakage <fixture>.json` (OMFEM 0e6ee2a tools/omfem_leakage.cpp, meshed by MVB++
// 7239be7). Round-post cores with a functional gap are solved axisymmetric: the printed L_leak_uH is
// the reference. E cores (and ungapped round posts with two outer legs) are solved Cartesian over the
// core depth, so the reference is L_leak x MLT / (2 x depth), MLT the mean MKF turn length: the same
// 2D-to-turn extrusion the Energy method applies. The tolerance stays at 30 %.
static auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
static bool plot = false;

TEST_CASE("Calculate leakage inductance for a E core with same number of turns", "[physical-model][leakage-inductance]") {
    settings.reset();
    std::vector<int64_t> numberTurns({69, 69});
    std::vector<int64_t> numberParallels({1, 1});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1]});
    std::string shapeName = "E 42/33/20";

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 25));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 25));

    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // OMFEM Cartesian 2.709 uH, MLT 65.8 mm, depth 19.6 mm (was 6.7e-6, pre-#1211 output)
    double expectedLeakageInductance = 4.548e-6;
    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    settings.reset();
}

// Leaves `value` in the stack region the next calls will use, so that a local read before it is written reads `value`.
[[gnu::noinline]] static double fill_stack_with(double value) {
    volatile double region[131072];
    for (size_t index = 0; index < 131072; ++index) {
        region[index] = value;
    }
    return region[65536];
}

TEST_CASE("The leakage operating point states its ambient temperature", "[physical-model][leakage-inductance]") {
    // ABT #1759: the leakage model builds its own unit-current operating point, and the field solution reads its
    // conditions: with parallels, the current split takes the core's permeability and the conductors' resistivity at the
    // ambient temperature. The generated OperatingConditions leaves that temperature uninitialised, so the split was solved
    // at whatever the stack held -- seven MAS examples (02 flyback, 06 LLC, 09 planar, 11 push-pull, 20, 22, 24) threw
    // MATERIAL_TEMPERATURE_OUT_OF_RANGE at a stale Curie temperature, or not, from run to run. The leakage of a design with
    // parallels must not depend on what the stack held before the call.
    settings.reset();
    std::vector<int64_t> numberTurns({42, 7});
    std::vector<int64_t> numberParallels({1, 3});
    std::string shapeName = "E 42/33/20";
    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 25));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 25));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, "3C95", OpenMagnetics::Core::create_ground_gapping(2e-5, 3));
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    std::vector<double> leakageInductances;
    for (double stale : {1e9, -1e9, 244.0}) {
        INFO("stack filled with " << stale);
        CHECK(fill_stack_with(stale) == stale);
        double leakageInductance = 0;
        REQUIRE_NOTHROW(leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, 100000).get_leakage_inductance_per_winding()[0].get_nominal().value());
        leakageInductances.push_back(leakageInductance);
    }
    CHECK(leakageInductances[0] > 0);
    CHECK(leakageInductances[1] == leakageInductances[0]);
    CHECK(leakageInductances[2] == leakageInductances[0]);
    settings.reset();
}

// ABT #1759: leakage is the conductors' field with gap fringing off, so the global fringing model -- the winding-loss
// choice -- must not enter it, and a window-boundary model there (MMF_BOUNDARY, which refuses fringing off) must not make
// leakage throw. Counter-check: hand MagneticField the global fringing model in LeakageInductance.cpp and the
// MMF_BOUNDARY leg throws.
TEST_CASE("Test_Leakage_Inductance_Ignores_The_Global_Fringing_Model", "[physical-model][leakage-inductance][mmf-boundary]") {
    settings.reset();
    std::vector<int64_t> numberTurns({30, 15});
    std::vector<int64_t> numberParallels({1, 1});
    std::string shapeName = "E 42/21/20";
    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 25));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 50));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);
    auto gapping = OpenMagnetics::Core::create_ground_gapping(0.001, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, "3C97", gapping);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    const double frequency = 100000;

    auto leakageWith = [&](std::optional<MagneticFieldStrengthFringingEffectModels> globalFringingModel) {
        settings.reset();
        if (globalFringingModel) {
            settings.set_magnetic_field_strength_fringing_effect_model(globalFringingModel.value());
        }
        auto value = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
        // Leakage leaves the global fringing switch as it found it.
        CHECK(settings.get_magnetic_field_include_fringing());
        return value;
    };
    const double byDefault = leakageWith(std::nullopt);
    CHECK(byDefault > 0);
    for (auto model : {MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY, MagneticFieldStrengthFringingEffectModels::ALBACH,
                       MagneticFieldStrengthFringingEffectModels::SULLIVAN}) {
        INFO(magic_enum::enum_name(model));
        double value = 0;
        REQUIRE_NOTHROW(value = leakageWith(model));
        CHECK(value == byDefault);
    }
    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a E core with different number of turns", "[physical-model][leakage-inductance]") {
    std::vector<int64_t> numberTurns({64, 20});
    std::vector<int64_t> numberParallels({1, 1});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1]});
    std::string shapeName = "E 42/33/20";

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 25));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 225));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // OMFEM Cartesian 6.093 uH, MLT 65.6 mm, depth 19.6 mm (was 13e-6, pre-#1211 output)
    double expectedLeakageInductance = 10.20e-6;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a E core with different number of turns and larger Litz wire", "[physical-model][leakage-inductance]") {

    std::vector<int64_t> numberTurns({16, 6});
    std::vector<int64_t> numberParallels({1, 1});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1]});
    std::string shapeName = "E 42/33/20";

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 370));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 666));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // OMFEM Cartesian 1.610 uH, MLT 70.7 mm, depth 19.6 mm (was 4e-6, pre-#1211 output)
    double expectedLeakageInductance = 2.903e-6;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    if (plot) {
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("Test_Leakage_Inductance_E_2.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
    }
    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a larger E core with different number of turns and larger Litz wire and interleaving", "[physical-model][leakage-inductance]") {

    std::vector<int64_t> numberTurns({36, 26});
    std::vector<int64_t> numberParallels({1, 1});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1]});
    std::string shapeName = "E 65/32/27";
    uint8_t interleavingLevel = 2;
    auto windingOrientation = WindingOrientation::OVERLAPPING;
    auto layersOrientation = WindingOrientation::OVERLAPPING;
    auto turnsAlignment = CoilAlignment::CENTERED;
    auto sectionsAlignment = CoilAlignment::CENTERED;

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 650));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 700));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires, windingOrientation, layersOrientation, turnsAlignment, sectionsAlignment, interleavingLevel);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // OMFEM Cartesian 3.150 uH, MLT 117.1 mm, depth 27.0 mm (was 9e-6, pre-#1211 output)
    double expectedLeakageInductance = 6.830e-6;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a PQ core with with several parallels", "[physical-model][leakage-inductance]") {

    std::vector<int64_t> numberTurns({24, 6});
    std::vector<int64_t> numberParallels({2, 4});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1]});
    std::string shapeName = "PQ 32/25";

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 75));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 225));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // OMFEM axisymmetric 4.725 uH (was 9e-6, pre-#1211 output)
    double expectedLeakageInductance = 4.725e-6;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));

    if (plot) {
        auto outFile = outputFilePath;
        outFile.append("Test_Leakage_Inductance_Parallels_No_Interleaving.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
    }

    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a PQ core with with several parallels with interleaving", "[physical-model][leakage-inductance][smoke-test]") {

    std::vector<int64_t> numberTurns({24, 6});
    std::vector<int64_t> numberParallels({2, 4});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1]});
    std::string shapeName = "PQ 32/25";
    uint8_t interleavingLevel = 2;
    auto windingOrientation = WindingOrientation::OVERLAPPING;
    auto layersOrientation = WindingOrientation::OVERLAPPING;
    auto turnsAlignment = CoilAlignment::CENTERED;
    auto sectionsAlignment = CoilAlignment::CENTERED;

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 75));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 225));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires, windingOrientation, layersOrientation, turnsAlignment, sectionsAlignment, interleavingLevel);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // OMFEM axisymmetric 2.808 uH (was 5e-6, pre-#1211 output)
    double expectedLeakageInductance = 2.808e-6;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
    auto leakageMagneticField = LeakageInductance().calculate_leakage_magnetic_field(magnetic, frequency);
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    if (plot) {
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("Test_Leakage_Inductance_Parallels_Interleaving.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic_field(OperatingPoint(), magnetic, 1, leakageMagneticField);
        painter.paint_core(magnetic);
        painter.paint_core(magnetic);
        // painter.paint_coil_sections(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
    }

    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a ETD core", "[physical-model][leakage-inductance]") {

    std::vector<int64_t> numberTurns({60, 59});
    std::vector<int64_t> numberParallels({1, 1});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1]});
    std::string shapeName = "ETD 39";

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.000071, 135));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.000071, 69));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // OMFEM axisymmetric 18.90 uH (was 40e-6, pre-#1211 output)
    double expectedLeakageInductance = 18.90e-6;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a PQ core with contiguous winding orientation", "[physical-model][leakage-inductance][smoke-test]") {
    settings.set_coil_try_rewind(false);
    std::vector<int64_t> numberTurns({27, 3});
    std::vector<int64_t> numberParallels({1, 1});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1]});
    std::string shapeName = "PQ 26/25";
    auto windingOrientation = WindingOrientation::CONTIGUOUS;
    auto layersOrientation = WindingOrientation::OVERLAPPING;
    auto turnsAlignment = CoilAlignment::INNER_OR_TOP;
    auto sectionsAlignment = CoilAlignment::SPREAD;

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.000073, 60));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.000055, 370));

    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires, windingOrientation, layersOrientation, turnsAlignment, sectionsAlignment);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);

    OpenMagnetics::Magnetic magnetic;

    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // OMFEM axisymmetric 74.98 uH (was 86e-6, pre-#1211 output)
    double expectedLeakageInductance = 74.98e-6;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();

    {
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("Leakage_Inductance_Failing_Test.json");
        OpenMagnetics::to_file(outFile, magnetic);
    }
    if (plot) {
        auto outFile = outputFilePath;
        outFile.append("Test_Leakage_Inductance_PQ_26_0.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);

        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
    }
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a PQ core with overlapping winding orientation and large Litz wires", "[physical-model][leakage-inductance][smoke-test]") {
    settings.set_leakage_inductance_grid_precision_level_wound(2);
    std::vector<int64_t> numberTurns({20, 2});
    std::vector<int64_t> numberParallels({1, 3});
    std::vector<double> turnsRatios({10});
    std::string shapeName = "PQ 40/40";

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 800));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 1000));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // OMFEM axisymmetric 4.693 uH (was 9.9e-6, pre-#1211 output)
    double expectedLeakageInductance = 4.693e-6;
    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a PQ core with contiguous winding orientation and large Litz wires", "[physical-model][leakage-inductance]") {
    double localMaximumError = 0.4;
    settings.set_coil_try_rewind(false);
    std::vector<int64_t> numberTurns({20, 2});
    std::vector<int64_t> numberParallels({1, 3});
    std::vector<double> turnsRatios({10});
    std::string shapeName = "PQ 40/40";
    auto windingOrientation = WindingOrientation::CONTIGUOUS;
    auto layersOrientation = WindingOrientation::OVERLAPPING;
    auto turnsAlignment = CoilAlignment::INNER_OR_TOP;
    auto sectionsAlignment = CoilAlignment::SPREAD;

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 800));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 1000));

    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires, windingOrientation, layersOrientation, turnsAlignment, sectionsAlignment);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // OMFEM axisymmetric 47.63 uH; the old 52e-6 was within 10 % of it and is replaced by the reference
    double expectedLeakageInductance = 47.63e-6;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();

    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, localMaximumError));
    {
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("Leakage_Inductance_Failing_Test.json");
        OpenMagnetics::to_file(outFile, magnetic);
    }
    settings.reset();
}

TEST_CASE("Calculate leakage inductance for an E core with three windings", "[physical-model][leakage-inductance]") {
    // OpenMagnetics::Logger::getInstance().setLevel(OpenMagnetics::LogLevel::DEBUG);
    settings.reset();
    // settings.set_coil_wind_even_if_not_fit(true);
    std::vector<int64_t> numberTurns({50, 100, 25});
    std::vector<int64_t> numberParallels({1, 1, 1});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1], double(numberTurns[0]) / numberTurns[2]});
    std::string shapeName = "E 42/21/15";

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 200));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 200));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 200));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    double frequency = 100000;

    auto leakageInductance_01 = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 0, 1).get_leakage_inductance_per_winding()[0].get_nominal().value();
    auto leakageInductance_10 = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 1, 0).get_leakage_inductance_per_winding()[0].get_nominal().value();

    CHECK_THAT(leakageInductance_01, WithinRel(leakageInductance_10 * pow(double(numberTurns[0]) / numberTurns[1], 2), 0.01));

    auto leakageInductance_02 = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 0, 2).get_leakage_inductance_per_winding()[0].get_nominal().value();
    auto leakageInductance_20 = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 2, 0).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance_02, WithinRel(leakageInductance_20 * pow(double(numberTurns[0]) / numberTurns[2], 2), 0.01));

    auto leakageInductance_12 = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 1, 2).get_leakage_inductance_per_winding()[0].get_nominal().value();
    auto leakageInductance_21 = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 2, 1).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance_12, WithinRel(leakageInductance_21 * pow(double(numberTurns[1]) / numberTurns[2], 2), 0.01));
    if (plot) {
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("Test_Leakage_Inductance_T_1.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_bobbin(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
    }
    settings.reset();
}

TEST_CASE("Calculate leakage inductance for toroidal cores with contiguous sections", "[physical-model][leakage-inductance][toroidal]") {
    settings.reset();
    clear_databases();
    settings.set_coil_try_rewind(false);
    std::vector<int64_t> numberTurns({10, 200});
    std::vector<int64_t> numberParallels({1, 1});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1]});
    std::string shapeName = "T 48/28/16";
    auto windingOrientation = WindingOrientation::CONTIGUOUS;
    auto layersOrientation = WindingOrientation::OVERLAPPING;
    auto turnsAlignment = CoilAlignment::CENTERED;
    auto sectionsAlignment = CoilAlignment::SPREAD;

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::find_wire_by_name("Round 1.00 - Grade 1"));
    wires.push_back(OpenMagnetics::find_wire_by_name("Round 0.80 - Grade 1"));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires, windingOrientation, layersOrientation, turnsAlignment, sectionsAlignment);

    std::string coreMaterial = "3C97";
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial);

    std::vector<double> proportionPerWinding = {16.185 / (222.42 + 16.185), 222.42 / (222.42 + 16.185)};
    std::vector<size_t> pattern = {0, 1};
    coil.wind(proportionPerWinding, pattern);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // Re-pinned 2026-07-28 (ABT #320, user-approved). The previous 0.02514 carried
    // "TODO: verify against FEM simulation" and had never been checked; it was a snapshot of
    // the toroidal mesh BEFORE the current-direction fix, which entered both crossings of a
    // toroidal turn with the same sign. That left ~2*N*I of uncancelled current in the
    // modelling plane and a spurious field OUTSIDE the core (a toroid has none), inflating the
    // leakage energy integral.
    //
    // Sanity check on the new value: leakage is referred to the SOURCE winding, here winding 1
    // (200 turns), whose self-inductance is mu0*mu_r*N^2*Ae/le = 222 mH for T 48/28/16
    // (Ae = 160 mm2, le = 119.4 mm, mu_r = 3300). The old pin is 11.3% of that; the new value is
    // 0.82%. Contiguous two-sector toroidal windings are the common-mode-choke topology, for
    // which vendor datasheets quote stray/leakage inductance at 0.5-2% of L_CM — the new value
    // sits inside that band, the old one well above it.
    // ABT #1211: halved with the rest of the Energy method (old pin 1.81288e-3 / (2 a^2), a = 0.99598 the unit
    // sinusoid's fundamental amplitude). No independent 2D reference exists for a contiguous toroid; this remains
    // an MKF characterization value. 0.43 % of the 222 mH self-inductance.
    // ABT #1240: 0.9138e-3 -> 0.94808e-3 (+3.7 %), the field inside the round wires (it was zeroed) now stores
    // its energy; the toroid grid and Kelvin images are unchanged.
    // 2026-09-30: 0.94808e-3 -> 4.8260e-3. The toroid grid is replaced by the exact per-region ring-plane
    // solution plus the 3-D correction (LeakageInductance.h, "Toroidal cores"); the old model read 0.10x the
    // measured differential-mode inductance across 225 WE common-mode chokes. Check on the new value: winding 0
    // is concentrated in 14 degrees against winding 1 spread over the whole ring, so the MMF is a sawtooth of
    // 200 A-turns whose harmonics |S_m| stay near 200 up to m ~ 2 pi / 14 deg; (2 mu0 / pi) * 200^2 * sum 1/m gives
    // about 0.12 H/m, and the model's ring-plane part is 0.096 H/m (x 31 mm half turn = 3.0 mH), plus a 1.85 mH
    // 3-D correction (large here because the low harmonics dominate). 2.2 % of the 222 mH self-inductance.
    double expectedLeakageInductance = 4.8260e-3;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 1, 0).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    if (plot) {
        settings.set_painter_mode(PainterModes::QUIVER);
        auto leakageMagneticField = LeakageInductance().calculate_leakage_magnetic_field(magnetic, frequency, 0, 1);

        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("Test_Leakage_Inductance_T_0.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic_field(OperatingPoint(), magnetic, 1, leakageMagneticField);
        painter.paint_core(magnetic);
        painter.paint_core(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
    }


    settings.reset();
}

TEST_CASE("Calculate leakage inductance for toroidal cores with contiguous sections with few turns", "[physical-model][leakage-inductance][toroidal]") {
    settings.reset();
    settings.set_coil_try_rewind(false);
    clear_databases();
    std::vector<int64_t> numberTurns({10, 5});
    std::vector<int64_t> numberParallels({1, 1});
    std::vector<double> turnsRatios({double(numberTurns[0]) / numberTurns[1]});
    std::string shapeName = "T 48/28/16";
    auto windingOrientation = WindingOrientation::CONTIGUOUS;
    auto layersOrientation = WindingOrientation::OVERLAPPING;
    auto turnsAlignment = CoilAlignment::CENTERED;
    auto sectionsAlignment = CoilAlignment::SPREAD;

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_rectangular_wire(0.0038, 0.002));
    wires.push_back(OpenMagnetics::Wire::create_quick_rectangular_wire(0.0038, 0.001));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires, windingOrientation, layersOrientation, turnsAlignment, sectionsAlignment);

    std::string coreMaterial = "3C97";
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;
    // Re-pinned 2026-07-28 (ABT #320, user-approved) — same cause as the sibling test above:
    // the previous 3.652e-5 was an unverified snapshot ("TODO: verify against FEM simulation")
    // of the toroidal mesh before the current-direction fix.
    //
    // Here leakage is referred to winding 0 (10 turns), self-inductance 0.556 mH. The old pin is
    // 6.6% of that, the new value 1.13% — again inside the 0.5-2% band vendors quote for the
    // contiguous two-sector (common-mode-choke) toroidal topology.
    // ABT #1211: halved as above (6.27273e-6 / (2 a^2)); characterization value, no independent reference. 0.58 %.
    // ABT #1240: 3.1617e-6 -> 3.2288e-6 (+2.1 %), the in-wire field as in the sibling test.
    // 2026-09-30: 3.2288e-6 -> 1.6359e-5, the toroidal model of the sibling test above. Winding 0 spans 108 degrees
    // and winding 1 (5 turns at twice the current) only 24 degrees, so the MMF is far from balanced along the ring:
    // ring-plane 0.28 mH/m x 34 mm = 9.4 uH plus a 7.0 uH 3-D correction. 2.9 % of the 0.556 mH self-inductance.
    double expectedLeakageInductance = 1.6359e-5;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 0, 1).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    if (plot) {
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("Test_Leakage_Inductance_T_1.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_core(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
    }


    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a complex planar magnetic", "[physical-model][leakage-inductance][planar]") {
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "leakage_inductance_planar.json");
    OpenMagnetics::Mas mas;
    OpenMagnetics::from_file(path.string(), mas);
    auto magnetic = mas.get_magnetic();

    double frequency = 100000;
    // OMFEM axisymmetric 1.174 uH, Primary/Secondary only (omfem_leakage drives every winding it is not told
    // about, so the Tertiary was removed from the fixture; it carries no current here). Was 1.4e-6.
    double expectedLeakageInductance = 1.174e-6;
    // settings.set_magnetic_field_number_points_x(100);
    // settings.set_magnetic_field_number_points_y(100);
    std::vector<double> turnsRatios = magnetic.get_turns_ratios();

    auto operatingPoint = OpenMagnetics::Inputs::create_operating_point_with_sinusoidal_current_mask(frequency, 0.001, 25, turnsRatios, {sqrt(2), sqrt(2), 0});
    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 0, 1).get_leakage_inductance_per_winding()[0].get_nominal().value();
    // auto leakageMagneticField = LeakageInductance().calculate_leakage_magnetic_field(magnetic, frequency, 0, 1);
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));
    if (plot) {
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        settings.set_painter_include_fringing(false);
        settings.set_painter_mode(PainterModes::CONTOUR);
        outFile.append("Test_Leakage_Inductance_Planar.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic_field(operatingPoint, magnetic);
        painter.paint_core(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
    }


    settings.reset();
}

TEST_CASE("Checks that increasing insulation between layers keeps leakage inductance consistent", "[physical-model][leakage-inductance][planar][bug][smoke-test]") {
    settings.set_leakage_inductance_grid_auto_scaling(true);
    settings.set_coil_maximum_layers_planar(60);
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "bug_unstable_leakage.json");
    OpenMagnetics::Mas mas;
    OpenMagnetics::from_file(path.string(), mas);
    auto magnetic = mas.get_magnetic();

    double frequency = 100000;

    std::vector<double> turnsRatios = magnetic.get_turns_ratios();

    double previousLeakageInductance = 0;
    for (size_t index = 0; index < 10; ++index) {

        std::map<std::pair<size_t, size_t>, double> insulationThickness;
        insulationThickness[{0, 0}] = 20e-6 + index * 20e-6;
        insulationThickness[{0, 1}] = 20e-6 + index * 20e-6;
        insulationThickness[{1, 0}] = 20e-6 + index * 20e-6;
        insulationThickness[{1, 1}] = 20e-6 + index * 20e-6;
        magnetic.get_mutable_coil().wind_planar({1,1,0,0,0,1,1,0,0,1,1,0,0,0,1,1}, 100e-6, {}, insulationThickness, 200e-6);

        auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 0, 1).get_leakage_inductance_per_winding()[0].get_nominal().value();

        CHECK(previousLeakageInductance < leakageInductance);
        previousLeakageInductance = leakageInductance;
    }

    if (plot) {
        auto operatingPoint = OpenMagnetics::Inputs::create_operating_point_with_sinusoidal_current_mask(frequency, 0.001, 25, turnsRatios, {sqrt(2), sqrt(2), 0});
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        settings.set_painter_include_fringing(false);
        settings.set_painter_mode(PainterModes::CONTOUR);
        outFile.append("Test_Leakage_Inductance_Planar_Bug_Insulation.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);
        painter.paint_magnetic_field(operatingPoint, magnetic);
        painter.paint_core(magnetic);
        // painter.paint_coil_sections(magnetic);
        painter.paint_coil_turns(magnetic);
        painter.export_svg();
    }


    settings.reset();
}

TEST_CASE("Benchmarks leakage inductance calculation in planar", "[!benchmark]") {
    BENCHMARK_ADVANCED("measures computation time")(Catch::Benchmark::Chronometer meter) {

        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "leakage_inductance_planar.json");
        OpenMagnetics::Mas mas;
        OpenMagnetics::from_file(path.string(), mas);
        auto magnetic = mas.get_magnetic();
        double frequency = 100000;

        meter.measure([&magnetic, &frequency] { return LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 0, 1).get_leakage_inductance_per_winding(); });
    };
}

TEST_CASE("Calculate leakage inductance for a planar magnetic from the web", "[physical-model][leakage-inductance][planar][bug]") {
    auto json_path_631 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "calculate_leakage_inductance_for_a_planar_magnetic_from_the_web_631.json");
    std::ifstream json_file_631(json_path_631);
    OpenMagnetics::Magnetic magnetic(json::parse(json_file_631));

    double frequency = 150000;
    // OMFEM axisymmetric 1.174 uH, Primary/Secondary only (omfem_leakage drives every winding it is not told
    // about, so the Tertiary was removed from the fixture; it carries no current here). Was 1.4e-6.
    double expectedLeakageInductance = 1.174e-6;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 0, 1).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));

    settings.reset();
}

TEST_CASE("Calculate leakage inductance for a planar magnetic from the web 2", "[physical-model][leakage-inductance][planar][bug]") {
    auto json_path_643 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "calculate_leakage_inductance_for_a_planar_magnetic_from_the_web_2_643.json");
    std::ifstream json_file_643(json_path_643);
    OpenMagnetics::Magnetic magnetic(json::parse(json_file_643));
    auto json_path_644 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "calculate_leakage_inductance_for_a_planar_magnetic_from_the_web_2_644.json");
    std::ifstream json_file_644(json_path_644);
    OpenMagnetics::Inputs inputs(json::parse(json_file_644));

    // OMFEM axisymmetric 1.174 uH, Primary/Secondary only (omfem_leakage drives every winding it is not told
    // about, so the Tertiary was removed from the fixture; it carries no current here). Was 1.4e-6.
    double expectedLeakageInductance = 1.174e-6;

    OpenMagnetics::MagneticSimulator magneticSimulator;
    auto mas = magneticSimulator.simulate(inputs, magnetic);
    // Winding-indexed array with 0 at the primary slot: the first secondary is index 1.
    auto leakageInductance = resolve_dimensional_values(mas.get_outputs()[0].get_inductance()->get_leakage_inductance()->get_leakage_inductance_per_winding()[1]);
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));

    {
        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("Leakage_Inductance_Failing_Test_2.json");
        OpenMagnetics::to_file(outFile, magnetic);
    }

    settings.reset();
}


TEST_CASE("Calculate leakage inductance for a simple planar magnetic", "[physical-model][leakage-inductance][planar]") {
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "simplest_leakage_inductance_planar.json");
    OpenMagnetics::Mas mas;
    OpenMagnetics::from_file(path.string(), mas);
    auto magnetic = mas.get_magnetic();

    double frequency = 100000;
    // OMFEM axisymmetric 1.546 nH (was 2e-9, pre-#1211 output)
    double expectedLeakageInductance = 1.546e-9;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 0, 1).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));



    settings.reset();
}


TEST_CASE("Calculate leakage inductance for a planar magnetic from the web 3", "[physical-model][leakage-inductance][planar]") {
    auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "OM Oyang paper example.json");
    OpenMagnetics::Mas mas;
    OpenMagnetics::from_file(path.string(), mas);
    auto magnetic = mas.get_magnetic();

    double frequency = 100000;
    // Kept at 1.5e-6: OMFEM Cartesian 0.5877 uH, MLT 98.3 mm, depth 20 mm gives 1.445 uH, within 4 % of it.
    // MKF read 0.77 uH here after ABT #1211 (the old 1.53 uH agreed only because the doubled normalisation cancelled
    // a planar field under-estimate). ABT #1240 (copper in the grid, true track currents with images) gives 1.51 uH.
    double expectedLeakageInductance = 1.5e-6;

    auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 0, 1).get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK_THAT(leakageInductance, WithinRel(expectedLeakageInductance, maximumError));


    settings.reset();
}

// ============================================================================
// MODEL COMPARISON STUDY - Compare all H-field models for leakage inductance
// ============================================================================

struct LeakageTestCase {
    std::string name;
    std::string shapeName;
    std::vector<int64_t> numberTurns;
    std::vector<int64_t> numberParallels;
    int strandDiameter;  // in microns
    std::vector<int> numberStrands;
    double frequency;
    double expectedLeakageInductance;
};

TEST_CASE("Leakage inductance H-field model comparison study", "[physical-model][leakage-inductance][model-comparison][heavy]") {
    settings.reset();
    
    std::vector<LeakageTestCase> testCases = {
        // OMFEM references (see the top of this file); the E65 12:6 and PQ40 10:10 values are unreferenced.
        {"E42 16:6 Litz", "E 42/33/20", {16, 6}, {1, 1}, 50, {370, 666}, 100000, 2.903e-6},
        {"E42 69:69 Litz", "E 42/33/20", {69, 69}, {1, 1}, 50, {25, 25}, 100000, 4.548e-6},
        {"E42 64:20 Litz", "E 42/33/20", {64, 20}, {1, 1}, 50, {25, 225}, 100000, 10.20e-6},
        {"E65 12:6 Litz", "E 65/32/27", {12, 6}, {1, 1}, 50, {450, 450}, 100000, 9e-6},
        {"PQ40 10:10 Litz x2par", "PQ 40/40", {10, 10}, {2, 2}, 100, {150, 150}, 100000, 5e-6},
    };

    std::vector<std::pair<MagneticFieldStrengthModels, std::string>> models = {
        {MagneticFieldStrengthModels::BINNS_LAWRENSON, "BINNS_LAWRENSON"},
        {MagneticFieldStrengthModels::LAMMERANER, "LAMMERANER"},
        {MagneticFieldStrengthModels::ALBACH, "ALBACH"},
    };

    std::cout << "\n====================================================================================" << std::endl;
    std::cout << "                   LEAKAGE INDUCTANCE H-FIELD MODEL COMPARISON" << std::endl;
    std::cout << "====================================================================================" << std::endl;
    std::cout << std::setw(25) << "Test Case" << " | " << std::setw(10) << "Expected" << " | ";
    for (auto& [model, modelName] : models) {
        std::cout << std::setw(18) << modelName << " | ";
    }
    std::cout << std::endl;
    std::cout << std::string(25 + 3 + 10 + 3 + models.size() * 21, '-') << std::endl;

    // Track errors per model
    std::map<std::string, std::vector<double>> errorsPerModel;

    for (auto& tc : testCases) {
        std::vector<OpenMagnetics::Wire> wires;
        for (size_t i = 0; i < tc.numberTurns.size(); ++i) {
            wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(tc.strandDiameter * 1e-6, tc.numberStrands[i]));
        }
        auto coil = OpenMagnetics::Coil::create_quick_coil(tc.shapeName, tc.numberTurns, tc.numberParallels, wires);

        std::string coreMaterial = "3C97";
        auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
        auto core = OpenMagnetics::Core::create_quick_core(tc.shapeName, coreMaterial, gapping);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        std::cout << std::setw(25) << tc.name << " | " 
                  << std::setw(8) << std::fixed << std::setprecision(1) << (tc.expectedLeakageInductance * 1e6) << " µH | ";

        for (auto& [model, modelName] : models) {
            settings.set_magnetic_field_strength_model(model);
            
            try {
                auto leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, tc.frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
                double error = (leakageInductance - tc.expectedLeakageInductance) / tc.expectedLeakageInductance * 100;
                errorsPerModel[modelName].push_back(fabs(error));

                // Every H-field model must produce a finite positive leakage inductance.
                INFO(tc.name << " / " << modelName);
                CHECK(std::isfinite(leakageInductance));
                CHECK(leakageInductance > 0);

                std::string errorStr = (error > 0 ? "+" : "") + std::to_string(static_cast<int>(error)) + "%";
                std::cout << std::setw(8) << std::fixed << std::setprecision(1) << (leakageInductance * 1e6)
                          << " µH (" << std::setw(5) << errorStr << ") | ";
            } catch (const std::exception& e) {
                std::cout << std::setw(18) << "ERROR" << " | ";
                FAIL_CHECK(tc.name << " / " << modelName << " threw: " << e.what());
            }
        }
        std::cout << std::endl;
    }

    std::cout << std::string(25 + 3 + 10 + 3 + models.size() * 21, '-') << std::endl;
    std::cout << std::setw(25) << "Average |Error|" << " | " << std::setw(10) << "" << " | ";
    for (auto& [model, modelName] : models) {
        if (errorsPerModel[modelName].size() > 0) {
            double avg = 0;
            for (auto e : errorsPerModel[modelName]) avg += e;
            avg /= errorsPerModel[modelName].size();
            std::cout << std::setw(18) << std::fixed << std::setprecision(1) << avg << "% | ";
        }
    }
    std::cout << std::endl;
    std::cout << "====================================================================================\n" << std::endl;

    settings.reset();
}

TEST_CASE("Leakage inductance matrix is symmetric and reproduces pairwise leakage", "[physical-model][leakage-inductance][multi-winding]") {
    // The full N×N leakage inductance matrix Λ is assembled from the energy quadratic form.
    // It must be (1) symmetric, (2) positive on the diagonal, and (3) consistent with the
    // validated pairwise calculate_leakage_inductance: for an ampere-turn-balanced pair
    // (winding 0 sourcing, winding k returning with ratio r=N0/Nk), the short-circuit leakage
    // referred to winding 0 is  Λ00 + r²·Λkk − 2r·Λ0k,  which must equal calculate_leakage_inductance(0,k).
    settings.reset();
    std::vector<int64_t> numberTurns({50, 100, 25});
    std::vector<int64_t> numberParallels({1, 1, 1});
    std::string shapeName = "E 42/21/15";

    std::vector<OpenMagnetics::Wire> wires;
    for (int i = 0; i < 3; ++i) wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 200));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, "3C97", gapping);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    double frequency = 100000;

    LeakageInductance li;
    auto leakageMatrix = li.calculate_leakage_inductance_matrix(magnetic, frequency);

    REQUIRE(leakageMatrix.size() == 3);
    for (auto& row : leakageMatrix) REQUIRE(row.size() == 3);

    // (1) symmetry and (2) positive diagonal
    for (size_t i = 0; i < 3; ++i) {
        CHECK(leakageMatrix[i][i] > 0);
        for (size_t j = i + 1; j < 3; ++j) {
            CHECK_THAT(leakageMatrix[i][j], WithinRel(leakageMatrix[j][i], 1e-9));
        }
    }

    // (3) reproduce the validated pairwise leakage for EVERY balanced pair (a,b) — including
    // pairs that do not involve winding 0. This last point matters: the pairwise solver used to
    // mis-compute the leakage between two non-reference windings (its default current-direction
    // vector made their ampere-turns ADD instead of oppose), which a 0-pair-only check missed.
    for (size_t a = 0; a < 3; ++a) {
        for (size_t b = a + 1; b < 3; ++b) {
            double r = double(numberTurns[a]) / double(numberTurns[b]);
            double fromMatrix = leakageMatrix[a][a] + r * r * leakageMatrix[b][b] - 2.0 * r * leakageMatrix[a][b];
            double pairwise = li.calculate_leakage_inductance(magnetic, frequency, a, b).get_leakage_inductance_per_winding()[0].get_nominal().value();
            CHECK_THAT(fromMatrix, WithinRel(pairwise, 0.02));
        }
    }

    settings.reset();
}
TEST_CASE("MagneticSimulator leakage output is winding-indexed with a zero primary slot", "[physical-model][leakage-inductance]") {
    // Regression for web bug reports 125/134/139 (ABT #198): MagneticSimulator used to emit a
    // secondaries-only (N-1) array into outputs.leakageInductance while the public
    // calculate_leakage_inductance API emits a winding-indexed N array with 0 at the primary
    // slot. Consumers reading the MAS field could not tell the shapes apart and displayed the
    // primary's 0 as the secondary's leakage. Both producers must emit the same N-shape.
    settings.reset();
    std::vector<int64_t> numberTurns({64, 20});
    std::vector<int64_t> numberParallels({1, 1});
    std::string shapeName = "E 42/33/20";

    std::vector<OpenMagnetics::Wire> wires;
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 25));
    wires.push_back(OpenMagnetics::Wire::create_quick_litz_wire(0.00005, 225));
    auto coil = OpenMagnetics::Coil::create_quick_coil(shapeName, numberTurns, numberParallels, wires);

    std::string coreMaterial = "3C97";
    auto gapping = OpenMagnetics::Core::create_ground_gapping(2e-5, 3);
    auto core = OpenMagnetics::Core::create_quick_core(shapeName, coreMaterial, gapping);
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);

    double frequency = 100000;

    auto simulatorPerWinding = MagneticSimulator::calculate_leakage_inductance(magnetic, frequency).get_leakage_inductance_per_winding();
    REQUIRE(simulatorPerWinding.size() == 2);
    REQUIRE(simulatorPerWinding[0].get_nominal());
    CHECK(simulatorPerWinding[0].get_nominal().value() == 0.0);

    auto pairwise = LeakageInductance().calculate_leakage_inductance(magnetic, frequency, 0, 1).get_leakage_inductance_per_winding()[0].get_nominal().value();
    REQUIRE(simulatorPerWinding[1].get_nominal());
    CHECK_THAT(simulatorPerWinding[1].get_nominal().value(), WithinRel(pairwise, 1e-9));
    settings.reset();
}

// ABT #366: shielded drum (drumRing). A bifilar two-winding coil in the drum groove must run
// the leakage pipeline end-to-end: finite, positive, and far below the magnetizing inductance
// (same window, tightly coupled).
TEST_CASE("Test_Leakage_Inductance_Drum_Ring_Smoke", "[physical-model][leakage-inductance][drum-ring]") {
    settings.reset();
    clear_databases();
    auto core = OpenMagneticsTesting::get_quick_core("DR 2.3 + SRI 3.0", json::array(), 1, "3C90");
    json coilJson;
    coilJson["bobbin"] = "Dummy";
    coilJson["functionalDescription"] = json::array();
    for (size_t windingIndex = 0; windingIndex < 2; ++windingIndex) {
        json winding;
        winding["name"] = "winding " + std::to_string(windingIndex);
        winding["numberTurns"] = 4;
        winding["numberParallels"] = 1;
        winding["isolationSide"] = windingIndex == 0 ? "primary" : "secondary";
        winding["wire"] = "Round 0.1 - Grade 1";
        coilJson["functionalDescription"].push_back(winding);
    }
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
    auto completed = OpenMagnetics::magnetic_autocomplete(magnetic);
    REQUIRE(completed.get_coil().get_turns_description().has_value());

    double frequency = 100000;
    auto leakageInductance = LeakageInductance()
        .calculate_leakage_inductance(completed, frequency)
        .get_leakage_inductance_per_winding()[0].get_nominal().value();
    CHECK(std::isfinite(leakageInductance));
    CHECK(leakageInductance > 0);

    MagnetizingInductance magnetizingInductanceModel("ZHANG");
    double magnetizingInductance = magnetizingInductanceModel
        .calculate_inductance_from_number_turns_and_gapping(completed.get_core(), completed.get_coil())
        .get_magnetizing_inductance().get_nominal().value();
    CHECK(leakageInductance < magnetizingInductance);
    settings.reset();
}

// ABT #366/#362/#357: leakage across ALL FOUR new families. A bifilar two-winding coil in each
// family's window must run the leakage pipeline end-to-end and stay far below the magnetizing
// inductance (both windings share one window, so coupling is tight). Physical relation rather
// than a pinned value: no published leakage data exists for these geometries.
TEST_CASE("Test_Leakage_Inductance_New_Core_Families",
          "[physical-model][leakage-inductance][drum][drum-ring][drum-semishielded][molded]") {
    settings.reset();
    clear_databases();

    auto buildCustomCore = [](json shapeJson, const std::string& coreType, json coating,
                              const std::string& materialName) {
        json coreJson;
        coreJson["functionalDescription"] = {
            {"type", coreType}, {"material", materialName}, {"shape", shapeJson},
            {"gapping", json::array()}, {"numberStacks", 1}};
        if (!coating.is_null()) {
            coreJson["functionalDescription"]["coating"] = coating;
        }
        OpenMagnetics::Core core(coreJson);
        core.process_data();
        core.process_gap();
        return core;
    };
    json drumDimensions = {
        {"A", {{"nominal", 0.0038}}}, {"B", {{"nominal", 0.0018}}}, {"C", {{"nominal", 0.0015}}},
        {"D", {{"nominal", 0.0004}}}, {"E", {{"nominal", 0.0010}}}, {"F", {{"nominal", 0.0004}}}};
    json semishieldedDimensions = drumDimensions;
    semishieldedDimensions["J"] = {{"nominal", 0.0040}};
    semishieldedDimensions["K"] = {{"nominal", 0.0040}};
    semishieldedDimensions["L"] = {{"nominal", 0.0018}};

    std::vector<std::pair<std::string, OpenMagnetics::Core>> cores;
    cores.emplace_back("drum", OpenMagneticsTesting::get_quick_core("DRH-14X20-4C", json::array(), 1, "3C90"));
    cores.emplace_back("drumRing", OpenMagneticsTesting::get_quick_core("DR 2.3 + SRI 3.0", json::array(), 1, "3C90"));
    cores.emplace_back("drumSemishielded", buildCustomCore(
        {{"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "drumSemishielded"},
         {"aliases", json::array()}, {"name", "LQS-like 4018"}, {"dimensions", semishieldedDimensions}},
        "pieceAndPlate", {{"type", "magneticEpoxy"}, {"thickness", {{"nominal", 0.0001}}}, {"material", "Kool M\u00b5 26"}}, "3C90"));
    cores.emplace_back("molded", buildCustomCore(
        {{"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "molded"},
         {"aliases", json::array()}, {"name", "MAPI-like 4020"},
         {"dimensions", {
             {"A", {{"nominal", 0.0041}}}, {"B", {{"nominal", 0.0021}}}, {"C", {{"nominal", 0.0041}}},
             {"D", {{"nominal", 0.0014}}}, {"E", {{"nominal", 0.0030}}}, {"F", {{"nominal", 0.0012}}}}}},
        "closedShape", json(), "Kool M\u00b5 26"));

    double frequency = 100000;
    MagnetizingInductance magnetizingInductanceModel("ZHANG");
    for (auto& [label, core] : cores) {
        json coilJson;
        coilJson["bobbin"] = "Dummy";
        coilJson["functionalDescription"] = json::array();
        for (size_t windingIndex = 0; windingIndex < 2; ++windingIndex) {
            coilJson["functionalDescription"].push_back({
                {"name", "winding " + std::to_string(windingIndex)}, {"numberTurns", 4},
                {"numberParallels", 1},
                {"isolationSide", windingIndex == 0 ? "primary" : "secondary"},
                {"wire", "Round 0.1 - Grade 1"}});
        }
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
        auto completed = OpenMagnetics::magnetic_autocomplete(magnetic);
        REQUIRE(completed.get_coil().get_turns_description().has_value());

        double leakageInductance = LeakageInductance()
            .calculate_leakage_inductance(completed, frequency)
            .get_leakage_inductance_per_winding()[0].get_nominal().value();
        double magnetizingInductance = magnetizingInductanceModel
            .calculate_inductance_from_number_turns_and_gapping(completed.get_core(), completed.get_coil())
            .get_magnetizing_inductance().get_nominal().value();
        UNSCOPED_INFO(label << ": leakage " << leakageInductance * 1e9 << " nH vs magnetizing "
                      << magnetizingInductance * 1e9 << " nH");
        CHECK(std::isfinite(leakageInductance));
        CHECK(leakageInductance > 0);
        // "Leakage << magnetizing" is NOT universal — it assumes a magnetic circuit strong
        // enough to dominate the air paths between windings. Measured here: it holds for the
        // high-permeability CLOSED circuits (drumRing 139 nH vs 474 nH; drumSemishielded 215 nH
        // vs 1164 nH) and FAILS for the two weak circuits, correctly: a bare drum returns
        // through air (4382 nH vs 799 nH) and a molded body is a mu~26 composite (282 nH vs
        // 159 nH). With so little core to funnel the flux, the inter-winding path is no longer
        // the poor relation — coupling really is loose in these parts. Asserting the relation
        // for all four would have pinned a falsehood.
        if (label == "drumRing" || label == "drumSemishielded") {
            CHECK(leakageInductance < magnetizingInductance);
        }
    }
    settings.reset();
}

// ABT #1211: the Energy method against OMFEM 2D energy-method leakage on the same geometry. The field model
// drives the turns with the PEAK current harmonic, so L = 2 W / I_peak^2; the method used I_rms^2 and read
// twice these references (38.7 uH and 6.32 uH). Fixtures are MKF-serialized magnetics; reference commands:
//   omfem_leakage tests/testData/leakage_omfem_reference_etd39_60_59.json
//     -> {"N_p":60,"N_s":59,"L_leak_uH":18.9}      (round post, subtractive gap: axisymmetric, direct)
//   omfem_leakage tests/testData/leakage_omfem_reference_planar_e32_8_4.json
//     -> {"N_p":8,"N_s":4,"L_leak_uH":1.574}       (E 32/6/20: Cartesian over the 20.325 mm core depth)
// omfem_leakage: OMFEM 0e6ee2a tools/omfem_leakage.cpp meshed by MVB++ 7239be7, both 2026-09-12. The planar
// fixture is the Li 2018 stack without its shunt (8:4, 4 + 4 layers of 70 um copper on 0.25 mm, 4.1 mm
// apart); its reference is 1.574 uH x MLT / (2 x depth) with the fixture's mean turn length, the extrusion
// the Energy method itself applies.
TEST_CASE("Energy leakage matches OMFEM 2D on a round-post and a planar E design", "[physical-model][leakage-inductance][omfem-reference]") {
    settings.reset();
    auto load = [](const std::string& name) {
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), name);
        std::ifstream file(path);
        return OpenMagnetics::Magnetic(json::parse(file)["magnetic"]);
    };
    double referenceTolerance = 0.10;

    SECTION("ETD 39, 60:59 litz, axisymmetric") {
        auto magnetic = load("leakage_omfem_reference_etd39_60_59.json");
        double omfemLeakage = 18.9e-6;
        double leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, 100000).get_leakage_inductance_per_winding()[0].get_nominal().value();
        INFO("MKF " << leakageInductance << " H, OMFEM " << omfemLeakage << " H");
        CHECK(std::fabs(leakageInductance - omfemLeakage) / omfemLeakage <= referenceTolerance);
    }
    SECTION("E 32/6/20 planar 8:4, Cartesian") {
        auto magnetic = load("leakage_omfem_reference_planar_e32_8_4.json");
        double meanTurnLength = 0;
        auto turns = magnetic.get_coil().get_turns_description().value();
        for (auto& turn : turns) {
            meanTurnLength += turn.get_length();
        }
        meanTurnLength /= static_cast<double>(turns.size());
        double coreDepth = magnetic.get_mutable_core().get_columns()[0].get_depth();
        REQUIRE_THAT(coreDepth, WithinRel(20.325e-3, 1e-9));
        double omfemLeakage = 1.574e-6 * meanTurnLength / (2 * coreDepth);
        double leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, 1e6).get_leakage_inductance_per_winding()[0].get_nominal().value();
        INFO("MKF " << leakageInductance << " H, OMFEM extruded " << omfemLeakage << " H (MLT " << meanTurnLength << " m)");
        CHECK(std::fabs(leakageInductance - omfemLeakage) / omfemLeakage <= referenceTolerance);
    }
    settings.reset();
}

// ABT #1240: every design of the ABT #1211 benchmark, against the OMFEM 2D energy-method leakage of the same
// MKF-serialized fixture, `omfem_leakage tests/testData/<fixture>` (OMFEM 0e6ee2a tools/omfem_leakage.cpp meshed
// by MVB++ 7239be7). The printed L_leak_uH is the reference constant below. OMFEM picks the formulation from the
// data: round post with a functional gap -> axisymmetric, compared directly; rectangular post, or an ungapped round
// post between two outer legs -> Cartesian over the central column depth d with the +X half mirrored, so the
// printed value is 2 d L' (L' per metre of one window) and is extruded here as L_OMFEM x MLT / (2 d), MLT the
// fixture's mean turn length (the extrusion the Energy method applies). Before ABT #1240 MKF read 0.53-0.85 of
// these on the planar stacks, tall E windows and side-by-side sections.
TEST_CASE("Energy leakage matches OMFEM 2D on the ABT #1211 benchmark designs", "[physical-model][leakage-inductance][omfem-reference]") {
    struct OmfemReference {
        std::string fixture;
        double frequency;
        double omfemLeakage;  // omfem_leakage output, H
        bool cartesian;
    };
    // omfem_leakage outputs:
    //   leakage_omfem_reference_pq32_24_6.json               {"N_p":24,"N_s":6,"L_leak_uH":4.725}
    //   leakage_omfem_reference_pq32_24_6_interleaved.json   {"N_p":24,"N_s":6,"L_leak_uH":2.808}
    //   leakage_omfem_reference_pq26_27_3_contiguous.json    {"N_p":27,"N_s":3,"L_leak_uH":74.98}
    //   leakage_omfem_reference_pq40_20_2_overlapping.json   {"N_p":20,"N_s":2,"L_leak_uH":4.693}
    //   leakage_omfem_reference_pq40_20_2_contiguous.json    {"N_p":20,"N_s":2,"L_leak_uH":47.63}
    //   leakage_omfem_reference_er14_21_15_planar.json       {"N_p":21,"N_s":15,"L_leak_uH":1.174}  (web 631, Tertiary removed, ABT #1241)
    //   leakage_omfem_reference_eq32_1_1_planar.json         {"N_p":1,"N_s":1,"L_leak_uH":0.001546}
    //   leakage_omfem_reference_e42_69_69.json               {"N_p":69,"N_s":69,"L_leak_uH":2.709}
    //   leakage_omfem_reference_e42_64_20.json               {"N_p":64,"N_s":20,"L_leak_uH":6.093}
    //   leakage_omfem_reference_e42_16_6.json                {"N_p":16,"N_s":6,"L_leak_uH":1.61}
    //   leakage_omfem_reference_e65_36_26_interleaved.json   {"N_p":36,"N_s":26,"L_leak_uH":3.15}
    //   leakage_omfem_reference_er51_8_8_planar.json         {"N_p":8,"N_s":8,"L_leak_uH":0.5877}  (OM Oyang paper example)
    //   leakage_omfem_reference_planar_e32_1_1_gap_1mm.json  {"N_p":1,"N_s":1,"L_leak_uH":0.005521}
    //   leakage_omfem_reference_planar_e32_1_1_gap_2mm.json  {"N_p":1,"N_s":1,"L_leak_uH":0.01073}
    //   leakage_omfem_reference_planar_e32_1_1_gap_3mm.json  {"N_p":1,"N_s":1,"L_leak_uH":0.01593}
    // The ETD 39 and E 32 8:4 designs are the test case above.
    std::vector<OmfemReference> references = {
        {"leakage_omfem_reference_pq32_24_6.json", 100000, 4.725e-6, false},
        {"leakage_omfem_reference_pq32_24_6_interleaved.json", 100000, 2.808e-6, false},
        {"leakage_omfem_reference_pq26_27_3_contiguous.json", 100000, 74.98e-6, false},
        {"leakage_omfem_reference_pq40_20_2_overlapping.json", 100000, 4.693e-6, false},
        {"leakage_omfem_reference_pq40_20_2_contiguous.json", 100000, 47.63e-6, false},
        {"leakage_omfem_reference_er14_21_15_planar.json", 150000, 1.174e-6, false},
        {"leakage_omfem_reference_eq32_1_1_planar.json", 100000, 0.001546e-6, false},
        {"leakage_omfem_reference_e42_69_69.json", 100000, 2.709e-6, true},
        {"leakage_omfem_reference_e42_64_20.json", 100000, 6.093e-6, true},
        {"leakage_omfem_reference_e42_16_6.json", 100000, 1.61e-6, true},
        {"leakage_omfem_reference_e65_36_26_interleaved.json", 100000, 3.15e-6, true},
        {"leakage_omfem_reference_er51_8_8_planar.json", 100000, 0.5877e-6, true},
        {"leakage_omfem_reference_planar_e32_1_1_gap_1mm.json", 1e6, 0.005521e-6, true},
        {"leakage_omfem_reference_planar_e32_1_1_gap_2mm.json", 1e6, 0.01073e-6, true},
        {"leakage_omfem_reference_planar_e32_1_1_gap_3mm.json", 1e6, 0.01593e-6, true},
    };
    // The ABT #1240 acceptance band.
    double referenceTolerance = 0.15;

    for (auto& reference : references) {
        DYNAMIC_SECTION(reference.fixture) {
            settings.reset();
            auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), reference.fixture);
            std::ifstream file(path);
            OpenMagnetics::Magnetic magnetic(json::parse(file)["magnetic"]);
            double omfemLeakage = reference.omfemLeakage;
            if (reference.cartesian) {
                double meanTurnLength = 0;
                auto turns = magnetic.get_coil().get_turns_description().value();
                for (auto& turn : turns) {
                    meanTurnLength += turn.get_length();
                }
                meanTurnLength /= static_cast<double>(turns.size());
                double centralColumnDepth = magnetic.get_mutable_core().get_columns()[0].get_depth();
                omfemLeakage *= meanTurnLength / (2 * centralColumnDepth);
            }
            double leakageInductance = LeakageInductance().calculate_leakage_inductance(magnetic, reference.frequency).get_leakage_inductance_per_winding()[0].get_nominal().value();
            INFO("MKF " << leakageInductance << " H, OMFEM " << omfemLeakage << " H, ratio " << leakageInductance / omfemLeakage);
            CHECK(std::fabs(leakageInductance - omfemLeakage) / omfemLeakage <= referenceTolerance);
            settings.reset();
        }
    }
}

TEST_CASE("Test_Leakage_Toroid_Real_Winding_Last_Station_Returns_Through_Its_Exit_Lead", "[physical-model][leakage-inductance][toroidal][real-winding]") {
    // ABT #1353: under real winding the last station of each toroid conductor has no outer crossing
    // (ABT #685, Alf 2026-08-18: its exit lead rises there). The ring-plane leakage model used to refuse
    // the whole coil for it ("turn 30 of winding 'Winding 1' has none" on 07_cmc_t2515_w800). Alf,
    // 2026-10-31: that station's return path is its exit lead.
    settings.reset();
    clear_databases();
    auto path = std::filesystem::path{std::source_location::current().file_name()}.parent_path()
                    .append("..").append("MAS").append("examples").append("07_cmc_t2515_w800.json");
    auto mas = OpenMagneticsTesting::mas_loader(path.string());
    settings.set_coil_use_real_winding_geometry(true);
    auto magnetic = OpenMagnetics::magnetic_autocomplete(mas.get_magnetic());
    const auto turns = magnetic.get_coil().get_turns_description().value();
    // The premise: the last station of each conductor carries no outer crossing, every other one does.
    std::map<std::pair<std::string, int64_t>, size_t> lastStation;
    for (size_t index = 0; index < turns.size(); ++index) {
        lastStation[{turns[index].get_winding(), turns[index].get_parallel()}] = index;
    }
    REQUIRE(lastStation.size() == 2);
    for (size_t index = 0; index < turns.size(); ++index) {
        bool isLast = lastStation.at({turns[index].get_winding(), turns[index].get_parallel()}) == index;
        bool hasCrossing = turns[index].get_additional_coordinates() && !turns[index].get_additional_coordinates()->empty();
        INFO(turns[index].get_name());
        CHECK(hasCrossing != isLast);
    }
    double leakage = 0;
    REQUIRE_NOTHROW(leakage = LeakageInductance().calculate_leakage_inductance(magnetic, 100000)
                                  .get_leakage_inductance_per_winding()[0].get_nominal().value());
    CHECK(std::isfinite(leakage));
    CHECK(leakage > 0);
    // OMFEM's magnetostatic ring-plane reference for this design (ideal winding, 60 crossings per winding):
    // 13.43 uH (omfem_examples/omfem_toroid_leakage_references.json). Reported, not pinned.
    std::cout << "07_cmc real-winding leakage " << leakage * 1e6 << " uH (OMFEM ideal-winding reference 13.43 uH)" << std::endl;
    settings.reset();
}

namespace {
// A coil of 25 um tape between round-wire windings in a large window, and the same with an open foil shield: our own
// reproduction of the case GitHub MKF #60 (gpitel) reports. U 93/76/30, 240 turns of Round 0.5 on each side.
OpenMagnetics::Magnetic large_window_transformer(std::optional<std::string> shieldWire = std::nullopt) {
    auto winding = [](const std::string& name, int64_t numberTurns, const std::string& isolationSide, const std::string& wire) {
        return json{{"name", name}, {"numberTurns", numberTurns}, {"numberParallels", 1}, {"isolationSide", isolationSide}, {"wire", wire}};
    };
    json functionalDescription = json::array();
    functionalDescription.push_back(winding("Primary", 240, "primary", "Round 0.5 - Grade 1"));
    if (shieldWire) {
        functionalDescription.push_back(winding("Shield", 1, "secondary", shieldWire.value()));
    }
    functionalDescription.push_back(winding("Secondary", 240, shieldWire ? "tertiary" : "secondary", "Round 0.5 - Grade 1"));
    json gap = {{"type", "residual"}, {"length", 1e-5}};
    json magneticJson;
    magneticJson["coil"] = {{"bobbin", "basic"}, {"functionalDescription", functionalDescription}};
    magneticJson["core"]["functionalDescription"] = {{"type", "twoPieceSet"}, {"material", "3C97"}, {"shape", "U 93/76/30"},
                                                     {"gapping", json::array({gap, gap})}, {"numberStacks", 1}};
    return OpenMagnetics::magnetic_autocomplete(OpenMagnetics::Magnetic(magneticJson), json::object());
}

double leakage_of(const OpenMagnetics::Magnetic& magnetic, double frequency, size_t sourceIndex, size_t destinationIndex) {
    return LeakageInductance().calculate_leakage_inductance(magnetic, frequency, sourceIndex, destinationIndex).get_leakage_inductance_per_winding()[0].get_nominal().value();
}

std::optional<ErrorCode> thrown_code(const std::function<void()>& call) {
    try {
        call();
    }
    catch (const OpenMagneticsException& exception) {
        return exception.code();
    }
    return std::nullopt;
}
}  // namespace

// ABT #3517, GitHub MKF #60 (gpitel): a uniform grid took its pitch from the thinnest layer, so one 25 um tape put
// 1385 x 181 = 250,685 points on this window and one winding pair took 45 s of CPU. The cells now follow the layer faces.
TEST_CASE("Test_Leakage_Grid_Follows_The_Layers_Not_The_Thinnest_Tape", "[physical-model][leakage-inductance][leakage-grid]") {
    settings.reset();
    auto magnetic = large_window_transformer();
    double thinnestLayer = std::numeric_limits<double>::max();
    const auto layers = magnetic.get_coil().get_layers_description().value();
    for (const auto& layer : layers) {
        thinnestLayer = std::min(thinnestLayer, layer.get_dimensions()[0]);
    }
    REQUIRE_THAT(thinnestLayer, WithinRel(25e-6, 1e-3));  // the premise: a 25 um tape

    auto field = LeakageInductance().calculate_leakage_magnetic_field(magnetic, 100000);
    INFO(field.get_data().size() << " grid points");
    CHECK(field.get_data().size() > 1000);
    CHECK(field.get_data().size() < 15000);

    // The window energy on a grid four times finer on both axes: 88.64 uH. OMFEM 2D (harmonic solve of the same window
    // and turns, 2 pi r weighting): 89.76 uH.
    double leakageInductance = leakage_of(magnetic, 100000, 0, 1);
    INFO("leakage " << leakageInductance << " H");
    CHECK_THAT(leakageInductance, WithinRel(88.64e-6, 0.01));
    CHECK_THAT(leakageInductance, WithinRel(89.76e-6, 0.03));
    settings.reset();
}

TEST_CASE("Test_Leakage_Grid_Cell_Edges_Lie_On_The_Layer_Faces", "[physical-model][leakage-inductance][leakage-grid]") {
    settings.reset();
    auto magnetic = large_window_transformer();
    auto window = magnetic.get_mutable_core().get_winding_windows()[0];
    double xStart = magnetic.get_mutable_core().get_columns()[0].get_width() / 2;
    double xEnd = xStart + window.get_width().value();
    double yEnd = window.get_height().value() / 2;
    auto edges = LeakageInductance::calculate_layer_aligned_cell_edges(magnetic.get_coil(), xStart, xEnd, -yEnd, yEnd);
    CHECK(edges.x.front() == xStart);
    CHECK(edges.x.back() == xEnd);
    CHECK(edges.y.front() == -yEnd);
    CHECK(edges.y.back() == yEnd);
    CHECK(std::is_sorted(edges.x.begin(), edges.x.end()));
    CHECK(std::is_sorted(edges.y.begin(), edges.y.end()));
    const auto layers = magnetic.get_coil().get_layers_description().value();
    for (const auto& layer : layers) {
        for (double side : {-0.5, 0.5}) {
            double face = layer.get_coordinates()[0] + side * layer.get_dimensions()[0];
            double nearest = std::numeric_limits<double>::max();
            for (double edge : edges.x) {
                nearest = std::min(nearest, std::fabs(edge - face));
            }
            INFO(layer.get_name() << " face " << face);
            CHECK(nearest <= 10e-9);
        }
    }
    settings.reset();
}

TEST_CASE("Test_Leakage_Grid_Set_By_The_User_Is_Honoured", "[physical-model][leakage-inductance][leakage-grid]") {
    settings.reset();
    auto magnetic = large_window_transformer();
    settings.set_leakage_inductance_grid_auto_scaling(false);
    settings.set_magnetic_field_number_points_x(20);
    settings.set_magnetic_field_number_points_y(30);
    auto field = LeakageInductance().calculate_leakage_magnetic_field(magnetic, 100000);
    std::set<double> abscissas;
    std::set<double> ordinates;
    for (const auto& datum : field.get_data()) {
        abscissas.insert(datum.get_point()[0]);
        ordinates.insert(datum.get_point()[1]);
    }
    // The counts are the bobbin window's; the same pitch covers the larger core window.
    auto bobbinWindow = magnetic.get_mutable_coil().resolve_bobbin().get_winding_window_dimensions();
    auto coreWindow = magnetic.get_mutable_core().get_winding_windows()[0];
    CHECK(abscissas.size() == static_cast<size_t>(std::ceil(20 * coreWindow.get_width().value() / bobbinWindow[0])));
    CHECK(ordinates.size() == static_cast<size_t>(std::ceil(30 * coreWindow.get_height().value() / bobbinWindow[1])));
    CHECK(field.get_data().size() == abscissas.size() * ordinates.size());
    std::vector<double> sorted(abscissas.begin(), abscissas.end());
    for (size_t index = 2; index < sorted.size(); ++index) {
        CHECK_THAT(sorted[index] - sorted[index - 1], WithinRel(sorted[1] - sorted[0], 1e-6));
    }
    settings.reset();
}

TEST_CASE("Test_Leakage_Grid_Refuses_Bad_Geometry_And_Precision", "[physical-model][leakage-inductance][leakage-grid]") {
    settings.reset();
    auto magnetic = large_window_transformer();
    auto coil = magnetic.get_coil();
    const double notANumber = std::numeric_limits<double>::quiet_NaN();
    auto edges_of = [](const OpenMagnetics::Coil& gridCoil, double width, double precisionLevel) {
        return thrown_code([&]() { LeakageInductance::calculate_layer_aligned_cell_edges(gridCoil, 0.01, 0.01 + width, -0.04, 0.04, precisionLevel); });
    };
    CHECK_FALSE(edges_of(coil, 0.03, 1).has_value());
    CHECK(edges_of(coil, 0.03, 0) == ErrorCode::INVALID_INPUT);
    CHECK(edges_of(coil, 0.03, -1) == ErrorCode::INVALID_INPUT);
    CHECK(edges_of(coil, 0.03, notANumber) == ErrorCode::INVALID_INPUT);
    CHECK(edges_of(coil, 0, 1) == ErrorCode::INVALID_CORE_DATA);
    CHECK(edges_of(coil, -0.03, 1) == ErrorCode::INVALID_CORE_DATA);

    auto layers = coil.get_layers_description().value();
    auto badLayers = layers;
    badLayers[1].set_dimensions({notANumber, layers[1].get_dimensions()[1]});
    auto badCoil = coil;
    badCoil.set_layers_description(badLayers);
    CHECK(edges_of(badCoil, 0.03, 1) == ErrorCode::INVALID_COIL_CONFIGURATION);
    badLayers[1].set_dimensions({-25e-6, layers[1].get_dimensions()[1]});
    badCoil.set_layers_description(badLayers);
    CHECK(edges_of(badCoil, 0.03, 1) == ErrorCode::INVALID_COIL_CONFIGURATION);
    badCoil.set_layers_description(std::nullopt);
    CHECK(edges_of(badCoil, 0.03, 1) == ErrorCode::COIL_NOT_PROCESSED);

    // Through the solve: the precision of the Settings is refused, not raised to 1.
    settings.set_leakage_inductance_grid_precision_level_wound(0);
    CHECK(thrown_code([&]() { leakage_of(magnetic, 100000, 0, 1); }) == ErrorCode::INVALID_INPUT);
    settings.reset();
}

// ABT #3517: the cells of the leakage field are not equal, so the painter cannot draw every point with one pixel size.
// The painted cells of a given rectangular grid tile it: no gap, no overlap, each as wide as its point's surroundings.
TEST_CASE("Test_Painter_Tiles_A_Field_Given_On_Unequal_Cells", "[physical-model][leakage-inductance][leakage-grid][painter]") {
    settings.reset();
    auto magnetic = large_window_transformer();
    const std::vector<double> abscissas = {0.016, 0.017, 0.018, 0.022, 0.030};
    const std::vector<double> ordinates = {-0.02, 0.0, 0.005};
    std::vector<ComplexFieldPoint> points;
    for (double ordinate : ordinates) {
        for (double abscissa : abscissas) {
            ComplexFieldPoint point;
            point.set_point({abscissa, ordinate});
            point.set_real(1000 * abscissa);
            point.set_imaginary(100);
            points.push_back(point);
        }
    }
    ComplexField field;
    field.set_data(points);
    field.set_frequency(100000);

    auto outFile = std::filesystem::path{std::source_location::current().file_name()}.parent_path().append("..").append("output");
    std::filesystem::create_directories(outFile);
    outFile.append("Test_Painter_Tiles_A_Field_Given_On_Unequal_Cells.svg");
    std::filesystem::remove(outFile);
    Painter painter(outFile);
    painter.paint_magnetic_field(OperatingPoint(), magnetic, 1, field);
    auto svg = painter.export_svg();

    // Every field point is a polygon with a title (its value).
    std::vector<std::array<double, 4>> cells;
    const std::regex polygon("<polygon[^>]*points=\"([^\"]*)\"[^>]*>\\s*<title>[^<]*A/m");
    for (auto match = std::sregex_iterator(svg.begin(), svg.end(), polygon); match != std::sregex_iterator(); ++match) {
        std::string coordinates = (*match)[1].str();
        std::replace(coordinates.begin(), coordinates.end(), ',', ' ');
        std::istringstream stream(coordinates);
        std::array<double, 4> cell = {std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest(), std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest()};
        double x;
        double y;
        while (stream >> x >> y) {
            cell = {std::min(cell[0], x), std::max(cell[1], x), std::min(cell[2], y), std::max(cell[3], y)};
        }
        cells.push_back(cell);
    }
    REQUIRE(cells.size() == points.size());
    // The first row, left to right. Halves to the neighbours: 1, 1, 2.5, 6, 8 mm.
    const double millimetre = (cells[0][1] - cells[0][0]) / 1.0;
    const std::vector<double> widths = {1, 1, 2.5, 6, 8};
    for (size_t index = 0; index < widths.size(); ++index) {
        INFO("cell " << index);
        CHECK_THAT(cells[index][1] - cells[index][0], WithinRel(widths[index] * millimetre, 1e-3));
        if (index > 0) {
            CHECK_THAT(cells[index][0] - cells[index - 1][1], WithinAbs(0, 1e-3 * millimetre));
        }
    }
    double area = 0;
    for (const auto& cell : cells) {
        area += (cell[1] - cell[0]) * (cell[3] - cell[2]);
    }
    // 18.5 mm across; 20, 12.5 and 5 mm along.
    CHECK_THAT(area, WithinRel(18.5 * 37.5 * millimetre * millimetre, 2e-3));
    settings.reset();
}

// ABT #3563: an OPEN one-turn foil between the windings (no net current, 0.05 mm against a 0.21 mm skin depth, lying along
// the leakage flux) leaves the leakage where it is. The leakage solve ran with the foil's eddy screening, built for the
// field at a conductor behind the foil, and read 386-393 uH at 100 kHz. OMFEM 2D harmonic eddy solve of MKF's own window and
// turns, the foil a solid conductor of zero net current: 101.46 uH at 1 Hz and at 100 kHz (290k elements; 101.38 uH and
// 101.37 uH on half of them).
TEST_CASE("Test_Leakage_With_An_Open_Foil_Does_Not_Depend_On_The_Frequency", "[physical-model][leakage-inductance][foil]") {
    settings.reset();
    auto magnetic = large_window_transformer("Foil 0.05");
    double atOneHertz = leakage_of(magnetic, 1, 0, 2);
    double atHundredKilohertz = leakage_of(magnetic, 100000, 0, 2);
    INFO("1 Hz " << atOneHertz << " H, 100 kHz " << atHundredKilohertz << " H");
    CHECK_THAT(atOneHertz, WithinRel(101.46e-6, 0.03));
    CHECK_THAT(atHundredKilohertz, WithinRel(101.46e-6, 0.03));
    // ABT #3578 (Alf, 2026-12-21): the foil is solved in width cells, so its induced current is the field's own; lying
    // along the leakage flux it moves the leakage by 0.008 % (100.390 uH at 1 Hz, 100.382 uH at 100 kHz), not to 1e-9.
    CHECK_THAT(atHundredKilohertz, WithinRel(atOneHertz, 1e-3));
    settings.reset();
}

namespace {
// PQ 40/40 in 3C97 with a 20 um ground gap, Round 0.5 and foil wound by create_quick_coil in the given orientation: the
// designs ABT #3578 was measured on against OMFEM.
OpenMagnetics::Magnetic pq40_with_a_foil(std::vector<std::string> wireNames, std::vector<int64_t> numberTurns, WindingOrientation orientation) {
    std::vector<OpenMagnetics::Wire> wires;
    for (const auto& wireName : wireNames) {
        wires.push_back(find_wire_by_name(wireName));
    }
    std::vector<int64_t> numberParallels(numberTurns.size(), 1);
    auto coil = OpenMagnetics::Coil::create_quick_coil("PQ 40/40", numberTurns, numberParallels, wires, orientation, WindingOrientation::OVERLAPPING,
                                                       CoilAlignment::CENTERED, CoilAlignment::SPREAD);
    auto core = OpenMagnetics::Core::create_quick_core("PQ 40/40", "3C97", OpenMagnetics::Core::create_ground_gapping(2e-5, 3));
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    REQUIRE(magnetic.get_coil().get_turns_description());
    return magnetic;
}
}  // namespace

// ABT #3578: a foil winding's leakage falls with frequency as the current crowds in its turns, which the foil's width cells
// now solve. PQ 40/40, 36 turns of Round 0.5 over 6 turns of Foil 0.1. OMFEM axisymmetric harmonic solve of MKF's own
// window and turns: 33.114 uH at 1 Hz, 32.602 uH at 100 kHz, 32.079 uH at 500 kHz. MKF before: 33.115 uH at all three.
TEST_CASE("Test_Leakage_Of_A_Foil_Winding_Follows_OMFEM_Over_Frequency", "[physical-model][leakage-inductance][foil]") {
    settings.reset();
    auto magnetic = pq40_with_a_foil({"Round 0.5 - Grade 1", "Foil 0.1"}, {36, 6}, WindingOrientation::OVERLAPPING);
    double atOneHertz = leakage_of(magnetic, 1, 0, 1);
    double atHundredKilohertz = leakage_of(magnetic, 100000, 0, 1);
    double atFiveHundredKilohertz = leakage_of(magnetic, 500000, 0, 1);
    INFO("1 Hz " << atOneHertz << " H, 100 kHz " << atHundredKilohertz << " H, 500 kHz " << atFiveHundredKilohertz << " H");
    CHECK_THAT(atOneHertz, WithinRel(33.114e-6, 0.015));
    CHECK_THAT(atHundredKilohertz, WithinRel(32.602e-6, 0.015));
    CHECK_THAT(atFiveHundredKilohertz, WithinRel(32.079e-6, 0.015));
    CHECK(atHundredKilohertz < atOneHertz);
    CHECK(atFiveHundredKilohertz < atHundredKilohertz);
    settings.reset();
}

// ABT #3578: an OPEN foil between windings wound side by side is crossed by the leakage flux on its wide face, and the
// current induced in it lowers the leakage at frequency. PQ 40/40, 40 turns of Round 0.5 : one turn of Foil 0.05 : 40 turns.
// OMFEM 2D harmonic solve of MKF's window and turns, the foil a solid conductor of zero net current: 345.55 uH at 1 Hz and
// 280.06 uH at 100 kHz, a ratio of 0.811 (the axisymmetric solve of this case does not run, ABT #1464). The planar
// reference's absolute value is not the round-post frame's (5 % apart on the same windings without the foil), so its ratio
// is what is checked. MKF before: 340 uH at both.
TEST_CASE("Test_Leakage_With_An_Open_Foil_Crossed_By_The_Flux_Falls_At_Frequency", "[physical-model][leakage-inductance][foil]") {
    settings.reset();
    auto magnetic = pq40_with_a_foil({"Round 0.5 - Grade 1", "Foil 0.05", "Round 0.5 - Grade 1"}, {40, 1, 40}, WindingOrientation::CONTIGUOUS);
    double atOneHertz = leakage_of(magnetic, 1, 0, 2);
    double atHundredKilohertz = leakage_of(magnetic, 100000, 0, 2);
    INFO("1 Hz " << atOneHertz << " H, 100 kHz " << atHundredKilohertz << " H");
    CHECK_THAT(atHundredKilohertz / atOneHertz, WithinRel(0.811, 0.02));
    settings.reset();
}
